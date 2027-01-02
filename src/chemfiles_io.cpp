//-----------------------------------------------------------------------------------
// d-SEAMS - Deferred Structural Elucidation Analysis for Molecular Simulations
//
// Copyright (c) d-SEAMS developers
//
// This program is free software: you can redistribute it and/or modify
// it under the terms of the MIT License as published by
// the Open Source Initiative.
//
// A copy of the MIT License is included in the LICENSE file of this repository.
// You should have received a copy of the MIT License along with this program.
// If not, see <https://opensource.org/licenses/MIT>.
//-----------------------------------------------------------------------------------

#include <seams_input.hpp>
#include <rgsafemath.hpp>
#include <rgsafemath_geometry.hpp>

#include "kept_files.hpp"
#include "oxygen_names.hpp"
#include "turned_cell.hpp"
#include "xyz_text.hpp"

#include <neighbours.hpp>

#include <algorithm>
#include <cctype>
#include <cmath>
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <exception>
#include <fstream>
#include <iostream>
#include <memory>
#include <mutex>
#include <numbers>
#include <optional>
#include <string>
#include <string_view>
#include <unordered_map>
#include <utility>
#include <vector>

#ifdef SEAMS_HAS_CHEMFILES
#include <chemfiles.hpp>
#endif

namespace {

std::string extensionOf(const std::string &path) {
  const auto dot = path.find_last_of('.');
  if (dot == std::string::npos) {
    return {};
  }
  return path.substr(dot + 1);
}

std::string pastLastFrame(int frame) {
  return "frame " + std::to_string(frame) + " is past the last frame in this file";
}

#ifdef SEAMS_HAS_CHEMFILES

bool extensionIs(const std::string &path, const char *ext) {
  const auto got = extensionOf(path);
  const auto n = std::char_traits<char>::length(ext);
  return got.size() == n && std::memcmp(got.data(), ext, n) == 0;
}

bool digitsOnly(const std::string &text) {
  return !text.empty() &&
         text.find_first_not_of("0123456789") == std::string::npos;
}

std::string upperToken(std::string text) {
  for (char &ch : text) {
    ch = static_cast<char>(std::toupper(static_cast<unsigned char>(ch)));
  }
  return text;
}

bool oxygenToken(const std::string &token) {
  const std::string name = upperToken(token);
  return name == "O" || name == "OW" || name == "OH";
}

bool hydrogenToken(const std::string &token) {
  const std::string name = upperToken(token);
  if (name == "H" || name == "HW" || name == "HO") {
    return true;
  }
  return name.size() > 2 && name.rfind("HW", 0) == 0 &&
         digitsOnly(name.substr(2));
}

int uffElement(const std::string &token) {
  const auto underscore = token.find('_');
  if (underscore == std::string::npos || underscore < 1 || underscore > 2) {
    return 0;
  }
  std::string symbol = token.substr(0, underscore);
  if (!std::isalpha(static_cast<unsigned char>(symbol[0])) ||
      (symbol.size() == 2 &&
       !std::isalpha(static_cast<unsigned char>(symbol[1])))) {
    return 0;
  }
  symbol[0] =
      static_cast<char>(std::toupper(static_cast<unsigned char>(symbol[0])));
  if (symbol.size() == 2) {
    symbol[1] =
        static_cast<char>(std::tolower(static_cast<unsigned char>(symbol[1])));
  }
  if (const auto number = chemfiles::Atom(symbol).atomic_number()) {
    return static_cast<int>(*number);
  }
  return 0;
}

int mappedSpecies(const chemfiles::Atom &atom,
                  const sinp::ChemfilesLoadOptions &options) {
  for (const auto &token : {atom.name(), atom.type()}) {
    const auto found = options.typeMap.find(token);
    if (found != options.typeMap.end()) {
      return found->second;
    }
  }
  return 0;
}

// Numeric LAMMPS types stay numbers. Element names become atomic numbers,
// and the water names OW/HW do too when the table has no entry for them.
int speciesOf(const chemfiles::Atom &atom,
              const sinp::ChemfilesLoadOptions &options) {
  if (const int mapped = mappedSpecies(atom, options)) {
    return mapped;
  }
  // The token checks run even when the table already has an atomic
  // number. Chemfiles numbers O and H, and also numbers HO as holmium,
  // so a later return would skip the water-name compares entirely.
  const bool oxygenName = oxygenToken(atom.name());
  const bool oxygenType = oxygenToken(atom.type());
  const bool hydrogenName = hydrogenToken(atom.name());
  const bool hydrogenType = hydrogenToken(atom.type());
  // Combine the two names before consulting the atomic number. A PDB
  // atom can carry an element (carbon) and a water atom name (OH), and
  // the number must still win; the combine is what records each side.
  const bool oxygen = oxygenType || oxygenName;
  const bool hydrogen = hydrogenType || hydrogenName;
  if (digitsOnly(atom.type())) {
    return std::stoi(atom.type());
  }
  if (const auto number = atom.atomic_number()) {
    return static_cast<int>(*number);
  }
  if (oxygen) {
    return 8;
  }
  if (hydrogen) {
    return 1;
  }
  if (const int number = uffElement(atom.name())) {
    return number;
  }
  if (const int number = uffElement(atom.type())) {
    return number;
  }
  return 0;
}

int atomicNumberOf(const chemfiles::Atom &atom) {
  if (const auto number = atom.atomic_number()) {
    return static_cast<int>(*number);
  }
  return 0;
}

void rememberId(molSys::PointCloud<molSys::Point<double>, double> &cloud) {
  const int idx = static_cast<int>(cloud.pts.size()) - 1;
  cloud.idIndexMap[cloud.pts.back().atomID] = idx;
}

bool hasName(const std::vector<std::string> &names,
             const std::string &name) {
  return std::find(names.begin(), names.end(), name) != names.end();
}

bool atomWanted(const chemfiles::Topology &topology, std::size_t index,
                const sinp::ChemfilesLoadOptions &options) {
  const std::string &atomName = topology[index].name();
  if ((!options.atomNames.empty() &&
       !hasName(options.atomNames, atomName)) ||
      hasName(options.excludedAtomNames, atomName)) {
    return false;
  }
  std::string residueName;
  if (const auto residue = topology.residue_for_atom(index)) {
    residueName = residue->name();
  }
  if ((!options.residueNames.empty() &&
       !hasName(options.residueNames, residueName)) ||
      hasName(options.excludedResidueNames, residueName)) {
    return false;
  }
  return true;
}

// Stores the cell of a frame, and gives the rotation that its atoms need when the
// file keeps the cell turned against the axes. A DCD file of CHARMM holds a
// symmetric matrix of edges, and TRR and XTC files hold whatever their program
// wrote. Lengths and angles alone lose that turn.
std::optional<seams::TurnedCell>
applyCell(molSys::PointCloud<molSys::Point<double>, double> &cloud,
          const chemfiles::UnitCell &cell) {
  if (cell.shape() == chemfiles::UnitCell::INFINITE) {
    cloud.box.clear();
    cloud.boxLow.clear();
    cloud.boxEdges.clear();
    return std::nullopt;
  }
  const chemfiles::Matrix3D m = cell.matrix();
  const bool upright = m[1][0] == 0.0 && m[2][0] == 0.0 && m[2][1] == 0.0 && m[0][0] > 0.0 &&
                       m[1][1] > 0.0 && m[2][2] > 0.0;
  if (!upright) {
    const double edges[3][3] = {
        {m[0][0], m[1][0], m[2][0]}, {m[0][1], m[1][1], m[2][1]}, {m[0][2], m[1][2], m[2][2]}};
    constexpr double corner[3] = {};
    const seams::TurnedCell turned(edges);
    if (turned.giveTo(cloud, corner)) {
      return turned;
    }
    return std::nullopt;
  }
  const auto lengths = cell.lengths();
  const auto angles = cell.angles();
  nneigh::setBoxFromLengthsAngles(cloud, lengths[0], lengths[1], lengths[2],
                                 angles[0], angles[1], angles[2]);
  return std::nullopt;
}

chemfiles::UnitCell unitCell(const seams::xyz::Cell &cell) {
  const auto [lx, ly, lz] = cell.edges;
  const auto [xy, xz, yz] = cell.tilts;
  const double alongB[2] = {xy, ly};
  const double alongC[3] = {xz, yz, lz};
  const double b = rgsafemath::blue_norm2(alongB, 2);
  const double c = rgsafemath::blue_norm2(alongC, 3);
  const double cosines[3] = {(xy / b) * (xz / c) + (ly / b) * (yz / c), xz / c, xy / b};
  double angles[3];
  rgsafemath::acos_certified_slice(cosines, angles, 3);
  const auto degrees = [](double radians) { return radians * 180.0 / std::numbers::pi; };
  return {{lx, b, c}, {degrees(angles[0]), degrees(angles[1]), degrees(angles[2])}};
}

std::string topologyFor(const std::string &filename) {
  const auto ext = extensionOf(filename);
  const auto dot = filename.find_last_of('.');
  std::string topology;
  if (ext == "dcd") {
    topology = filename.substr(0, dot) + ".pdb";
  } else if (ext == "xtc" || ext == "trr" || ext == "nc") {
    topology = filename.substr(0, dot) + ".gro";
  }
  if (!topology.empty()) {
    std::ifstream probe(topology);
    if (probe) {
      return topology;
    }
  }
  return {};
}

#endif

} // namespace

#ifdef SEAMS_HAS_CHEMFILES

// Set when chemfiles rejects the file, so openFrame can try the native reader.
// A selection that keeps no atoms does not set it. The message is the
// chemfiles reason; an XYZ failure is reported from it and is not replaced
// by a native parse of whatever lines happened to look like atoms.
thread_local bool chemfilesUnreadable = false;
thread_local bool framePastEnd = false;
thread_local std::string chemfilesError;

bool extensionFold(const std::string &ext, const char *want) {
  const auto n = std::char_traits<char>::length(want);
  if (ext.size() != n) {
    return false;
  }
  for (std::size_t i = 0; i < n; ++i) {
    if (std::tolower(static_cast<unsigned char>(ext[i])) !=
        std::tolower(static_cast<unsigned char>(want[i]))) {
      return false;
    }
  }
  return true;
}

bool isMolfileExtension(const std::string &ext) {
  const auto formats = chemfiles::formats_list();
  return std::any_of(formats.begin(), formats.end(), [&](const auto &item) {
    const auto &format = item.get();
    return format.extension && (*format.extension)[0] == '.' &&
           std::string_view(format.reference).find("/vmd/plugins/molfile/") !=
               std::string_view::npos &&
           extensionFold(ext, *format.extension + 1);
  });
}

std::string forcedFormat(const std::string &filename) {
  const auto ext = extensionOf(filename);
  // .cif is small-molecule CIF. .mmcif is mmCIF. Guessing the other
  // way round is how a written mmCIF was opened as CIF.
  if (ext == "mmcif") {
    return "mmCIF";
  }
  if (ext == "cif") {
    return "CIF";
  }
  // LAMMPS Data registers no extension. The frame count and frame read
  // use the same explicit format for the two customary suffixes.
  if (extensionFold(ext, "lammpsdata") || extensionFold(ext, "data")) {
    return "LAMMPS Data";
  }
  return "";
}

// chemfiles 0.10 mmCIFFormat::init_ dereferences a null block when the
// file has no data_ record. Reject those files before the constructor.
bool mmcifHasData(const std::string &filename) {
  if (extensionOf(filename) != "mmcif") {
    return true;
  }
  std::ifstream in(filename);
  if (!in) {
    return false;
  }
  std::string chunk(8192, '\0');
  in.read(chunk.data(), static_cast<std::streamsize>(chunk.size()));
  chunk.resize(static_cast<std::size_t>(std::max<std::streamsize>(in.gcount(), 0)));
  return chunk.find("data_") != std::string::npos ||
         chunk.find("_atom_site") != std::string::npos ||
         chunk.find("_cell.") != std::string::npos;
}

bool isBlankTextFile(const std::string &filename) {
  std::ifstream input(filename);
  return input && (input >> std::ws).eof();
}

#ifdef SEAMS_CHEMFILES_PATCHED
// The vendored chemfiles that Meson builds exports these. The trajectory,
// the frame, and a selection list are created and destroyed there, so
// their free uses the allocator that allocated them.
namespace chemfiles {
int seams_open(const std::string &path, const std::string &format,
               const std::string &topology, Trajectory *&trajectory, std::string &error);
void seams_close(Trajectory *trajectory);
int seams_with_frame(Trajectory &trajectory, std::size_t step, const std::string &selection,
                     int (*visit)(const Frame &frame, const std::size_t *ids,
                                  std::size_t nids, void *user),
                     void *user, std::string &error);
}
namespace framevisit = chemfiles;
#else
// An installed chemfiles has none of the three, so they are written here
// against the public API. cmake/patches/
// chemfiles-0.10.4-frame-visit.patch is the vendored twin; keep the two
// in step. The return codes are the ones the callers switch on.
namespace framevisit {

const char *const mmcifSeqIdMessage =
    "mmCIF atom_site has no label_entity_id column and an unset label_seq_id";

// Splits a CIF data line into tokens. A quote opens a token only at its
// start and closes at the same quote before white space, so a token with a
// space in it stays whole. Quotes are kept, which leaves a quoted "." apart
// from the unset value ".".
void cifTokens(const std::string &line, std::vector<std::string> &out) {
  std::size_t at = 0;
  const std::size_t n = line.size();
  while (at < n) {
    while (at < n && std::isspace(static_cast<unsigned char>(line[at]))) {
      ++at;
    }
    if (at >= n) {
      break;
    }
    std::size_t end = at + 1;
    if (line[at] == '\'' || line[at] == '"') {
      const char quote = line[at];
      while (end < n &&
             !(line[end] == quote && (end + 1 == n || std::isspace(static_cast<unsigned char>(line[end + 1]))))) {
        ++end;
      }
      end = std::min(end + 1, n);
    } else {
      while (end < n && !std::isspace(static_cast<unsigned char>(line[end]))) {
        ++end;
      }
    }
    out.emplace_back(line.substr(at, end - at));
    at = end;
  }
}

// chemfiles 0.10.4 mmCIFFormat::read dereferences the label_entity_id
// column to classify a residue. When the atom_site loop has no such column
// and an atom has no label_seq_id, which a CIF writes as "." or "?", the
// dereference is of a missing column and the process dies. chemfiles 0.10.4
// writes exactly that for an atom without a residue, so its own output is
// refused here. The vendored copy reads such a file
// (cmake/patches/chemfiles-0.10.4-mmcif.patch).
bool mmcifSeqIdUnset(const std::string &path, const std::string &format) {
  if (upperToken(format) != "MMCIF" &&
      !(format.empty() && extensionIs(path, "mmcif"))) {
    return false;
  }
  std::ifstream in(path);
  std::string line;
  std::vector<std::string> columns;
  std::vector<std::string> tokens;
  bool header = false;
  bool rows = false;
  std::size_t seqColumn = 0;
  while (std::getline(in, line)) {
    const auto first = line.find_first_not_of(" \t\r");
    if (first == std::string::npos) {
      continue;
    }
    std::string text = line.substr(first);
    std::string lowered = text;
    for (char &ch : lowered) {
      ch = static_cast<char>(std::tolower(static_cast<unsigned char>(ch)));
    }
    if (rows) {
      // The loop ends at the next keyword, tag or comment line.
      if (text[0] == '_' || text[0] == '#' || lowered.rfind("loop_", 0) == 0 ||
          lowered.rfind("data_", 0) == 0) {
        return false;
      }
      cifTokens(text, tokens);
      while (tokens.size() >= columns.size()) {
        const std::string &value = tokens[seqColumn];
        if (value == "." || value == "?") {
          return true;
        }
        tokens.erase(tokens.begin(),
                     tokens.begin() + static_cast<std::ptrdiff_t>(columns.size()));
      }
      continue;
    }
    if (lowered.rfind("loop_", 0) == 0) {
      header = true;
      columns.clear();
      continue;
    }
    if (header && text[0] == '_') {
      const auto stop = lowered.find_first_of(" \t\r");
      columns.emplace_back(lowered.substr(0, stop));
      continue;
    }
    if (header) {
      header = false;
      if (columns.empty() || columns.front().rfind("_atom_site.", 0) != 0) {
        continue;
      }
      std::size_t seq = columns.size();
      for (std::size_t i = 0; i < columns.size(); ++i) {
        if (columns[i] == "_atom_site.label_entity_id") {
          return false;
        }
        if (columns[i] == "_atom_site.label_seq_id") {
          seq = i;
        }
      }
      if (seq == columns.size()) {
        return false;
      }
      seqColumn = seq;
      rows = true;
      tokens.clear();
      cifTokens(text, tokens);
      while (tokens.size() >= columns.size()) {
        if (tokens[seqColumn] == "." || tokens[seqColumn] == "?") {
          return true;
        }
        tokens.erase(tokens.begin(),
                     tokens.begin() + static_cast<std::ptrdiff_t>(columns.size()));
      }
    }
  }
  return false;
}

// chemfiles 0.10.4 reads counts[0] of an empty split when a MOL2 molecule
// has no counts line, and segfaults. The vendored copy throws instead
// (cmake/patches/chemfiles-0.10.4-mol2.patch). An installed copy is not
// probed when cross compiling, so the same files are refused here.
bool mol2CountsMissing(const std::string &path, const std::string &format) {
  if (upperToken(format) != "MOL2" &&
      !(format.empty() && extensionIs(path, "mol2"))) {
    return false;
  }
  std::ifstream in(path);
  std::string line;
  while (std::getline(in, line)) {
    if (line.rfind("@<TRIPOS>MOLECULE", 0) != 0) {
      continue;
    }
    std::getline(in, line);
    if (!std::getline(in, line) ||
        line.find_first_not_of(" \r") == std::string::npos) {
      return true;
    }
  }
  return false;
}

int seams_open(const std::string &path, const std::string &format,
               const std::string &topology, chemfiles::Trajectory *&trajectory,
               std::string &error) {
  try {
    if (mol2CountsMissing(path, format)) {
      error = "missing the number of atoms for MOL2";
      return 4;
    }
    if (mmcifSeqIdUnset(path, format)) {
      error = mmcifSeqIdMessage;
      return 4;
    }
    std::unique_ptr<chemfiles::Trajectory> opened(new chemfiles::Trajectory(path, 'r', format));
    if (!topology.empty()) {
      opened->set_topology(topology);
    }
    trajectory = opened.release();
    return 0;
  } catch (const chemfiles::Error &err) {
    error = err.what();
    return 4;
  } catch (const std::exception &err) {
    error = err.what();
    return 5;
  }
}

void seams_close(chemfiles::Trajectory *trajectory) {
  delete trajectory;
}

int seams_with_frame(chemfiles::Trajectory &trajectory, std::size_t step,
                     const std::string &selection,
                     int (*visit)(const chemfiles::Frame &frame,
                                  const std::size_t *ids, std::size_t nids,
                                  void *user),
                     void *user, std::string &error) {
  try {
    chemfiles::Frame frame = trajectory.read_step(step);
    const std::size_t *ids = nullptr;
    std::size_t nids = static_cast<std::size_t>(-1);
    std::vector<std::size_t> picked;
    if (!selection.empty()) {
      chemfiles::Selection chosen(selection);
      picked = chosen.list(frame);
      ids = picked.data();
      nids = picked.size();
    }
    if (visit == nullptr) {
      return 0;
    }
    return visit(frame, ids, nids, user);
  } catch (const chemfiles::SelectionError &err) {
    error = err.what();
    return 3;
  } catch (const chemfiles::Error &err) {
    error = err.what();
    return 4;
  } catch (const std::exception &err) {
    error = err.what();
    return 5;
  }
}

} // namespace framevisit
#endif

namespace {

// One open file for one caller. The opening walks the whole file to find its
// steps, so a reader that has done its reads waits for the next caller
// (kept_files.hpp). chemfiles follows one order of columns in an XYZ file and
// loses the exact edges of its cell, so it gets each step of such a file as a
// text of its own.
class ChemReader {
public:
  using Visit = int (*)(const chemfiles::Frame &, const std::size_t *, std::size_t, void *);

  // The topology file may be "". With keep off the reader is a new one and
  // closes at the end.
  ChemReader(const std::string &path, const std::string &topology, bool keep = true) {
    if (keep) {
      std::vector<std::string> files{path};
      if (!topology.empty()) {
        files.push_back(topology);
      }
      sources_ = seams::files::settled(files);
      if (std::optional<Open> waiting = Waiting::take(sources_)) {
        open_ = std::move(*waiting);
        return;
      }
    }
    if (extensionIs(path, "xyz")) {
      try {
        open_.frames.emplace(path);
      } catch (const std::exception &err) {
        code_ = 5;
        error_ = err.what();
      }
    } else {
      chemfiles::Trajectory *opened = nullptr;
      code_ = framevisit::seams_open(path, forcedFormat(path), topology, opened, error_);
      open_.trajectory.reset(opened);
    }
    // One step leaves no second read to save, and a molfile reader holds
    // the atoms of every step in memory.
    if (code_ != 0 || steps() < 2 || isMolfileExtension(extensionOf(path))) {
      sources_.reset();
    }
  }
  ChemReader(const ChemReader &) = delete;
  ChemReader &operator=(const ChemReader &) = delete;
  ~ChemReader() { Waiting::give(std::move(sources_), std::move(open_)); }

  // 0, or why the last call failed: 3 the selection, 4 chemfiles, 5 any other
  // error. error() has the text.
  int code() const { return code_; }
  const std::string &error() const { return error_; }

  std::size_t steps() const {
    return open_.frames ? open_.frames->count() : open_.trajectory->nsteps();
  }

  // The cell of the last step of an XYZ file as the file has it. Lengths and
  // angles, which chemfiles keeps, give its edges back only rounded.
  const std::optional<seams::xyz::Cell> &cell() const { return cell_; }

  // Hand one step, counted from 0, to a visitor. A trajectory that failed on a
  // step is not used again. A step of an XYZ file whose comment line names no
  // cell or no columns that can be followed throws a seams::xyz::Refusal.
  int visit(std::size_t step, const std::string &selection, Visit visitor, void *user) {
    code_ = open_.frames ? visitText(step, selection, visitor, user)
                         : framevisit::seams_with_frame(*open_.trajectory, step, selection,
                                                        visitor, user, error_);
    if (code_ != 0 && code_ != 3) {
      sources_.reset();
    }
    return code_;
  }

private:
  int visitText(std::size_t step, const std::string &selection, Visit visitor, void *user) {
    try {
      // A selection can ask for any column.
      const seams::xyz::PlainFrame plain = open_.frames->plain(step, !selection.empty());
      cell_ = plain.cell;
      chemfiles::Trajectory text =
          chemfiles::Trajectory::memory_reader(plain.text.data(), plain.text.size(), "XYZ");
      if (cell_) {
        text.set_cell(unitCell(*cell_)); // for a selection by distance
      }
      return framevisit::seams_with_frame(text, 0, selection, visitor, user, error_);
    } catch (const seams::xyz::Refusal &) {
      throw;
    } catch (const std::exception &err) {
      error_ = err.what();
      return 5;
    }
  }

  struct Close {
    void operator()(chemfiles::Trajectory *trajectory) const {
      framevisit::seams_close(trajectory);
    }
  };
  struct Open {
    std::optional<seams::xyz::Frames> frames; // of an XYZ file
    std::unique_ptr<chemfiles::Trajectory, Close> trajectory; // of any other
  };
  using Waiting = seams::files::Kept<Open>;

  std::optional<std::vector<seams::files::Source>> sources_;
  Open open_;
  std::optional<seams::xyz::Cell> cell_;
  int code_ = 0;
  std::string error_;
};

// Whether a path names a compressed LAMMPS dump, such as run.lammpstrj.gz.
bool isPackedDump(const std::string &filename) {
  const bool packed = extensionIs(filename, "gz") || extensionIs(filename, "bz2") ||
                      extensionIs(filename, "xz");
  return packed && extensionIs(filename.substr(0, filename.find_last_of('.')), "lammpstrj");
}

// Whether chemfiles reads a file as one of LAMMPS, a dump or a data file. The
// types of the atoms are free numbers there.
bool isLammpsFile(const std::string &filename) {
  return extensionIs(filename, "lammpstrj") || isPackedDump(filename) ||
         forcedFormat(filename) == "LAMMPS Data";
}

} // namespace

int sinp::chemfilesSteps(const std::string &filename) {
  if (!mmcifHasData(filename)) {
    chemfilesError = "mmCIF file has no data_ block";
    return -1;
  }
  const auto ext = extensionOf(filename);
  ChemReader reader(filename, "");
  int rc = reader.code();
  // Single-frame topology formats can report a count from the header
  // even if the coordinate frame cannot be parsed.
  if (rc == 0 && (forcedFormat(filename) == "LAMMPS Data" ||
                  extensionFold(ext, "tpr") || extensionFold(ext, "psf"))) {
    rc = reader.visit(0, "", nullptr, nullptr);
  }
  if (rc != 0) {
    chemfilesError = reader.error();
    return -1;
  }
  return static_cast<int>(reader.steps());
}

molSys::PointCloud<molSys::Point<double>, double>
sinp::readChemfiles(std::string filename, int targetFrame,
                    molSys::PointCloud<molSys::Point<double>, double> &yCloud,
                    int typeFilter) {
  ChemfilesRead request;
  request.frame = targetFrame;
  request.typeFilter = typeFilter;
  return readChemfiles(std::move(filename), yCloud, request);
}

struct ChemVisit {
  const sinp::ChemfilesRead *request;
  molSys::PointCloud<molSys::Point<double>, double> *cloud;
  bool lammps;         // isLammpsFile
  bool packed;         // isPackedDump
  std::string refused; // why the frame gives no cloud
};

int visitChemFrame(const chemfiles::Frame &frame, const std::size_t *ids,
                   std::size_t nids, void *user) {
  auto *ctx = static_cast<ChemVisit *>(user);
  const sinp::ChemfilesRead &request = *ctx->request;
  auto &yCloud = *ctx->cloud;
  // chemfiles takes the bound spans of a tilted dump for the edges of its cell,
  // and scaled coordinates for fractions of them. The dump reader takes the
  // edges from the text, but only of a file that is not compressed.
  if (ctx->packed && frame.cell().shape() == chemfiles::UnitCell::TRICLINIC) {
    ctx->refused = "its cell is tilted; decompress the file";
    return 0;
  }
  const std::optional<seams::TurnedCell> turned = applyCell(yCloud, frame.cell());
    const auto &topology = frame.topology();
    const auto positions = frame.positions();
    const std::size_t n = frame.size();

    const bool selected = nids != static_cast<std::size_t>(-1);
    std::vector<char> wanted(n, selected ? 0 : 1);
    for (std::size_t k = 0; selected && k < nids; ++k) {
      if (ids[k] < n) {
        wanted[ids[k]] = 1;
      }
    }

    // The atoms that the load options leave. A selection may leave out some of
    // them, and the guess below sees these too.
    std::vector<char> loaded(n, 0);
    std::vector<int> species(n, 0);
    std::vector<char> oxygen(n, 0);
    bool anyElement = false;
    bool numbered = ctx->lammps; // every type is the number of a LAMMPS type
    for (std::size_t i = 0; i < n; ++i) {
      if (!atomWanted(topology, i, request.load)) {
        continue;
      }
      const auto &atom = topology[i];
      const int number = atomicNumberOf(atom);
      loaded[i] = 1;
      species[i] = speciesOf(atom, request.load);
      oxygen[i] = number == 8 || species[i] == 8 ? 1 : 0;
      anyElement = anyElement || number > 0 || oxygenToken(atom.name()) ||
                   oxygenToken(atom.type()) || hydrogenToken(atom.name()) ||
                   hydrogenToken(atom.type());
      numbered = numbered && digitsOnly(atom.type());
    }
    // A file with no names and no elements is one species.
    // A GROMACS TRR is that case, and the live module labels it type 1.
    if (!anyElement) {
      std::replace(species.begin(), species.end(), 0, 1);
    }

    sinp::OxygenGuess guess;
    bool guessing = false;
    if (request.guessOxygen) {
      bool anyOxygen = false;
      for (std::size_t i = 0; i < n; ++i) {
        if (loaded[i] == 0) {
          continue;
        }
        // The number of a LAMMPS type names no element: an 8 is a type like any
        // other. An oxygen has its name there, or the 8 of a type map.
        if (numbered) {
          const auto &atom = topology[i];
          oxygen[i] = mappedSpecies(atom, request.load) == 8 || sinp::namesOxygen(atom.name());
        }
        anyOxygen = anyOxygen || oxygen[i] != 0;
        guess.see(species[i], oxygen[i] != 0);
      }
      // A file with elements and no oxygen among them keeps every atom.
      guessing = anyOxygen || numbered || !anyElement;
      if (numbered) {
        ctx->refused = guess.refusal();
      }
      if (!ctx->refused.empty()) {
        return 0;
      }
    }

    for (std::size_t i = 0; i < n; ++i) {
      if (loaded[i] == 0 || wanted[i] == 0) {
        continue;
      }
      if (guessing && !guess.keeps(species[i], oxygen[i] != 0)) {
        continue;
      }
      if (request.typeFilter > 0 && species[i] != request.typeFilter) {
        continue;
      }
      molSys::Point<double> point;
      point.type = species[i];
      point.atomID = static_cast<int>(i) + 1;
      point.molID = point.atomID;
      // LAMMPS writes mol as a custom column. Chemfiles keeps it on the atom.
      if (auto mol = topology[i].get<chemfiles::Property::DOUBLE>("mol")) {
        point.molID = static_cast<int>(rgsafemath::round_inline(*mol));
      } else if (const auto residue = topology.residue_for_atom(i)) {
        if (const auto residueId = residue->id()) {
          point.molID = static_cast<int>(*residueId);
        }
      }
      const double read[3] = {positions[i][0], positions[i][1], positions[i][2]};
      double place[3] = {read[0], read[1], read[2]};
      if (turned) {
        rgsafemath::geometry::apply3(turned->turn(), read, place);
      }
      point.x = place[0];
      point.y = place[1];
      point.z = place[2];
      point.inSlice = true;
      yCloud.pts.push_back(point);
      rememberId(yCloud);
    }
    yCloud.nop = static_cast<int>(yCloud.pts.size());
    yCloud.currentFrame = request.frame;
    return 0;
}

namespace {

// Read the step of a request into an empty cloud, and give the code of the
// reader. A step that is refused throws.
int readStep(ChemReader &reader, const std::string &filename, const sinp::ChemfilesRead &request,
             molSys::PointCloud<molSys::Point<double>, double> &yCloud) {
  ChemVisit ctx{&request, &yCloud, isLammpsFile(filename), isPackedDump(filename), {}};
  int rc = 0;
  try {
    rc = reader.visit(static_cast<std::size_t>(request.frame - 1), request.selection,
                      visitChemFrame, &ctx);
  } catch (const seams::xyz::Refusal &err) {
    ctx.refused = err.what();
  }
  if (!ctx.refused.empty()) {
    throw std::runtime_error(sinp::unreadFrame(request.frame, filename, ctx.refused));
  }
  if (rc == 0 && reader.cell()) {
    reader.cell()->giveTo(yCloud);
  }
  return rc;
}

} // namespace

molSys::PointCloud<molSys::Point<double>, double>
sinp::readChemfiles(std::string filename,
                    molSys::PointCloud<molSys::Point<double>, double> &yCloud,
                    const ChemfilesRead &request) {
  chemfilesUnreadable = false;
  chemfilesError.clear();
  yCloud = molSys::clearPointCloud(yCloud);
  if (request.frame < 1) {
    return yCloud;
  }
  if (!mmcifHasData(filename)) {
    chemfilesUnreadable = true;
    chemfilesError = "mmCIF file has no data_ block";
    return yCloud;
  }
  // A PDB reader carries the helices and sheets of one step into the next, and a
  // selection can ask for them, so such a read gets a reader of its own.
  const bool keep = request.selection.empty() || filename.find(".pdb") == std::string::npos;
  ChemReader reader(filename, topologyFor(filename), keep);
  int rc = reader.code();
  if (rc == 0) {
    const std::size_t step = static_cast<std::size_t>(request.frame - 1);
    const std::size_t steps = reader.steps();
    if (steps == 0 && extensionIs(filename, "xyz")) {
      throw std::runtime_error("XYZ read failed: the file has no frames");
    }
    if (steps > 0 && step >= steps) {
      framePastEnd = true;
      return yCloud;
    }
    rc = readStep(reader, filename, request, yCloud);
  }
  if (rc == 0) {
    return yCloud;
  }
  if (rc == 3) {
    std::cerr << "chemfiles selection on " << filename << ": " << reader.error() << "\n";
  } else {
    chemfilesUnreadable = true;
    chemfilesError = reader.error();
  }
  yCloud = molSys::clearPointCloud(yCloud);
  return yCloud;
}

void sinp::forEachChemfilesStep(
    const std::string &filename, int first, int last, int typeFilter,
    const ChemfilesLoadOptions &options,
    const std::function<void(
        int, molSys::PointCloud<molSys::Point<double>, double> &)> &fn) {
  const int begin = std::max(first, 1);
  if (mmcifHasData(filename)) {
    ChemReader reader(filename, topologyFor(filename));
    ChemfilesRead request;
    request.typeFilter = typeFilter;
    request.load = options;
    int rc = reader.code();
    const std::size_t steps = rc == 0 ? reader.steps() : 0;
    const std::size_t end = last > 0 ? std::min(steps, static_cast<std::size_t>(last)) : steps;
    std::size_t step = static_cast<std::size_t>(begin - 1);
    while (rc == 0 && step < end) {
      request.frame = static_cast<int>(step) + 1;
      molSys::PointCloud<molSys::Point<double>, double> cloud;
      rc = readStep(reader, filename, request, cloud);
      if (rc == 0) {
        fn(request.frame, cloud);
        ++step;
      }
    }
    if (rc == 0) {
      return;
    }
    if (request.frame > begin) {
      throw std::runtime_error(unreadFrame(request.frame, filename, reader.error()));
    }
  }
  // An unreadable file or first step is one empty cloud.
  molSys::PointCloud<molSys::Point<double>, double> empty;
  fn(begin, empty);
}

void sinp::forEachChemfilesStep(
    const std::string &filename, int first, int last, int typeFilter,
    const std::function<void(
        int, molSys::PointCloud<molSys::Point<double>, double> &)> &fn) {
  forEachChemfilesStep(filename, first, last, typeFilter,
                       ChemfilesLoadOptions{}, fn);
}

bool sinp::forEachChemfilesFrame(
    const std::string &filename, int first, int last, int typeI,
    const std::string &selection, int part, int parts,
    const std::function<void(
        int, molSys::PointCloud<molSys::Point<double>, double> &)> &fn) {
  if (extensionOf(filename) == "con") {
    return false;
  }
  const int steps = chemfilesSteps(filename);
  if (steps < 0) {
    return false;
  }
  if (steps == 0 && extensionIs(filename, "xyz")) {
    throw std::runtime_error("XYZ read failed: the file has no frames");
  }
  const int begin = std::max(1, first);
  int end = last;
  if (end <= 0 || end > steps) {
    end = steps;
  }
  if (steps > 0 && last > 0 && begin > end) {
    throw std::runtime_error(pastLastFrame(first));
  }
  if (parts < 1) {
    parts = 1;
  }
  if (part < 0 || part >= parts) {
    return true;
  }
  for (int frame = begin; frame <= end; ++frame) {
    if (((frame - begin) % parts) != part) {
      continue;
    }
    auto cloud = openFrame(filename, frame, typeI, selection);
    fn(frame, cloud);
  }
  return true;
}

#endif

std::string sinp::currentExceptionText() {
  try {
    throw;
  } catch (const std::exception &err) {
    return err.what();
  } catch (...) {
    return "unhandled error";
  }
}

std::string sinp::unreadFrame(int frame, const std::string &filename, const std::string &why) {
  return "cannot read frame " + std::to_string(frame) + " of " + filename + ": " + why;
}

#ifdef SEAMS_HAS_CHEMFILES
namespace {

// One bit per frame: ids are exactly {1..N} and the box has no tilt.
// Chemfiles then stores id k at index k-1. A gap would index past the
// atom count. Chemfiles 0.10.4 also takes xhi_bound - xlo_bound as the
// edge of a tilted cell without removing the tilt padding, so those
// frames stay on the native reader too. The file is walked once and kept.

bool startsWith(const char *line, const char *prefix) {
  const auto n = std::char_traits<char>::length(prefix);
  return std::strncmp(line, prefix, n) == 0;
}

struct DumpIdIndex {
  std::optional<std::vector<seams::files::Source>> sources; // what the scan saw
  std::vector<char> oneToN;
};

std::mutex gDumpIdMu;
std::unordered_map<std::string, DumpIdIndex> gDumpIds;

DumpIdIndex scanDumpIds(const std::string &path) {
  DumpIdIndex out;
  out.sources = seams::files::settled({path});
  // getline and operator>> allocate inside libstdc++. A host that loads
  // this library after that runtime (Julia) then frees those buffers
  // with the sanitizer allocator. Read and split the line here instead.
  std::FILE *in = std::fopen(path.c_str(), "r");
  if (in == nullptr) {
    return out;
  }
  const auto t0 = std::chrono::steady_clock::now();
  int seen = 0;
  int natoms = 0;
  int idCol = -1;
  int got = 0;
  bool atoms = false;
  bool tilted = false;
  // Ids in [1, natoms], one per row read. The header count is untrusted,
  // so the bitmap is sized only once the rows have shown it is real.
  std::vector<int> ids;
  std::vector<char> seenId;
  // The characters live in a buffer this function mallocs and frees.
  // A std::string grown by iostream would be allocated in libstdc++ and
  // freed by the sanitizer build of this function.
  struct DumpLine {
    char *data = nullptr;
    std::size_t len = 0;
    std::size_t cap = 0;
    void clear() {
      len = 0;
      if (data != nullptr) {
        data[0] = '\0';
      }
    }
    void push(char ch) {
      if (len + 1 >= cap) {
        const std::size_t next = cap == 0 ? 128 : cap * 2;
        char *grown = static_cast<char *>(std::realloc(data, next));
        if (grown == nullptr) {
          return;
        }
        data = grown;
        cap = next;
      }
      data[len++] = ch;
      data[len] = '\0';
    }
    const char *c_str() const { return data != nullptr ? data : ""; }
    ~DumpLine() { std::free(data); }
    DumpLine() = default;
    DumpLine(const DumpLine &) = delete;
    DumpLine &operator=(const DumpLine &) = delete;
  } line;
  auto finish = [&]() {
    if (seen <= 0) {
      return;
    }
    out.oneToN.resize(static_cast<std::size_t>(seen) + 1, 0);
    bool ok = natoms > 0 && ids.size() == static_cast<std::size_t>(natoms) && !tilted;
    if (ok) {
      seenId.assign(static_cast<std::size_t>(natoms) + 1, 0);
      for (const int id : ids) {
        if (seenId[static_cast<std::size_t>(id)] != 0) {
          ok = false;
          break;
        }
        seenId[static_cast<std::size_t>(id)] = 1;
      }
    }
    out.oneToN[static_cast<std::size_t>(seen)] = ok ? 1 : 0;
  };
  auto nextLine = [&]() {
    line.clear();
    int ch = std::fgetc(in);
    if (ch == EOF) {
      return false;
    }
    while (ch != EOF && ch != '\n') {
      line.push(static_cast<char>(ch));
      ch = std::fgetc(in);
    }
    return true;
  };
  while (nextLine()) {
    if (startsWith(line.c_str(), "ITEM: TIMESTEP")) {
      finish();
      seen += 1;
      atoms = false;
      natoms = 0;
      idCol = -1;
      got = 0;
      ids.clear();
      tilted = false;
      seenId.clear();
      continue;
    }
    if (startsWith(line.c_str(), "ITEM: BOX BOUNDS")) {
      if (std::strstr(line.c_str(), "xy") != nullptr) {
        for (int axis = 0; axis < 3 && nextLine(); ++axis) {
          double lo = 0.0;
          double hi = 0.0;
          double tilt = 0.0;
          if (std::sscanf(line.c_str(), "%lf %lf %lf", &lo, &hi, &tilt) == 3 && tilt != 0.0) {
            tilted = true;
          }
        }
      }
      continue;
    }
    if (startsWith(line.c_str(), "ITEM: NUMBER OF ATOMS")) {
      if (nextLine()) {
        natoms = std::atoi(line.c_str());
      }
      continue;
    }
    if (startsWith(line.c_str(), "ITEM: ATOMS")) {
      idCol = -1;
      const char *cursor = line.c_str();
      auto nextField = [&](const char *&p, const char *&start) {
        while (*p == ' ' || *p == '\t' || *p == '\r') {
          ++p;
        }
        start = p;
        while (*p != '\0' && *p != ' ' && *p != '\t' && *p != '\r') {
          ++p;
        }
        return p != start;
      };
      const char *field = nullptr;
      (void)nextField(cursor, field);
      (void)nextField(cursor, field);
      int col = 0;
      while (nextField(cursor, field)) {
        if (cursor - field == 2 && field[0] == 'i' && field[1] == 'd') {
          idCol = col;
        }
        col += 1;
      }
      atoms = true;
      got = 0;
      ids.clear();
      continue;
    }
    if (!atoms || got >= natoms) {
      continue;
    }
    const char *field = line.c_str();
    int fieldCount = 0;
    const char *idStart = nullptr;
    const char *idEnd = nullptr;
    while (*field != '\0') {
      while (*field == ' ' || *field == '\t' || *field == '\r') {
        ++field;
      }
      if (*field == '\0') {
        break;
      }
      const char *start = field;
      while (*field != '\0' && *field != ' ' && *field != '\t' && *field != '\r') {
        ++field;
      }
      if (fieldCount == idCol) {
        idStart = start;
        idEnd = field;
      }
      fieldCount += 1;
    }
    got += 1;
    if (idStart == nullptr) {
      continue;
    }
    char idText[32];
    const std::size_t idChars = std::min(sizeof(idText) - 1, static_cast<std::size_t>(idEnd - idStart));
    std::memcpy(idText, idStart, idChars);
    idText[idChars] = '\0';
    const int id = std::atoi(idText);
    if (id >= 1 && id <= natoms) {
      ids.push_back(id);
    }
  }
  finish();
  std::fclose(in);
  const auto ms = std::chrono::duration_cast<std::chrono::milliseconds>(
                      std::chrono::steady_clock::now() - t0)
                      .count();
  if (const char *log = std::getenv("SEAMS_MOL_INDEX_LOG")) {
    if (log[0] != '\0' && log[0] != '0') {
      std::cerr << "mol index frames " << seen << " scan_ms " << ms << "\n";
    }
  }
  return out;
}

bool dumpFrameIsOneToN(const std::string &path, int frame) {
  if (frame < 1) {
    return false;
  }
  const auto now = seams::files::settled({path});
  std::lock_guard<std::mutex> lock(gDumpIdMu);
  DumpIdIndex &index = gDumpIds[path];
  if (!now || index.sources != now) {
    index = scanDumpIds(path);
  }
  if (frame >= static_cast<int>(index.oneToN.size())) {
    return false;
  }
  return index.oneToN[static_cast<std::size_t>(frame)] != 0;
}

} // namespace
#endif

molSys::PointCloud<molSys::Point<double>, double>
sinp::openFrame(const std::string &filename, int frame, int typeI,
                const std::string &selection,
                const ChemfilesLoadOptions &options) {
  molSys::PointCloud<molSys::Point<double>, double> cloud;
  if (extensionOf(filename) == "con") {
#ifdef SEAMS_HAS_READCON
    if (!loadConFrame(filename, frame, cloud) && frame > 0) {
      throw std::runtime_error(pastLastFrame(frame));
    }
    return cloud;
#else
    throw std::runtime_error(
        "readcon-core is not in this build; CON input needs it");
#endif
  }
#ifdef SEAMS_HAS_CHEMFILES
  ChemfilesRead request;
  request.frame = frame;
  request.selection = selection;
  request.load = options;
  if (!selection.empty()) {
    request.typeFilter = typeI > 0 ? typeI : -1;
  } else if (typeI < 0) {
    request.typeFilter = -1;
  } else if (typeI > 0) {
    request.typeFilter = typeI;
  } else {
    request.guessOxygen = true;
  }
  const auto extNow = extensionOf(filename);
  const bool dumpFile = extNow == "lammpstrj" || extNow == "dump";
  if (dumpFile && !dumpFrameIsOneToN(filename, frame)) {
      // Gaps, ids that do not start at 1, or a tilted box (see
      // scanDumpIds). One native read.
      if (typeI < 0) {
        return readLammpsTrj(filename, frame, cloud);
      }
      if (typeI > 0) {
        return readLammpsTrjO(filename, frame, cloud, typeI);
      }
      readDefaultOxygen(filename, frame, cloud);
      return cloud;
  }
  framePastEnd = false;
  cloud = readChemfiles(filename, cloud, request);
  if (framePastEnd) {
    throw std::runtime_error(pastLastFrame(frame));
  }
  if (!chemfilesUnreadable) {
    if (dumpFile) {
      // Chemfiles reports the bound span as lattice length a and the
      // tilt as the cell angle. setBoxFromLengthsAngles then treats
      // that span as an edge and pads it again, so the recovered lx
      // is the span (31.05 A on genice sH, not the 24.84 A edge).
      // The native BOX BOUNDS parser stores the span and the tilt once.
      try {
        molSys::PointCloud<molSys::Point<double>, double> native;
        native = readLammpsTrj(filename, frame, native);
        if (native.box.size() >= 3) {
          molSys::swapCell(cloud, native);
        }
      } catch (const std::exception &) {
      }
    }
    return cloud;
  }
  {
    const auto ext = extensionOf(filename);
    if (ext == "xyz") {
      // Chemfiles rejected the file. The native reader is one frame.
      if (frame > 1) {
        throw std::runtime_error(unreadFrame(frame, filename, chemfilesError));
      }
      return readXYZ(filename);
    }
    if (ext == "lammpstrj" || ext == "dump") {
      if (typeI < 0) {
        return readLammpsTrj(filename, frame, cloud);
      }
      if (typeI > 0) {
        return readLammpsTrjO(filename, frame, cloud, typeI);
      }
      readDefaultOxygen(filename, frame, cloud);
      return cloud;
    }
    // These formats can describe topology without a readable coordinate
    // frame. Report a rejected frame as empty, like a blank mmCIF file.
    if (extensionFold(ext, "data") || extensionFold(ext, "tpr") ||
        extensionFold(ext, "psf") || isMolfileExtension(ext) ||
        (ext == "mmcif" && isBlankTextFile(filename))) {
      return cloud;
    }
    if (chemfilesError.empty()) {
      throw std::runtime_error("chemfiles cannot read " + filename);
    }
    throw std::runtime_error(unreadFrame(frame, filename, chemfilesError));
  }
#else
  (void)selection;
  const auto ext = extensionOf(filename);
  std::string lowerExt = ext;
  for (char &ch : lowerExt) {
    ch = static_cast<char>(std::tolower(static_cast<unsigned char>(ch)));
  }
  // These formats are read only through chemfiles. Without it they are a
  // refused read, as a chemfiles build reports them, not a LAMMPS dump
  // with no frames.
  static const char *const chemfilesOnly[] = {
      "mol2", "mmcif", "cif", "pdb", "gro", "dcd", "xtc", "trr", "tng", "nc",
      "netcdf", "sdf", "cml", "cssr", "arc", "mmtf", "lammpsdata"};
  for (const char *only : chemfilesOnly) {
    if (lowerExt == only) {
      throw std::runtime_error("chemfiles is not in this build; " + lowerExt +
                               " input needs it");
    }
  }
  if (ext == "xyz") {
    if (frame > 1) {
      throw std::runtime_error(pastLastFrame(frame));
    }
    return readXYZ(filename);
  }
  if (typeI < 0) {
    return readLammpsTrj(filename, frame, cloud);
  }
  if (typeI > 0) {
    return readLammpsTrjO(filename, frame, cloud, typeI);
  }
  readDefaultOxygen(filename, frame, cloud);
  return cloud;
#endif
}

#ifndef SEAMS_HAS_CHEMFILES
int sinp::chemfilesSteps(const std::string &) { return -1; }
#endif
