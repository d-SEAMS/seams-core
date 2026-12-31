//-----------------------------------------------------------------------------------
// d-SEAMS - Deferred Structural Elucidation Analysis for Molecular Simulations
// SPDX-License-Identifier: MIT
//-----------------------------------------------------------------------------------

#include <argum.h>
#include <bond.hpp>
#include <bop.hpp>
#include <chill_plus_scheme.hpp>
#include <cage_affiliation.hpp>
#include <cage_enum.hpp>
#include <citations_registry.hpp>
#include <franzblau.hpp>
#include <local_symmetry.hpp>
#include <mol_sys.hpp>
#include <generic.hpp>
#include <hydrogen_owner.hpp>
#include <kept_files.hpp>
#include <neighbours.hpp>
#include <order_parameter.hpp>
#include <ozaki.hpp>
#include <cluster.hpp>
#include <density.hpp>
#include <edge_set.hpp>
#include <rdf.hpp>
#include <result_file.hpp>
#include <rgsafemath.hpp>
#include <seams_config.hpp>
#include <seams_input.hpp>
#include <site.hpp>
#include <structure_desc.hpp>
#include <topo_bulk.hpp>
#include <topo_one_dim.hpp>
#include <water_select.hpp>
#include <topo_fingerprint.hpp>
#include <tum_offload.hpp>

#include <algorithm>
#include <array>
#include <cctype>
#include <chrono>
#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <map>
#include <memory>
#include <mutex>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <string_view>
#include <system_error>
#include <unordered_map>
#include <utility>
#include <vector>

#ifdef SEAMS_HAS_MPI
#include <mpi.h>
#include <unistd.h>

#include <cstring>
#include <limits>
#ifdef SEAMS_HAS_OPENMP
#include <omp.h>
#endif
#endif

using namespace Argum;

Colorizer colorizer;

namespace {

using Cloud = molSys::PointCloud<molSys::Point<double>, double>;

const char *iceName(molSys::atom_state_type s) {
  switch (s) {
  case molSys::atom_state_type::cubic:
    return "cubic";
  case molSys::atom_state_type::hexagonal:
    return "hexagonal";
  case molSys::atom_state_type::water:
    return "water";
  case molSys::atom_state_type::interfacial:
    return "interfacial";
  case molSys::atom_state_type::clathrate:
    return "clathrate";
  case molSys::atom_state_type::interClathrate:
    return "interClathrate";
  case molSys::atom_state_type::reCubic:
    return "reCubic";
  case molSys::atom_state_type::reHex:
    return "reHex";
  case molSys::atom_state_type::unclassified:
    break;
  }
  return "unclassified";
}

bool equalFold(std::string_view left, std::string_view right) {
  if (left.size() != right.size()) {
    return false;
  }
  for (std::size_t i = 0; i < left.size(); ++i) {
    if (std::tolower(static_cast<unsigned char>(left[i])) !=
        std::tolower(static_cast<unsigned char>(right[i]))) {
      return false;
    }
  }
  return true;
}

// The VMD molfile extensions: chemfiles' trj, psf and molden, and those
// cmake/patches/chemfiles-0.10.4-molfiles.patch registers. Every chemfiles
// this build accepts has them; see cmake/chemfiles_mmcif_probe.cpp.
bool chemfilesSuffix(std::string_view ext) {
  static constexpr std::string_view molfile[] = {
      "trj", "psf", "molden", "bgf", "binpos", "car", "cor", "cpmd", "cube",
      "dlpolyconfig", "dlpolyhist", "dms", "dtr", "g96", "js", "log", "mae",
      "mdf", "coor", "out", "parm", "parm7", "pqr", "rst7", "OUTCAR", "POSCAR",
      "XDATCAR", "VASP_XDATCAR5", "xml", "vsf", "vtf", "xbgf", "xsf"};
  if (ext == "pdb" || ext == "gro" || ext == "dcd" || ext == "xtc" ||
      ext == "trr" || ext == "nc" || equalFold(ext, "lammpsdata")) {
    return true;
  }
  for (const auto name : molfile) {
    if (ext == name) {
      return true;
    }
  }
  return false;
}

#if defined(SEAMS_HAS_READCON) || defined(SEAMS_HAS_CHEMFILES)
// readCon and readChemfiles print an open error and return an empty cloud.
// A missing or unreadable PDB, GRO, DCD, or CON path has to fail the
// command, or `seams read` exits 0 with nop 0. file_exists is not enough:
// a mode-000 file exists and still cannot be opened. ifstream is not
// enough either: open(2) on a directory returns a descriptor, and the
// stream then reports success.
bool opensForRead(const std::string &path) {
  std::error_code ec;
  if (!std::filesystem::is_regular_file(path, ec) || ec) {
    return false;
  }
  std::ifstream in(path, std::ios::binary);
  return static_cast<bool>(in);
}

void requireReadable(const std::string &path) {
  if (!opensForRead(path)) {
    throw std::runtime_error("cannot read " + path);
  }
}

Cloud rejectEmpty(const std::string &path, Cloud cloud) {
  if (cloud.nop <= 0) {
    throw std::runtime_error("cannot read " + path);
  }
  return cloud;
}

// A range of a reader that gives one frame after another ends at the first
// frame without atoms. A reader gives an unreadable first frame as an empty
// cloud, and one that accepts a file without a frame, such as an empty GRO,
// gives none at all. Neither leaves a frame to report.
template <typename Walk, typename Fn>
void eachFrameWithAtoms(const std::string &path, Walk &&walk, Fn &&fn) {
  bool ended = false;
  bool sawFrame = false;
  walk([&](int frame, Cloud &cloud) {
    if (ended || cloud.nop <= 0) {
      ended = true;
      return;
    }
    sawFrame = true;
    fn(frame, cloud);
  });
  if (!sawFrame) {
    throw std::runtime_error("cannot read " + path);
  }
}
#endif

Cloud load(const std::string &path, int frame, int typeI,
           const sinp::ChemfilesLoadOptions &options = {}) {
  Cloud cloud;
  const auto ext = path.substr(path.find_last_of('.') + 1);
  if (ext == "xyz") {
    // The reader takes the first frame of a file and knows no other.
    Cloud first = sinp::readXYZ(path);
    if (frame == 1) {
      return first;
    }
    std::cerr << "seams reads the first frame of an XYZ file, not frame " << frame
              << " of " << path << "\n";
    cloud.currentFrame = frame;
    return cloud;
  }
  if (ext == "con") {
#ifdef SEAMS_HAS_READCON
    requireReadable(path);
    return rejectEmpty(path, sinp::readCon(path, frame, cloud));
#else
    throw std::runtime_error("readcon-core is not in this build; CON input needs it");
#endif
  }
  if (chemfilesSuffix(ext)) {
#ifdef SEAMS_HAS_CHEMFILES
    requireReadable(path);
    const int filter = typeI < 0 ? -1 : (typeI > 0 ? typeI : -1);
    sinp::ChemfilesRead request;
    request.frame = frame;
    request.typeFilter = filter;
    request.load = options;
    return rejectEmpty(path, sinp::readChemfiles(path, cloud, request));
#else
    throw std::runtime_error("chemfiles is not in this build; " + ext + " input needs it");
#endif
  }
  if (typeI < 0) {
    return sinp::readLammpsTrj(path, frame, cloud);
  }
  if (typeI > 0) {
    return sinp::readLammpsTrjO(path, frame, cloud, typeI);
  }
  // No type was asked for, so the oxygens by the guess.
  sinp::readDefaultOxygen(path, frame, cloud);
  return cloud;
}

//! The oxygens among all atoms of a dump frame, as load guesses them. The
//! guess goes by names first, and a cloud holds none.
Cloud guessedOxygens(const std::string &path, const Cloud &cloud) {
  if (!sinp::dumpNamesElements(path, cloud.currentFrame)) {
    return water::keepHistoricalOxygen(cloud);
  }
  Cloud oxygens;
  sinp::readDefaultOxygen(path, cloud.currentFrame, oxygens);
  return oxygens;
}

//! The hydrogens of the frame that the oxygens are from. Where they name no
//! molecule, both clouds take the numbers of bond::moleculesByPlace. Those need
//! every atom of the frame, as a hydrogen beside an oxygen can lie on an atom
//! of another type.
Cloud hydrogensOf(const std::string &path, Cloud &oxygens, int oxygenType,
                  int hydrogenType, const sinp::ChemfilesLoadOptions &options) {
  Cloud hydrogens = load(path, oxygens.currentFrame, hydrogenType, options);
  if (hydrogens.nop == 0 || oxygenType == hydrogenType ||
      std::any_of(hydrogens.pts.begin(), hydrogens.pts.end(), bond::namesMolecule)) {
    return hydrogens;
  }
  auto frame = bond::hydrogenFrame(load(path, oxygens.currentFrame, -1, options),
                                   oxygenType, hydrogenType);
  for (auto &atom : oxygens.pts) {
    const auto found = frame.oxygens.idIndexMap.find(atom.atomID);
    if (found != frame.oxygens.idIndexMap.end()) {
      atom.molID = frame.oxygens.pts[static_cast<std::size_t>(found->second)].molID;
    }
  }
  return std::move(frame.hydrogens);
}

std::string_view trimView(std::string_view s) {
  const auto first = s.find_first_not_of(" \t");
  if (first == std::string_view::npos) {
    return {};
  }
  const auto last = s.find_last_not_of(" \t");
  return s.substr(first, last - first + 1);
}

void appendNameList(std::string_view value, std::vector<std::string> &out) {
  std::size_t begin = 0;
  while (begin <= value.size()) {
    const auto comma = value.find(',', begin);
    const auto token = trimView(value.substr(
        begin, comma == std::string_view::npos ? value.size() - begin
                                               : comma - begin));
    if (token.empty()) {
      throw std::invalid_argument("empty name in filter");
    }
    out.emplace_back(token);
    if (comma == std::string_view::npos) {
      break;
    }
    begin = comma + 1;
  }
}

void appendTypeMap(std::string_view value,
                   std::unordered_map<std::string, int> &out) {
  std::size_t begin = 0;
  while (begin <= value.size()) {
    const auto comma = value.find(',', begin);
    const auto entry = trimView(value.substr(
        begin, comma == std::string_view::npos ? value.size() - begin
                                               : comma - begin));
    const auto equals = entry.find('=');
    if (equals == std::string_view::npos) {
      throw std::invalid_argument("bad --type-map (want NAME=ID)");
    }
    const auto name = trimView(entry.substr(0, equals));
    const auto idText = trimView(entry.substr(equals + 1));
    const int id = parseIntegral<int>(idText);
    if (name.empty() || id <= 0) {
      throw std::invalid_argument(
          "bad --type-map (NAME must be nonempty and ID positive)");
    }
    const auto found = out.find(std::string(name));
    if (found != out.end() && found->second != id) {
      throw std::invalid_argument("conflicting --type-map for " +
                                  std::string(name));
    }
    out[std::string(name)] = id;
    if (comma == std::string_view::npos) {
      break;
    }
    begin = comma + 1;
  }
}

//! How a frame range is read: an indexed LAMMPS dump, one XYZ frame, or a
//! reader that loads frame by frame until one is missing
enum class FrameSource { dump, xyz, serial };

FrameSource frameSource(const std::string &path) {
  const auto dot = path.find_last_of('.');
  const std::string ext = dot == std::string::npos ? "" : path.substr(dot + 1);
  if (ext == "xyz") {
    return FrameSource::xyz;
  }
  if (ext == "con" || chemfilesSuffix(ext)) {
    return FrameSource::serial;
  }
  return FrameSource::dump;
}

//! Whether a file holds compressed data. The dump reader takes regular files
//! alone, and the open of a pipe would wait for its writer.
bool isCompressed(const std::string &path) {
  std::error_code ec;
  return std::filesystem::is_regular_file(path, ec) && seams::files::packed(path);
}

template <typename Fn>
bool forEachInputFrame(const std::string &path, int first, int last,
                       int typeFilter, int nThreads,
                       const sinp::ChemfilesLoadOptions &options, Fn &&fn,
                       int part = 0,
                       int parts = 1) {
  const FrameSource source = frameSource(path);
  if (source == FrameSource::xyz) {
    // last is an int, so last <= 0 || last >= 1 holds for every value.
    if (first <= 1) {
      Cloud cloud = load(path, 1, typeFilter, options);
      fn(1, cloud);
    }
    return true;
  }

  if (source == FrameSource::serial) {
    // One open reader walks the range. Opening the file again for every
    // frame read every earlier frame again.
    const auto dot = path.find_last_of('.');
    const std::string ext = dot == std::string::npos ? "" : path.substr(dot + 1);
    // An empty range reads nothing.
    if (last < std::max(1, first)) {
      return true;
    }
    if (ext == "con") {
#ifdef SEAMS_HAS_READCON
      requireReadable(path);
      eachFrameWithAtoms(
          path, [&](const auto &visit) { sinp::forEachConFrame(path, first, last, visit); }, fn);
      return true;
#else
      throw std::runtime_error("readcon-core is not in this build; CON input needs it");
#endif
    }
#ifdef SEAMS_HAS_CHEMFILES
    {
      requireReadable(path);
      const int filter = typeFilter > 0 ? typeFilter : -1;
      eachFrameWithAtoms(
          path,
          [&](const auto &visit) {
            sinp::forEachChemfilesStep(path, first, last, filter, options, visit);
          },
          fn);
      return true;
    }
#endif
    const int stop = last;
    for (int frame = std::max(1, first); frame <= stop; ++frame) {
      Cloud cloud = load(path, frame, typeFilter, options);
      if (cloud.nop == 0 && frame != std::max(1, first)) {
        break;
      }
      fn(frame, cloud);
      if (cloud.nop == 0) {
        break;
      }
    }
    return true;
  }

  sinp::forEachLammpsFrame(path, first, last, typeFilter,
                           std::forward<Fn>(fn), nThreads, part, parts);
  return true;
}

//! What one frame of a range gave: the exit status and the text.
struct FrameResult {
  int status = 0;
  std::string text;
};

//! The results of a range by frame number. A range may end far behind the last
//! frame of its file, so only a frame that was read has one.
using FrameResults = std::map<int, FrameResult>;

//! The first number from \p first on that has no result.
long long firstWithoutResult(const FrameResults &results, int first) {
  long long next = first;
  for (const auto &entry : results) {
    if (entry.first != next) {
      break;
    }
    ++next;
  }
  return next;
}

//! What --strict-input says about a frame without atoms.
std::string noAtoms(int frame) {
  return "input frame " + std::to_string(frame) + " contains no atoms\n";
}

//! Whether the box of a frame is the extent of its atoms.
bool boxIsExtent(const Cloud &cloud) {
  auto low = std::array{cloud.pts.front().x, cloud.pts.front().y, cloud.pts.front().z};
  auto high = low;
  for (const auto &atom : cloud.pts) {
    const auto place = std::array{atom.x, atom.y, atom.z};
    for (std::size_t axis = 0; axis < 3; ++axis) {
      low[axis] = std::min(low[axis], place[axis]);
      high[axis] = std::max(high[axis], place[axis]);
    }
  }
  for (std::size_t axis = 0; axis < 3; ++axis) {
    if (cloud.boxLow[axis] != low[axis] || cloud.box[axis] != high[axis] - low[axis]) {
      return false;
    }
  }
  return true;
}

//! What a command says about the cell of a frame that it analyses: nothing for
//! a frame with a cell. Without one no atom has a neighbour, and the zeros that
//! follow read like a result. readXYZ takes the extent of the atoms where a file
//! names no lattice, so atoms at opposite ends of the frame are neighbours.
std::string cellRemark(const std::string &path, const Cloud &cloud) {
  const std::string frame =
      "frame " + std::to_string(cloud.currentFrame) + " of " + path;
  if (!gen::makeFracBox(cloud).ok) {
    return frame + " has no periodic cell, which neighbour lists and densities need";
  }
  if (frameSource(path) == FrameSource::xyz && boxIsExtent(cloud)) {
    return "the box of " + frame +
           " is the extent of its atoms, and the analysis takes it for a periodic cell";
  }
  return {};
}

#ifdef SEAMS_HAS_MPI
//! Ranks of an MPI launch, sharing a dump's frames in serpentine rounds.
//! A bare run, or SEAMS_MPI=0, stays out of MPI: a singleton start costs
//! about a second, and a seams started inside an MPI rank inherits its
//! launcher variables.
struct FrameRanks {
  bool active = false;
  bool sameCommand = true;
  int rank = 0;
  int size = 1;

  FrameRanks(int *argc, char ***argv) {
    const char *opt = std::getenv("SEAMS_MPI");
    if (opt != nullptr && std::string_view(opt) == "0") {
      return;
    }
    int launched = 0;
    for (const char *name :
         {"OMPI_COMM_WORLD_SIZE", "PMI_SIZE", "MV2_COMM_WORLD_SIZE"}) {
      if (const char *value = std::getenv(name)) {
        launched = std::max(launched, std::atoi(value));
      }
    }
    active = launched > 0 || std::getenv("PMIX_RANK") != nullptr ||
             std::getenv("PMI_RANK") != nullptr;
    if (!active) {
      return;
    }
    // Ranks sharing a node would each start a thread per core; rayon reads
    // its count once, and MPI's own threads must not race a setenv
    if (launched > 1) {
      setenv("RAYON_NUM_THREADS", "1", 0);
    }
    int provided = 0;
    MPI_Init_thread(argc, argv, MPI_THREAD_FUNNELED, &provided);
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    MPI_Comm_size(MPI_COMM_WORLD, &size);
#ifdef SEAMS_HAS_OPENMP
    if (size > 1 && std::getenv("OMP_NUM_THREADS") == nullptr) {
      omp_set_num_threads(1);
    }
#endif
    // Every rank must analyse one command on one input, or rank 0 prints
    // another rank's frames as its own: hash the arguments, the directory,
    // and every SEAMS_ variable, which by now hold the config file too
    std::vector<std::string> said(*argv + 1, *argv + *argc);
    char cwd[4096] = {};
    said.emplace_back(getcwd(cwd, sizeof cwd) != nullptr ? cwd : "");
    std::vector<std::string> settings;
    for (char **e = environ; *e != nullptr; e++) {
      if (std::string_view(*e).rfind("SEAMS_", 0) == 0) {
        settings.emplace_back(*e);
      }
    }
    std::sort(settings.begin(), settings.end());
    said.insert(said.end(), settings.begin(), settings.end());
    unsigned long long hash = 14695981039346656037ULL;
    for (const std::string &s : said) {
      for (const char c : s) {
        hash = (hash ^ static_cast<unsigned char>(c)) * 1099511628211ULL;
      }
      hash = (hash ^ 0xffULL) * 1099511628211ULL;
    }
    unsigned long long lowest = 0;
    unsigned long long highest = 0;
    MPI_Allreduce(&hash, &lowest, 1, MPI_UNSIGNED_LONG_LONG, MPI_MIN,
                  MPI_COMM_WORLD);
    MPI_Allreduce(&hash, &highest, 1, MPI_UNSIGNED_LONG_LONG, MPI_MAX,
                  MPI_COMM_WORLD);
    sameCommand = lowest == highest;
    // A rank analyses whole frames, so steinhardtQl keeps its atoms on it
    chill::setSteinhardtAtomSplit(false);
    if (rank != 0) {
      std::cout.setstate(std::ios::failbit);
    }
  }
  ~FrameRanks() {
    if (active) {
      MPI_Finalize();
    }
  }
  FrameRanks(const FrameRanks &) = delete;
  FrameRanks &operator=(const FrameRanks &) = delete;
};

//! Every rank's (frame, status, text) records, unpacked on rank 0. False on
//! every rank when they would pass MPI's int counts, and on rank 0 when a
//! record does not unpack. \p whole says whether this rank read its part to the
//! end, and then whether every rank did.
bool gatherFrameResults(const FrameRanks &ranks, FrameResults &results,
                        bool &whole) {
  const int ended = whole ? 1 : 0;
  int allEnded = 0;
  MPI_Allreduce(&ended, &allEnded, 1, MPI_INT, MPI_MIN, MPI_COMM_WORLD);
  whole = allEnded == 1;
  std::string pack;
  for (const auto &[frame, result] : results) {
    const int head[3] = {frame, result.status,
                         static_cast<int>(result.text.size())};
    pack.append(reinterpret_cast<const char *>(head), sizeof head);
    pack += result.text;
  }
  const long long bytes = static_cast<long long>(pack.size());
  long long total = 0;
  MPI_Allreduce(&bytes, &total, 1, MPI_LONG_LONG, MPI_SUM, MPI_COMM_WORLD);
  if (total > std::numeric_limits<int>::max()) {
    return false;
  }
  const int mine = static_cast<int>(bytes);
  std::vector<int> counts(static_cast<std::size_t>(ranks.size), 0);
  MPI_Gather(&mine, 1, MPI_INT, counts.data(), 1, MPI_INT, 0, MPI_COMM_WORLD);
  std::vector<int> displs(counts.size(), 0);
  std::string all;
  if (ranks.rank == 0) {
    for (std::size_t r = 1; r < counts.size(); r++) {
      displs[r] = displs[r - 1] + counts[r - 1];
    }
    all.resize(static_cast<std::size_t>(total));
  }
  MPI_Gatherv(pack.data(), mine, MPI_BYTE, all.data(), counts.data(),
              displs.data(), MPI_BYTE, 0, MPI_COMM_WORLD);
  for (std::size_t at = 0; at < all.size();) {
    int head[3];
    if (all.size() - at < sizeof head) {
      return false;
    }
    std::memcpy(head, all.data() + at, sizeof head);
    at += sizeof head;
    const auto len = static_cast<std::size_t>(head[2]);
    if (head[2] < 0 || len > all.size() - at) {
      return false;
    }
    results[head[0]] = {head[1], all.substr(at, len)};
    at += len;
  }
  return true;
}
#endif

std::string jsonEscape(std::string_view value) {
  std::string escaped;
  escaped.reserve(value.size());
  for (char raw : value) {
    const auto ch = static_cast<unsigned char>(raw);
    switch (ch) {
    case '\\':
      escaped += "\\\\";
      break;
    case '"':
      escaped += "\\\"";
      break;
    case '\n':
      escaped += "\\n";
      break;
    case '\r':
      escaped += "\\r";
      break;
    case '\t':
      escaped += "\\t";
      break;
    default:
      if (ch < 0x20) {
        constexpr char hex[] = "0123456789abcdef";
        escaped += "\\u00";
        escaped += hex[(ch >> 4) & 0xf];
        escaped += hex[ch & 0xf];
      } else {
        escaped.push_back(static_cast<char>(ch));
      }
    }
  }
  return escaped;
}

void emitResult(std::ostream &os, std::string_view format,
                std::string_view command, int frame, int status,
                std::string_view text) {
  if (format != "json") {
    os << text;
    return;
  }
  os << "{\"schema\":\"dseams.cli/v1\",\"command\":\""
     << jsonEscape(command) << "\",\"frame\":" << frame
     << ",\"status\":" << status << ",\"text\":\""
     << jsonEscape(text) << "\"}\n";
}

//! The exit status of a run that has printed its results. Standard output
//! buffers, so a full disk behind `seams ... > FILE` can show no sooner than
//! here.
int delivered(int status) {
  const std::string lost = seams::unwritten(std::cout, "standard output");
  if (lost.empty()) {
    return status;
  }
  std::cerr << colorizer.error(lost) << "\n";
  return 2;
}

std::string exceptionText() {
  try {
    throw;
  } catch (const ParsingException &ex) {
    return std::string(ex.message());
  } catch (const std::exception &ex) {
    return ex.what();
  } catch (...) {
    return "unknown error";
  }
}

bool parseTypePair(std::string_view value, int &typeI, int &typeJ) {
  const auto comma = value.find(',');
  if (comma == std::string_view::npos) {
    return false;
  }
  if (value.find(',', comma + 1) != std::string_view::npos) {
    return false;
  }
  const auto left = trimView(value.substr(0, comma));
  const auto right = trimView(value.substr(comma + 1));
  if (left.empty() || right.empty()) {
    return false;
  }
  try {
    typeI = parseIntegral<int>(left);
    typeJ = parseIntegral<int>(right);
  } catch (const ParsingException &) {
    return false;
  }
  return true;
}

int typeOf(const Cloud &cloud, int requested) {
  if (requested > 0) {
    return requested;
  }
  if (cloud.nop == 0) {
    return 1;
  }
  return cloud.pts[0].type;
}

//! The atom types of an option such as `--ion-types 3,4`. An empty entry is
//! left out. Throws std::invalid_argument, with the name of the option, for an
//! entry that is no type.
std::vector<int> typeList(const std::string &text, const char *option) {
  std::vector<int> types;
  std::string entry;
  std::istringstream in(text);
  while (std::getline(in, entry, ',')) {
    if (entry.empty()) {
      continue;
    }
    try {
      types.push_back(parseIntegral<int>(entry));
    } catch (const ParsingException &) {
      throw std::invalid_argument("bad " + std::string(option) + " '" + text +
                                  "' (want types such as 3,4)");
    }
  }
  return types;
}

bool isWaterType(int type, const std::vector<int> &waterTypes) {
  if (waterTypes.empty()) {
    return true;
  }
  return std::find(waterTypes.begin(), waterTypes.end(), type) !=
         waterTypes.end();
}

int waterNop(const Cloud &cloud, const std::vector<int> &waterTypes) {
  if (waterTypes.empty()) {
    return cloud.nop;
  }
  int n = 0;
  for (const auto &pt : cloud.pts) {
    if (isWaterType(pt.type, waterTypes)) {
      ++n;
    }
  }
  return n;
}

std::vector<std::vector<int>>
cutoffWater(Cloud cloud, double cutoff, int typ, const std::vector<int> &waterTypes) {
  if (waterTypes.empty()) {
    return nneigh::neighListO(cutoff, cloud, typ);
  }
  // One shared type on a copy, so pairs between every named type are kept
  // and atoms outside the mask stay out of the list.
  constexpr int mark = 1000003;
  for (auto &pt : cloud.pts) {
    pt.type = isWaterType(pt.type, waterTypes) ? mark : 0;
  }
  return nneigh::neighListO(cutoff, cloud, mark);
}

std::vector<std::vector<int>>
waterGraph(Cloud &cloud, double cutoff, int typ,
           const std::vector<int> &waterTypes, int k = 4, bool mutual = true) {
  const double cand = cutoff + 1.5;
  if (!waterTypes.empty()) {
    return nneigh::kNearestNeighbourList(cloud, k, cand, waterTypes, mutual);
  }
  return nneigh::kNearestNeighbourList(cloud, k, cand, typ, mutual);
}

std::pair<std::vector<std::vector<int>>, std::vector<std::vector<int>>>
waterGraphPair(Cloud &cloud, double cutoff, int typ,
               const std::vector<int> &waterTypes, int k = 4) {
  const double cand = cutoff + 1.5;
  if (!waterTypes.empty()) {
    return nneigh::kNearestNeighbourPair(cloud, k, cand, waterTypes);
  }
  return nneigh::kNearestNeighbourPair(cloud, k, cand, typ);
}

std::string iceColor(std::string_view name) {
  if (name == "cubic") {
    return colorizer.longOption(name);
  }
  if (name == "hexagonal") {
    return colorizer.shortOption(name);
  }
  if (name == "interfacial") {
    return colorizer.warning(name);
  }
  if (name == "clathrate" || name == "interClathrate") {
    return colorizer.progName(name);
  }
  if (name == "water" || name == "both") {
    return std::string(name);
  }
  return colorizer.error(name);
}

void printCounts(std::ostream &os, const Cloud &cloud,
                 const std::vector<int> &waterTypes = {}) {
  std::map<std::string, int> hist;
  int scored = 0;
  for (const auto &pt : cloud.pts) {
    if (!isWaterType(pt.type, waterTypes)) {
      continue;
    }
    hist[iceName(pt.iceType)]++;
    ++scored;
  }
  os << colorizer.heading("nop") << " " << scored;
  for (const auto &[name, n] : hist) {
    os << " " << iceColor(name) << " " << n;
  }
  os << "\n";
}

void printFeatures(std::ostream &os) {
  os << colorizer.heading("Compile-time features:") << "\n";
  const auto line = [&](const char *name, bool on) {
    os << name << ": "
       << (on ? colorizer.warning("enabled") : colorizer.error("disabled"))
       << "\n";
  };
#ifdef SEAMS_HAS_OPENMP
  line("OpenMP", true);
#else
  line("OpenMP", false);
#endif
#ifdef SEAMS_HAS_MPI
  line("MPI", true);
#else
  line("MPI", false);
#endif
#ifdef SEAMS_HAS_HWY
  line("Highway SIMD", true);
#else
  line("Highway SIMD", false);
#endif
  line("linkcell pairs_within", true);
#ifdef SEAMS_HAS_CHEMFILES
  line("chemfiles", true);
#else
  line("chemfiles", false);
#endif
#ifdef SEAMS_HAS_READCON
  line("readcon-core", true);
#else
  line("readcon-core", false);
#endif
#ifdef SEAMS_HAS_READCON_DB
  line("readcon-db", true);
#else
  line("readcon-db", false);
#endif
#ifdef SEAMS_HAS_IRA
  line("IRA/SOFI", true);
#else
  line("IRA/SOFI", false);
#endif
#ifdef SEAMS_HAS_SPGLIB
  line("spglib", true);
#else
  line("spglib", false);
#endif
#ifdef SEAMS_HAS_SPHERICART
  line("sphericart", true);
#else
  line("sphericart", false);
#endif
#ifdef SEAMS_HAS_NAUTY
  line("nauty", true);
#else
  line("nauty", false);
#endif
  line("rgsafemath", true);
  os << "rgsafemath version: " << seams::product::rgsafemathVersion() << '\n';
#ifdef SEAMS_HAS_RGDESC
  line("rgdesc", true);
#else
  line("rgdesc", false);
#endif
  os << "SEAMS_PRODUCT: " << seams::product::modeName(seams::product::mode()) << '\n'
     << "SEAMS_SUM: " << seams::product::reductionName(seams::product::reduction()) << '\n'
     << "SEAMS_SOAP: " << chill::soapRouteName(chill::soapRoute()) << '\n';
}

int cmdRead(std::ostream &os, Cloud &cloud) {
  os << colorizer.heading("nop") << " " << cloud.nop << " "
     << colorizer.longOption("frame") << " " << cloud.currentFrame << " "
     << colorizer.shortOption("box") << " " << gen::formatDumpBox(cloud.box)
     << "\n";
  return 0;
}

void writeOverlay(std::ostream &os, const char *label, const symm::Overlay &hit) {
  os << label << " " << hit.name << " rmsd " << hit.rmsd << " hausdorff "
     << hit.hausdorff << " backend " << hit.backend << "\n";
  os << "rotation";
  for (int i = 0; i < 3; i++) {
    for (int j = 0; j < 3; j++) {
      os << " " << hit.rotation(i, j);
    }
  }
  os << "\ntranslation " << hit.translation[0] << " " << hit.translation[1]
     << " " << hit.translation[2] << "\nperm";
  for (int p : hit.permutation) {
    os << " " << p;
  }
  os << "\n";
}

int cmdSymmetry(std::ostream &os, Cloud &cloud) {
  if (cloud.nop < 1 || cloud.box.size() < 3) {
    os << "symmetry needs a frame and a box\n";
    return 2;
  }
  Eigen::MatrixXd xyz(cloud.nop, 3);
  for (int i = 0; i < cloud.nop; i++) {
    const auto &p = cloud.pts[static_cast<size_t>(i)];
    xyz(i, 0) = p.x;
    xyz(i, 1) = p.y;
    xyz(i, 2) = p.z;
  }
  double rows[3][3];
  double corner[3];
  nneigh::dumpBoundsToH(cloud, rows, corner);
  Eigen::Matrix3d vectors;
  for (int i = 0; i < 3; i++) {
    for (int j = 0; j < 3; j++) {
      vectors(i, j) = rows[i][j];
    }
  }
  os << "symmetry backend " << symm::matcher() << "\n";
  // Labels first. A perfect cubic supercell then asks spglib for one
  // conventional cell, which is the same international symbol as the
  // full cell and does not grow with the supercell.
  std::vector<int> kind;
  symm::classifyIce(xyz, vectors, kind);
  symm::Space space;
  if (!symm::conventionalCrystalSpace(vectors, xyz, kind, 1e-3, space)) {
    space = symm::spaceGroup(vectors, xyz, 1e-3);
  }
  if (space.status == 0) {
    os << "space-group " << space.number << " " << space.symbol << "\n";
  } else if (space.status == 2) {
    os << "space-group off\n";
  } else {
    os << "space-group none\n";
  }
  const symm::Overlay whole = symm::best(xyz);
  if (whole.status == 0) {
    writeOverlay(os, "whole", whole);
    const symm::Group group = symm::pointGroup(xyz, 0.05);
    os << "point-group " << (group.status == 0 ? group.symbol : "off") << " "
       << group.nOperations << "\n";
  }
  std::map<std::string, int> tally;
  int unmatched = 0;
  bool wroteShell = false;
  for (int i = 0; i < cloud.nop; i++) {
    if (kind[static_cast<size_t>(i)] < 0) {
      unmatched++;
      continue;
    }
    const char *label =
        symm::name(static_cast<symm::Kind>(kind[static_cast<size_t>(i)]));
    tally[label] += 1;
    if (!wroteShell) {
      const Eigen::MatrixXd shell = symm::iceShell(xyz, vectors, i);
      const symm::Overlay hit = symm::best(shell);
      if (hit.status == 0) {
        writeOverlay(os, "shell", hit);
        wroteShell = true;
      }
    }
  }
  os << "shells";
  for (const auto &item : tally) {
    os << " " << item.first << " " << item.second;
  }
  os << " unmatched " << unmatched << "\n";
  return 0;
}

site::Kind kindFromName(std::string_view name) {
  if (name == "unspecified") {
    return site::Kind::unspecified;
  }
  if (name == "cationHead") {
    return site::Kind::cationHead;
  }
  if (name == "anion") {
    return site::Kind::anion;
  }
  if (name == "tail") {
    return site::Kind::tail;
  }
  if (name == "donorH") {
    return site::Kind::donorH;
  }
  if (name == "acceptor") {
    return site::Kind::acceptor;
  }
  if (name == "polar") {
    return site::Kind::polar;
  }
  if (name == "apolar") {
    return site::Kind::apolar;
  }
  if (name == "waterO") {
    return site::Kind::waterO;
  }
  if (name == "waterH") {
    return site::Kind::waterH;
  }
  if (name == "solvent") {
    return site::Kind::solvent;
  }
  throw std::invalid_argument("unknown site kind '" + std::string(name) + "'");
}

site::Table parseSiteSpec(std::string_view spec, site::Family family) {
  site::Table table;
  table.family = family;
  std::size_t start = 0;
  while (start <= spec.size()) {
    const std::size_t comma = spec.find(',', start);
    const auto raw =
        spec.substr(start, comma == std::string_view::npos
                               ? std::string_view::npos
                               : comma - start);
    start = (comma == std::string_view::npos) ? spec.size() + 1 : comma + 1;
    const auto token = trimView(raw);
    if (token.empty()) {
      continue;
    }
    const auto eq = token.find('=');
    if (eq == std::string_view::npos) {
      throw std::invalid_argument("site spec token '" + std::string(token) +
                                  "' is not key=value");
    }
    const auto key = trimView(token.substr(0, eq));
    const auto val = trimView(token.substr(eq + 1));
    if (key.empty() || val.empty()) {
      throw std::invalid_argument("site spec token '" + std::string(token) +
                                  "' is not key=value");
    }
    if (key == "family") {
      table.family = site::parseFamily(val);
      continue;
    }
    int typeId = 0;
    try {
      typeId = parseIntegral<int>(key);
    } catch (const ParsingException &) {
      throw std::invalid_argument("site spec type '" + std::string(key) +
                                  "' is not an integer");
    }
    table.typeToKind[typeId] = kindFromName(val);
  }
  return table;
}

void countIonTypes(const Cloud &ions, int &nCation, int &nAnion) {
  nCation = 0;
  nAnion = 0;
  for (const auto &pt : ions.pts) {
    if (pt.type == 1) {
      ++nCation;
    } else {
      ++nAnion;
    }
  }
}

double meanCageDegree(const Cloud &ions, double cutoff) {
  if (ions.nop == 0) {
    return 0.0;
  }
  const auto nList = nneigh::neighList(cutoff, ions, 1, 2);
  double sum = 0.0;
  int nI = 0;
  const int nRows = static_cast<int>(nList.size());
  for (int i = 0; i < ions.nop; ++i) {
    if (ions.pts[static_cast<std::size_t>(i)].type != 1) {
      continue;
    }
    ++nI;
    if (i >= nRows || nList[static_cast<std::size_t>(i)].empty()) {
      continue;
    }
    sum += static_cast<double>(nList[static_cast<std::size_t>(i)].size() - 1);
  }
  return nI > 0 ? sum / static_cast<double>(nI) : 0.0;
}

int uniqueTypeCount(const Cloud &cloud) {
  std::set<int> types;
  for (const auto &pt : cloud.pts) {
    types.insert(pt.type);
  }
  return static_cast<int>(types.size());
}

int cmdCnIons(std::ostream &os, Cloud &cloud, double cutoff,
              const site::Table &table) {
  const auto ions = site::ionCloud(cloud, table);
  int nCation = 0;
  int nAnion = 0;
  countIonTypes(ions, nCation, nAnion);
  const double degree = meanCageDegree(ions, cutoff);
  os << "cage ionCloud types 1 2 cutoff " << cutoff << " degree " << degree
     << " nCation " << nCation << " nAnion " << nAnion << "\n";
  return 0;
}

int cmdPairs(std::ostream &os, Cloud &cloud, const site::Table &table) {
  const auto ions = site::ionCloud(cloud, table);
  const auto pairs = nneigh::mutualNearestUnlike(ions, 1, 2);
  int nCation = 0;
  int nAnion = 0;
  countIonTypes(ions, nCation, nAnion);
  os << "contact-pair count " << pairs.size() << " nCation " << nCation
     << " nAnion " << nAnion << "\n";
  return 0;
}

int cmdDomains(std::ostream &os, Cloud &cloud, double cutoff,
               const site::Table &table, site::Kind subset) {
  std::vector<bool> mask(static_cast<std::size_t>(cloud.nop), false);
  for (const int i : site::indicesOf(cloud, table, subset)) {
    mask[static_cast<std::size_t>(i)] = true;
  }
  const auto idxList = nneigh::getNewNeighbourListByIndex(cloud, cutoff);
  std::vector<std::vector<int>> idList(idxList.size());
  for (std::size_t i = 0; i < idxList.size(); ++i) {
    idList[i].reserve(idxList[i].size());
    for (const int idx : idxList[i]) {
      idList[i].push_back(cloud.pts[static_cast<std::size_t>(idx)].atomID);
    }
  }
  const auto d = clump::largestDomain(cloud, idList, mask);
  const char *name =
      subset == site::Kind::apolar ? "apolar" : "polar";
  os << "subset " << name << " n " << d.subset << " largest " << d.largest
     << " P " << d.percolation << "\n";
  return 0;
}

int cmdDensityZ(std::ostream &os, Cloud &cloud, int typeI, int bins, int axis) {
  if (bins <= 0) {
    const int a = (axis >= 0 && axis <= 2) ? axis : 2;
    const double span =
        (static_cast<int>(cloud.box.size()) > a)
            ? cloud.box[static_cast<std::size_t>(a)]
            : 0.0;
    bins = std::max(1, static_cast<int>(rgsafemath::round_inline(span / 0.1)));
  }
  const auto d = site::densityZ(cloud, typeI, bins, axis);
  os << "# z rho\n";
  for (std::size_t i = 0; i < d.z.size(); ++i) {
    os << d.z[i] << " " << d.rho[i] << "\n";
  }
  return 0;
}

std::vector<std::vector<int>> sixRings(const std::vector<std::vector<int>> &rings) {
  std::vector<std::vector<int>> six;
  six.reserve(rings.size());
  for (const auto &r : rings) {
    if (r.size() == 6) {
      six.push_back(r);
    }
  }
  return six;
}

// Same degree bound as the primitive store.
// Above that bound a carried update would keep every ring size.
// That list exhausted memory on a 3.5 A bcc frame.
// A cage reads size 6.
// The updater is dropped and the frame is searched at that size only.
constexpr int kDenseNeighbourDegree = 64;

bool denseNeighbourhood(const std::vector<std::vector<int>> &idx) {
  int maxDeg = 0;
  const int n = static_cast<int>(idx.size());
  for (int i = 0; i < n; ++i) {
    int deg = 0;
    for (const int w : idx[static_cast<std::size_t>(i)]) {
      if (w >= 0 && w < n && w != i) {
        ++deg;
      }
    }
    if (deg > maxDeg) {
      maxDeg = deg;
    }
  }
  return maxDeg > kDenseNeighbourDegree;
}

//! The graphs one command builds on a frame, each with its own carried state
enum class GraphSlot { single, strict, permissive };

/** Rings and cage affiliation carried from one frame to the next.
 *  A frame walk on one worker visits frames in order through a single
 *  instance, so RingUpdater and AffiliationUpdater redo only the part of
 *  each frame near a changed bond. Their results equal ringNetwork and
 *  cageAffiliation on the same frame. Single frames, parallel workers and
 *  --rebuild use an instance with carry off, which recomputes every call.
 */
class FrameCarry {
public:
  using Rows = std::vector<std::vector<int>>;

  explicit FrameCarry(bool carry) : carry_(carry) {}

  const Rows &rings(GraphSlot slot, const Rows &idx, int depth) {
    const int key = static_cast<int>(slot);
    if (!carry_ || denseNeighbourhood(idx)) {
      ringUpdaters_.erase({key, depth});
      return scratchRings_[key] = primitive::ringNetwork(idx, depth);
    }
    auto it = ringUpdaters_.find({key, depth});
    if (it == ringUpdaters_.end()) {
      it = ringUpdaters_.emplace(std::make_pair(key, depth),
                                 primitive::RingUpdater(depth))
               .first;
    }
    return it->second.update(idx);
  }

  // Six-membered rings only.
  // A cold frame does not search for shorter rings.
  // A carried sparse frame updates the full network.
  // That update drops the other sizes.
  // A dense frame never builds that network.
  const Rows &hexRings(GraphSlot slot, const Rows &idx) {
    const int key = static_cast<int>(slot) + 8;
    if (!carry_ || denseNeighbourhood(idx)) {
      ringUpdaters_.erase({static_cast<int>(slot), 6});
      return scratchRings_[key] = primitive::ringNetworkMinSize(idx, 6, 6);
    }
    return scratchRings_[key] = sixRings(rings(slot, idx, 6));
  }

  const ring::CageAffiliation &affiliation(GraphSlot slot, const Rows &six,
                                           const Rows &idx) {
    const int key = static_cast<int>(slot);
    if (!carry_) {
      return scratchAffiliation_[key] = ring::cageAffiliation(six, idx);
    }
    return affiliationUpdaters_[key].update(six, idx);
  }

private:
  bool carry_;
  std::map<std::pair<int, int>, primitive::RingUpdater> ringUpdaters_;
  std::map<int, ring::AffiliationUpdater> affiliationUpdaters_;
  std::map<int, Rows> scratchRings_;
  std::map<int, ring::CageAffiliation> scratchAffiliation_;
};

// Label-independent topology keys of the bonded graph: one key per atom
// for the rooted neighbourhood within `hops` bonds, the histogram of keys,
// the primitive ring census, and a frame key over all of it.
// One LAMMPS dump frame with an extra per-atom column, so OVITO, VMD or a
// script can color a trajectory by what the engine decided. `values` is
// indexed like `cloud.pts`; missing entries write 0.
void writePerAtomDump(const std::string &path, const Cloud &cloud, const std::string &column,
                      const std::vector<int> &values) {
  // --jobs workers append to one file; a frame block must not interleave.
  static std::mutex appendMu;
  std::lock_guard<std::mutex> lock(appendMu);
  seams::ResultFile out("per-atom dump ");
  out.open(path, std::ios::app);
  out << "ITEM: TIMESTEP\n" << cloud.currentFrame << "\n";
  out << "ITEM: NUMBER OF ATOMS\n" << cloud.nop << "\n";
  gen::writeDumpBoxBounds(out, cloud);
  out << "ITEM: ATOMS id type x y z " << column << "\n";
  for (int i = 0; i < cloud.nop; ++i) {
    const auto &pt = cloud.pts[static_cast<std::size_t>(i)];
    const int v = values[static_cast<std::size_t>(i)];
    out << pt.atomID << ' ' << pt.type << ' ' << pt.x << ' ' << pt.y << ' ' << pt.z << ' ' << v
        << '\n';
  }
  out.close();
}

int cmdFingerprint(std::ostream &os, FrameCarry &carry, Cloud &cloud,
                   double cutoff, int typeI, int k,
                   const std::string &graphName, int hops, bool colorTypes,
                   const std::string &libraryPath, const std::string &emitLabel,
                   const std::string &perAtomPath = {}, bool byAtom = false) {
  if (cloud.nop == 0) {
    os << colorizer.heading("nop") << " 0\n";
    return 0;
  }
  const int typ = typeOf(cloud, typeI);
  const double cand = cutoff + 1.5;
  // the seeded assignment is two graphs; a fingerprint wants one, so the
  // cages default falls back to the cutoff graph here
  const std::string name =
      (graphName.empty() || graphName == "seeded") ? std::string("cutoff") : graphName;
  const auto graph = nneigh::bondGraphFromName(name);
  std::vector<std::vector<int>> nList;
  if (graph == nneigh::BondGraph::Cutoff) {
    nList = nneigh::neighListO(cutoff, cloud, typ);
  } else {
    const bool mutual = graph == nneigh::BondGraph::KnnMutual;
    nList = nneigh::kNearestNeighbourList(cloud, k, cand, typ, mutual);
  }
  const auto rows = nneigh::neighbourListByIndex(cloud, nList);
  std::vector<int> colors;
  if (colorTypes) {
    colors.reserve(static_cast<std::size_t>(cloud.nop));
    for (int i = 0; i < cloud.nop; ++i) {
      colors.push_back(cloud.pts[static_cast<std::size_t>(i)].type);
    }
    colors.resize(rows.size(), 0);
  }
  const auto fp = topo::fingerprint(rows, hops, 7, colors);
  if (!emitLabel.empty()) {
    topo::KeyLibrary lib;
    topo::addToLibrary(lib, fp, emitLabel);
    os << topo::writeLibrary(lib);
    return 0;
  }
  if (!libraryPath.empty()) {
    // several libraries, comma separated, at different depths: the
    // deepest that knows an atom names it
    std::vector<topo::KeyLibrary> libs;
    std::size_t start = 0;
    while (start <= libraryPath.size()) {
      std::size_t comma = libraryPath.find(',', start);
      if (comma == std::string::npos) {
        comma = libraryPath.size();
      }
      const std::string path = libraryPath.substr(start, comma - start);
      start = comma + 1;
      if (path.empty()) {
        continue;
      }
      std::ifstream in(path);
      if (!in) {
        throw std::runtime_error("cannot read key library " + path);
      }
      std::stringstream buf;
      buf << in.rdbuf();
      libs.push_back(topo::readLibrary(buf.str()));
    }
    const auto match = libs.size() == 1 ? topo::matchLibrary(fp, libs.front())
                                        : topo::matchLibraries(rows, libs, 7, colors);
    if (!perAtomPath.empty()) {
      // label index in sorted order of the labels seen, 0 for unmatched
      std::vector<std::string> labels;
      for (const auto &kv : match.counts) {
        if (!kv.first.empty()) {
          labels.push_back(kv.first);
        }
      }
      std::vector<int> values(static_cast<std::size_t>(cloud.nop), 0);
      for (std::size_t a = 0; a < match.labels.size() && a < values.size(); ++a) {
        const auto it = std::find(labels.begin(), labels.end(), match.labels[a]);
        values[a] = it == labels.end() ? 0 : static_cast<int>(it - labels.begin()) + 1;
      }
      writePerAtomDump(perAtomPath, cloud, "label", values);
      os << colorizer.longOption("labels");
      for (std::size_t i = 0; i < labels.size(); ++i) {
        os << " " << i + 1 << "=" << labels[i];
      }
      os << " ";
    }
    os << colorizer.heading("nop") << " " << rows.size() << " "
       << colorizer.longOption("graph") << " " << name << " "
       << colorizer.longOption("hops") << " " << hops << " "
       << colorizer.longOption("method") << " " << fp.method << " "
       << colorizer.longOption("matched") << " " << match.matched;
    for (const auto &kv : match.counts) {
      os << " " << (kv.first.empty() ? std::string("unmatched") : kv.first) << "=" << kv.second;
    }
    if (libs.size() > 1) {
      std::map<int, int> byDepth;
      for (const int d : match.depth) {
        if (d > 0) {
          byDepth[d] += 1;
        }
      }
      os << " " << colorizer.longOption("depth");
      for (auto it = byDepth.rbegin(); it != byDepth.rend(); ++it) {
        os << " " << it->first << "=" << it->second;
      }
    }
    os << "\n";
    return 0;
  }
  os << colorizer.heading("nop") << " " << rows.size() << " "
     << colorizer.longOption("graph") << " " << name << " "
     << colorizer.longOption("hops") << " " << hops << " "
     << colorizer.longOption("method") << " " << fp.method << " "
     << colorizer.longOption("key") << " " << fp.key << " "
     << colorizer.longOption("classes") << " " << fp.classes.size() << " "
     << colorizer.longOption("rings");
  for (std::size_t sz = 3; sz < fp.ringCensus.size(); ++sz) {
    os << " " << sz << ":" << fp.ringCensus[sz];
  }
  if (byAtom) {
    std::vector<int> species(rows.size(), 0);
    for (int i = 0; i < cloud.nop && static_cast<std::size_t>(i) < species.size(); ++i) {
      species[static_cast<std::size_t>(i)] = cloud.pts[static_cast<std::size_t>(i)].type;
    }
    // by-atom prints a size count per atom. The search tallies those
    // counts and does not store the rings.
    const int depth = std::max(hops, 6);
    const auto counted = primitive::atomRingSizeCounts(rows, depth);
    const int stride = depth + 1;
    std::vector<cage::FormerRow> table;
    table.reserve(rows.size());
    for (int i = 0; i < static_cast<int>(rows.size()); ++i) {
      cage::FormerRow row;
      row.index = i;
      row.species = static_cast<std::size_t>(i) < species.size()
                        ? species[static_cast<std::size_t>(i)]
                        : 0;
      for (const int nb : rows[static_cast<std::size_t>(i)]) {
        if (nb == i) {
          continue;
        }
        row.coord += 1;
        if (nb < 0 || static_cast<std::size_t>(nb) >= species.size()) {
          continue;
        }
        if (species[static_cast<std::size_t>(nb)] == row.species) {
          row.homopolar += 1;
        }
      }
      for (int sz = 3; sz <= depth; ++sz) {
        const int c = counted[static_cast<std::size_t>(i) * static_cast<std::size_t>(stride) +
                              static_cast<std::size_t>(sz)];
        if (c != 0) {
          row.rings.emplace(sz, c);
        }
      }
      table.push_back(std::move(row));
    }
    os << "\n";
    for (const auto &row : table) {
      os << "atom " << row.index << " species " << row.species << " coord " << row.coord
         << " homopolar " << row.homopolar << " rings";
      for (const auto &kv : row.rings) {
        os << " " << kv.first << ":" << kv.second;
      }
      os << "\n";
    }
    return 0;
  }
  // the most populated classes, largest first
  std::vector<std::pair<int, std::string>> top;
  for (const auto &kv : fp.classes) {
    top.emplace_back(kv.second, kv.first);
  }
  std::sort(top.begin(), top.end(), [](const auto &a, const auto &b) {
    return a.first != b.first ? a.first > b.first : a.second < b.second;
  });
  if (!perAtomPath.empty()) {
    // class rank by population, 1 the most populated
    std::map<std::string, int> rank;
    for (std::size_t t = 0; t < top.size(); ++t) {
      rank[top[t].second] = static_cast<int>(t) + 1;
    }
    std::vector<int> values(static_cast<std::size_t>(cloud.nop), 0);
    for (std::size_t a = 0; a < fp.atomKeys.size() && a < values.size(); ++a) {
      values[a] = rank[fp.atomKeys[a]];
    }
    writePerAtomDump(perAtomPath, cloud, "class", values);
  }
  os << " " << colorizer.longOption("top");
  for (std::size_t t = 0; t < top.size() && t < 5; ++t) {
    os << " " << top[t].second << "=" << top[t].first;
  }
  os << "\n";
  return 0;
}

// Ions read against the seeded cage assignment of the water: how many sit
// in ice, at the front, or in liquid by their first water shell.
int cmdIons(std::ostream &os, FrameCarry &carry, Cloud &cloud, double cutoff,
            int typeI, int k,
            bool complete, const std::vector<int> &ionTypes, double ionCutoff,
            const std::string &perAtomPath = {},
            const std::vector<int> &waterTypes = {}) {
  if (cloud.nop == 0) {
    os << colorizer.heading("nop") << " 0\n";
    return 0;
  }
  int typ = typeOf(cloud, typeI);
  if (!ionTypes.empty() &&
      std::find(ionTypes.begin(), ionTypes.end(), typ) != ionTypes.end()) {
    for (int i = 0; i < cloud.nop; ++i) {
      const int t = cloud.pts[static_cast<std::size_t>(i)].type;
      if (std::find(ionTypes.begin(), ionTypes.end(), t) == ionTypes.end()) {
        typ = t;
        break;
      }
    }
  }
  const double cand = cutoff + 1.5;
  auto graphs =
      waterTypes.empty()
          ? nneigh::kNearestNeighbourPair(cloud, k, cand, typ)
          : nneigh::kNearestNeighbourPair(cloud, k, cand, waterTypes);
  auto idxS = nneigh::neighbourListByIndex(cloud, graphs.first);
  auto idxU = nneigh::neighbourListByIndex(cloud, graphs.second);
  const auto &sixS = carry.hexRings(GraphSlot::strict, idxS);
  const auto &sixU = carry.hexRings(GraphSlot::permissive, idxU);
  const auto aff = ring::seededCageAffiliation(
      sixS, carry.affiliation(GraphSlot::strict, sixS, idxS), sixU,
      carry.affiliation(GraphSlot::permissive, sixU, idxU), idxU, complete);
  std::vector<bool> ice(static_cast<std::size_t>(cloud.nop), false);
  int nIce = 0;
  for (std::size_t i = 0; i < ice.size() && i < aff.hc.size(); ++i) {
    if (!isWaterType(cloud.pts[i].type, waterTypes)) {
      continue;
    }
    ice[i] = aff.hc[i] || aff.ddc[i];
    nIce += ice[i] ? 1 : 0;
  }
  std::vector<int> ions;
  for (int i = 0; i < cloud.nop; ++i) {
    const int t = cloud.pts[static_cast<std::size_t>(i)].type;
    if (std::find(ionTypes.begin(), ionTypes.end(), t) != ionTypes.end()) {
      ions.push_back(i);
    }
  }
  const auto env = waterTypes.empty()
                       ? site::ionEnvironment(cloud, ice, ions, typ, ionCutoff)
                       : site::ionEnvironment(cloud, ice, ions, waterTypes, ionCutoff);
  if (!perAtomPath.empty()) {
    // water: 0 liquid, 1 ice; ions: 2 liquid, 3 front, 4 ice
    std::vector<int> values(static_cast<std::size_t>(cloud.nop), 0);
    for (std::size_t i = 0; i < values.size() && i < ice.size(); ++i) {
      values[i] = ice[i] ? 1 : 0;
    }
    for (std::size_t i = 0; i < env.ion.size(); ++i) {
      values[static_cast<std::size_t>(env.ion[i])] = 2 + static_cast<int>(env.state[i]);
    }
    writePerAtomDump(perAtomPath, cloud, "state", values);
  }
  double meanShell = 0.0;
  double meanFraction = 0.0;
  for (std::size_t i = 0; i < env.ion.size(); ++i) {
    meanShell += env.shell[i];
    meanFraction += env.iceFraction[i];
  }
  if (!env.ion.empty()) {
    meanShell /= static_cast<double>(env.ion.size());
    meanFraction /= static_cast<double>(env.ion.size());
  }
  const auto census = site::iceClusterIonCensus(cloud, ice, idxU, ions, ionCutoff);
  int ionsInIce = 0;
  for (int n : census.ionsInCluster) {
    ionsInIce += n;
  }
  int nCapped = 0;
  int nBroken = 0;
  for (const auto &shell : env.members) {
    nCapped += static_cast<int>(site::cappedRings(sixS, shell, 6).size());
    nBroken += static_cast<int>(site::brokenRings(idxS, shell, 6).size());
  }
  os << colorizer.heading("nop") << " " << cloud.nop << " "
     << colorizer.longOption("ice") << " " << nIce << " "
     << colorizer.longOption("ions") << " " << env.ion.size() << " "
     << colorizer.longOption("in-ice") << " " << env.nIce << " "
     << colorizer.longOption("front") << " " << env.nFront << " "
     << colorizer.longOption("liquid") << " " << env.nLiquid << " "
     << colorizer.longOption("shell") << " " << meanShell << " "
     << colorizer.longOption("shell-ice") << " " << meanFraction << " "
     << colorizer.longOption("clusters") << " " << census.nClusters << " "
     << colorizer.longOption("ions-in-ice") << " " << ionsInIce << " "
     << colorizer.longOption("capped") << " " << nCapped << " "
     << colorizer.longOption("broken") << " " << nBroken << "\n";
  return 0;
}

int cmdRdf(std::ostream &os, Cloud &cloud, double rmax, int bins, int typeI,
           int typeJ) {
  if (bins <= 0) {
    bins = std::max(1, static_cast<int>(rgsafemath::round_inline(rmax / 0.1)));
  }
  const int typI = typeOf(cloud, typeI);
  const int typJ = typeJ > 0 ? typeJ : typI;
  const auto gr = rdf::partialRdf(cloud, typI, typJ, rmax, bins);
  os << "# r g count\n";
  os << "# types " << typI << " " << typJ << " rmax " << rmax << " bins "
     << bins << " volume " << gr.volume << "\n";
  for (std::size_t i = 0; i < gr.r.size(); ++i) {
    os << gr.r[i] << " " << gr.g[i] << " " << gr.count[i] << "\n";
  }
  return 0;
}

int cmdCn(std::ostream &os, Cloud &cloud, double rmax, int bins, int typeI,
          int typeJ) {
  if (bins <= 0) {
    bins = std::max(1, static_cast<int>(rgsafemath::round_inline(rmax / 0.1)));
  }
  const int typI = typeOf(cloud, typeI);
  const int typJ = typeJ > 0 ? typeJ : typI;
  const auto gr = rdf::partialRdf(cloud, typI, typJ, rmax, bins);
  const double rhoJ =
      (gr.volume > 0.0) ? static_cast<double>(gr.nJ) / gr.volume : 0.0;
  const double cn = rdf::coordinationNumber(gr, rmax, rhoJ);
  os << "# site-site\n";
  os << "# types " << typI << " " << typJ << " cutoff " << rmax << " cn "
     << cn << " nI " << gr.nI << " nJ " << gr.nJ << " volume " << gr.volume
     << "\n";
  return 0;
}

int cmdRings(std::ostream &os, Cloud &cloud, double cutoff, int typeI, int maxSize,
              const std::vector<int> &waterTypes = {}) {
  if (maxSize < 3) {
    maxSize = 6;
  }
  const int typ = typeOf(cloud, typeI);
  // The printed line is the size histogram.
  // Storing one vector per ring does not scale on a dense cutoff cell.
  std::vector<std::vector<int>> idx;
  if (!waterTypes.empty()) {
    const auto ids = cutoffWater(cloud, cutoff, typ, waterTypes);
    idx = nneigh::neighbourListByIndex(cloud, ids);
  } else {
    std::vector<int> subset;
    const std::vector<int> *sub = nullptr;
    if (typ > 0) {
      subset.reserve(static_cast<std::size_t>(cloud.nop));
      for (int i = 0; i < cloud.nop; ++i) {
        if (cloud.pts[static_cast<std::size_t>(i)].type == typ) {
          subset.push_back(i);
        }
      }
      sub = &subset;
    }
    std::vector<int> offsets;
    std::vector<int> cols;
    if (nneigh::orthoFullCsr(cloud, sub, cutoff, offsets, cols, false)) {
      const int n = static_cast<int>(offsets.size()) - 1;
      idx.assign(static_cast<std::size_t>(std::max(n, 0)), {});
      for (int i = 0; i < n; ++i) {
        const int a = offsets[static_cast<std::size_t>(i)];
        const int b = offsets[static_cast<std::size_t>(i + 1)];
        auto &row = idx[static_cast<std::size_t>(i)];
        row.reserve(static_cast<std::size_t>(std::max(b - a, 0) + 1));
        row.push_back(i);
        if (a >= 0 && b >= a && b <= static_cast<int>(cols.size())) {
          row.insert(row.end(), cols.begin() + a, cols.begin() + b);
        }
      }
    } else {
      const auto ids = nneigh::neighListO(cutoff, cloud, typ);
      idx = nneigh::neighbourListByIndex(cloud, ids);
    }
  }
  const auto hist = primitive::ringCensusCounts(idx, maxSize);
  std::size_t total = 0;
  for (int count : hist) {
    if (count > 0) {
      total += static_cast<std::size_t>(count);
    }
  }
  os << "nop " << cloud.nop << " rings " << total << "\n";
  for (int size = 0; size < static_cast<int>(hist.size()); ++size) {
    if (hist[static_cast<std::size_t>(size)] > 0) {
      os << size << " " << hist[static_cast<std::size_t>(size)] << "\n";
    }
  }
  return 0;
}

int cmdPrisms(std::ostream &os, Cloud &cloud, double cutoff, int typeI) {
  const int typ = typeOf(cloud, typeI);
  const auto ids = nneigh::kNearestNeighbourList(cloud, chill::chillPlusNeighbours,
                                      cutoff + chill::chillPlusMutualPadding, typ, true);
  const auto idx = nneigh::neighbourListByIndex(cloud, ids);
  const auto rings = primitive::ringNetwork(idx, 6);
  os << "nop " << cloud.nop << "\n";
  int perfectSum = 0;
  int imperfectSum = 0;
  for (int size = 3; size <= 6; ++size) {
    const auto one = ring::getSingleRingSize(rings, size);
    std::vector<ring::strucType> ringType(one.size());
    std::vector<double> rmsd(static_cast<std::size_t>(std::max(cloud.nop, 0)), -1.0);
    int perfect = 0;
    int imperfect = 0;
    if (!one.empty()) {
      ring::findPrisms(one, ringType, perfect, imperfect, idx, cloud, rmsd, false);
    }
    perfectSum += perfect;
    imperfectSum += imperfect;
    os << "size " << size << " perfect " << perfect << " imperfect " << imperfect
       << "\n";
  }
  os << "perfect " << perfectSum << " imperfect " << imperfectSum << "\n";
  return 0;
}

int cmdCluster(std::ostream &os, Cloud &cloud, double cutoff, int typeI) {
  const int typ = typeOf(cloud, typeI);
  const auto ids = nneigh::neighListO(cutoff, cloud, typ);
  // An XYZ, CON or chemfiles frame can hold every type of its file. The rows
  // join atoms of one type, and the subset holds the same atoms.
  std::vector<bool> mask;
  mask.reserve(cloud.pts.size());
  for (const auto &pt : cloud.pts) {
    mask.push_back(pt.type == typ);
  }
  const auto domain = clump::largestDomain(cloud, ids, mask);
  os << "nop " << cloud.nop << " largest " << domain.largest << " subset "
     << domain.subset << " percolation " << domain.percolation << "\n";
  return 0;
}

// The label column is the seams_label integer, the same table the C API
// and the engine hooks report.
void writeLabelDump(const std::string &path, const Cloud &cloud) {
  if (path.empty()) {
    return;
  }
  std::vector<int> values(static_cast<std::size_t>(cloud.nop));
  for (int i = 0; i < cloud.nop; ++i) {
    values[static_cast<std::size_t>(i)] =
        static_cast<int>(cloud.pts[static_cast<std::size_t>(i)].iceType);
  }
  writePerAtomDump(path, cloud, "label", values);
}

// CHILL and CHILL+ read one graph: cutoff (the default) or mutual. The
// cages default (seeded) falls back to cutoff.
std::vector<std::vector<int>>
chillGraph(Cloud &cloud, double cutoff, int typ, const std::string &graphName,
           const std::vector<int> &waterTypes) {
  const std::string name =
      (graphName.empty() || graphName == "seeded") ? std::string("cutoff") : graphName;
  const auto graph = nneigh::bondGraphFromName(name);
  if (graph == nneigh::BondGraph::Cutoff) {
    return cutoffWater(cloud, cutoff, typ, waterTypes);
  }
  if (graph != nneigh::BondGraph::KnnMutual) {
    throw std::invalid_argument("CHILL and CHILL+ take --graph cutoff or mutual");
  }
  return waterGraph(cloud, cutoff, typ, waterTypes, 4, true);
}

int cmdChillPlus(std::ostream &os, FrameCarry &carry, Cloud &cloud,
                 double cutoff, int typeI,
                 const std::string &graphName, const std::string &ruleSpec,
                 bool layers = false,
                 bool tumLayers = false, int axis = 2, double layerWidth = 3.7,
                 const std::vector<int> &waterTypes = {},
                 const std::string &perAtomPath = {}) {
  if (cloud.nop == 0) {
    printCounts(os, cloud);
    return 0;
  }
  const int typ = typeOf(cloud, typeI);
  const auto rule = chill::chillPlusRuleFromFile(ruleSpec);
  const std::string graphKind =
      (graphName.empty() || graphName == "seeded") ? std::string("cutoff") : graphName;
  // Published cutoff is one cell walk and the fused q3. Building the
  // atom-ID rows and classifying them again is the slow command.
  bool fused = false;
  std::vector<std::vector<int>> nList;
  if (rule == chill::ChillPlusRule::Published && graphKind == "cutoff") {
    fused = chill::chillPlusPublishedCutoff(cloud, cutoff, typ);
  }
  if (!fused || tumLayers) {
    nList = chillGraph(cloud, cutoff, typ, graphName, waterTypes);
  }
  if (!fused) {
    chill::applyChillPlus(cloud, nList, rule, false);
  }
  chill::clearIceTypesExcept(cloud, waterTypes);
  printCounts(os, cloud, waterTypes);
  writeLabelDump(perAtomPath, cloud);
  if (layers) {
    const auto st = topoparam::layerCubicity(cloud, axis, layerWidth);
    os << colorizer.longOption("phi-c") << " " << st.phiC << " "
       << colorizer.longOption("stack") << " " << st.sequence << "\n";
  }
  if (tumLayers) {
    auto idx = nneigh::neighbourListByIndex(cloud, nList);
    const auto &six = carry.hexRings(GraphSlot::single, idx);
    const auto planes = ring::stackingPlanes(six, idx);
    const auto st =
        topoparam::tumLayerStack(cloud, six, planes.basal, planes.equatorial,
                                 axis, layerWidth);
    os << colorizer.longOption("tum-phi-c") << " " << st.phiC << " "
       << colorizer.longOption("tum-stack") << " " << st.sequence << "\n";
  }
  return 0;
}

int cmdChill(std::ostream &os, Cloud &cloud, double cutoff, int typeI,
             const std::string &graphName,
             const std::vector<int> &waterTypes = {},
             const std::string &perAtomPath = {}) {
  if (cloud.nop == 0) {
    printCounts(os, cloud);
    return 0;
  }
  const int typ = typeOf(cloud, typeI);
  auto nList = chillGraph(cloud, cutoff, typ, graphName, waterTypes);
  chill::getCorrel(cloud, nList, false);
  chill::getIceTypeNoPrint(cloud, nList, false);
  chill::clearIceTypesExcept(cloud, waterTypes);
  printCounts(os, cloud, waterTypes);
  writeLabelDump(perAtomPath, cloud);
  return 0;
}

int cmdF4(std::ostream &os, Cloud &cloud, double cutoff, int typeI, int hType) {
  if (cloud.nop == 0) {
    os << colorizer.heading("nop") << " 0 "
       << colorizer.longOption("f4") << " nan\n";
    return 0;
  }
  int typ = typeI;
  if (typ <= 0) {
    for (const auto &p : cloud.pts) {
      if (p.type != hType) {
        typ = p.type;
        break;
      }
    }
  }
  if (typ <= 0) {
    typ = typeOf(cloud, typeI);
  }
  const double cand = cutoff + 1.5;
  auto nList = nneigh::kNearestNeighbourList(cloud, 4, cand, typ, true);
  const auto f4 = topoparam::rodgerF4(cloud, nList, typ, hType);
  int nFinite = 0;
  for (double v : f4) {
    nFinite += std::isfinite(v) ? 1 : 0;
  }
  os << colorizer.heading("nop") << " " << cloud.nop << " "
     << colorizer.longOption("f4") << " " << topoparam::meanFinite(f4) << " "
     << colorizer.longOption("n") << " " << nFinite << "\n";
  return 0;
}

std::vector<int> steinhardtOrders(const std::string &spec) {
  const std::string text = spec.empty() ? std::string("4,6") : spec;
  std::vector<int> orders;
  std::string part;
  std::istringstream in(text);
  while (std::getline(in, part, ',')) {
    const auto raw = trimView(part);
    if (raw.empty()) {
      continue;
    }
    const int order = parseIntegral<int>(raw);
    if (order != 3 && order != 4 && order != 6 && order != 8 && order != 12) {
      throw std::invalid_argument(
          "steinhardt --l wants degrees from 3,4,6,8,12");
    }
    if (std::find(orders.begin(), orders.end(), order) == orders.end()) {
      orders.push_back(order);
    }
  }
  if (orders.empty()) {
    throw std::invalid_argument("steinhardt --l needs at least one degree");
  }
  return orders;
}

int cmdSteinhardt(std::ostream &os, Cloud &cloud, double cutoff, int typeI,
                  const std::string &orderSpec) {
  if (cloud.nop == 0) {
    os << colorizer.heading("nop") << " 0\n";
    return 0;
  }
  const int typ = typeOf(cloud, typeI);
  const auto orders = steinhardtOrders(orderSpec);
  const bool both = std::find(orders.begin(), orders.end(), 4) != orders.end() &&
                    std::find(orders.begin(), orders.end(), 6) != orders.end();
  chill::SteinhardtQl q4;
  chill::SteinhardtQl q6;
  // One neighbour list for the two degrees. Each harmonic is the cutoff
  // kernel, so a lone --l 4 or --l 6 is unchanged.
  const bool paired =
      both && chill::steinhardtQ4Q6Cutoff(cloud, cutoff, typ, true, q4, q6);
  os << colorizer.heading("nop") << " " << cloud.nop;
  for (const int order : orders) {
    // Degrees 4 and 6 take the solid-harmonic kernel inside the cutoff
    // call. A degree that was not named is not computed. --l 3,4,6,12
    // is the former four-degree line. Degrees 4 and 6 reuse the paired
    // cutoff list when it was built.
    chill::SteinhardtQl single;
    if (!(paired && (order == 4 || order == 6))) {
      single = chill::steinhardtQlCutoff(cloud, cutoff, order, typ, true);
    }
    const chill::SteinhardtQl &q =
        (paired && order == 4) ? q4 : (paired && order == 6) ? q6 : single;
    const std::string tag = "q" + std::to_string(order);
    os << " " << colorizer.longOption(tag) << " " << topoparam::meanFinite(q.ql)
       << " " << colorizer.longOption(tag + "bar") << " "
       << topoparam::meanFinite(q.qlBar);
  }
  os << "\n";
  return 0;
}

//! The options of the soap command.
struct SoapFlags {
  int radial = 4;
  int degree = 4;
  double sigma = 0.5;
  std::string route;
};

chill::SoapRoute soapRouteOf(const std::string &name) {
  if (name.empty()) {
    return chill::SoapRoute::process;
  }
  for (const auto route : {chill::SoapRoute::component, chill::SoapRoute::angle}) {
    if (name == chill::soapRouteName(route)) {
      return route;
    }
  }
  throw std::invalid_argument("bad --soap-route '" + name + "' (want component|angle)");
}

//! Prints the spectrum of the frame, the mean of the spectra of its atoms.
int cmdSoap(std::ostream &os, const Cloud &cloud, double cutoff, const SoapFlags &flags) {
  const auto route = soapRouteOf(flags.route);
  const bool finite = std::isfinite(flags.sigma) && std::isfinite(cutoff);
  if (flags.radial < 1 || flags.degree < 0 || !(flags.sigma > 0.0) || !(cutoff > 0.0) || !finite) {
    throw std::invalid_argument(
        "soap needs --soap-n >= 1, --soap-l >= 0, --soap-sigma > 0 and --cutoff > 0");
  }
  const std::size_t width = chill::packedSoapWidth(flags.radial, flags.degree);
  const auto atoms = static_cast<std::size_t>(cloud.nop);
  std::vector<double> spectra(atoms * width);
  if (atoms > 0) {
    chill::writePackedSoap(cloud, flags.radial, flags.degree, cutoff, flags.sigma, spectra.data(),
                           route);
  }
  os << colorizer.heading("nop") << " " << cloud.nop << " " << colorizer.longOption("width") << " "
     << width << "\n";
  if (atoms == 0) {
    return 0;
  }
  std::vector<double> entry(atoms);
  std::size_t slot = 0;
  for (int n = 0; n < flags.radial; ++n) {
    for (int other = n; other < flags.radial; ++other) {
      os << n << " " << other;
      for (int l = 0; l <= flags.degree; ++l, ++slot) {
        for (std::size_t i = 0; i < atoms; ++i) {
          entry[i] = spectra[i * width + slot];
        }
        os << " " << rgsafemath::sum2(entry.data(), entry.size()) / cloud.nop;
      }
      os << "\n";
    }
  }
  return 0;
}

// Several signatures joined with '+' share one ring network and one search.
std::vector<cage::Signature> parseSignatures(const std::string &spec) {
  std::vector<cage::Signature> sigs;
  std::string part;
  std::istringstream in(spec);
  while (std::getline(in, part, '+')) {
    sigs.push_back(cage::Signature::parse(part));
  }
  return sigs;
}

int cmdCages(std::ostream &os, FrameCarry &carry, Cloud &cloud, double cutoff,
             int typeI, int k,
             const std::string &graphName, bool complete = false,
             const std::string &signatureSpec = {},
             const std::vector<int> &guestTypes = {}, double guestRadius = 4.0,
             const std::string &perAtomPath = {}, bool inside = false,
             bool incomplete = false, const std::vector<int> &waterTypes = {},
             bool shape = false, const std::string &cageEdge = "2.65,3.15") {
  if (cloud.nop == 0) {
    if (!signatureSpec.empty()) {
      for (const auto &sig : parseSignatures(signatureSpec)) {
        os << colorizer.heading("nop") << " 0 "
           << colorizer.longOption("graph") << " " << graphName << " "
           << colorizer.longOption("signature") << " " << sig.str()
           << " cages 0 atoms 0\n";
      }
      return 0;
    }
    os << colorizer.heading("nop") << " 0 "
       << colorizer.longOption("graph") << " " << graphName << " "
       << iceColor("hexagonal") << " 0 " << iceColor("cubic") << " 0 "
       << iceColor("both") << " 0 " << iceColor("water") << " 0\n";
    return 0;
  }
  const int typ = typeOf(cloud, typeI);

  if (!signatureSpec.empty()) {
    const auto sigs = parseSignatures(signatureSpec);
    const auto emit = [&](const std::vector<std::vector<int>> &idx) {
      int depth = 3;
      for (const auto &sig : sigs) {
        depth = std::max(depth, sig.maxRingSize());
      }
      const auto rings = ring::cageRings(
          carry.rings(GraphSlot::single, idx, depth), cloud, cutoff);
      const auto rank = ring::positionRank(cloud);
      const auto window = cage::parseEdgeWindow(cageEdge);
      std::vector<std::array<double, 3>> xyz;
      const std::vector<std::array<double, 3>> *xyzPtr = nullptr;
      const std::vector<double> *boxPtr = nullptr;
      if (window.enabled) {
        xyz.resize(static_cast<std::size_t>(cloud.nop));
        for (int i = 0; i < cloud.nop; ++i) {
          const auto &p = cloud.pts[static_cast<std::size_t>(i)];
          xyz[static_cast<std::size_t>(i)] = {p.x, p.y, p.z};
        }
        xyzPtr = &xyz;
        boxPtr = &cloud.box;
      }
      const auto foundOf = cage::findBySignatures(
          rings, idx, sigs, rank, xyzPtr, boxPtr, window, &cloud.boxLow, &cloud.boxEdges);
      for (size_t si = 0; si < sigs.size(); ++si) {
        const auto &sig = sigs[si];
        const auto &found = foundOf[si];
        std::vector<cage::FoundCage> cups;
        if (incomplete) {
          cups = cage::findIncompleteBySignature(rings, sig, 0);
        }
        std::set<int> atoms;
        for (const auto &c : found) {
          atoms.insert(c.vertices.begin(), c.vertices.end());
        }
        os << colorizer.heading("nop") << " " << cloud.nop << " "
           << colorizer.longOption("graph") << " " << graphName << " "
           << colorizer.longOption("signature") << " " << sig.str() << " cages "
           << found.size() << " atoms " << atoms.size();
        if (incomplete) {
          os << " " << colorizer.longOption("incomplete") << " " << cups.size();
        }
        if (!guestTypes.empty()) {
          // guests (methane, THF, ions) placed in the found cages by the
          // periodic centroid of each cage's vertices
          std::vector<int> guests;
          for (int i = 0; i < cloud.nop; ++i) {
            const int t = cloud.pts[static_cast<std::size_t>(i)].type;
            if (std::find(guestTypes.begin(), guestTypes.end(), t) != guestTypes.end()) {
              guests.push_back(i);
            }
          }
          std::vector<std::vector<int>> cages;
          cages.reserve(found.size());
          for (const auto &c : found) {
            cages.push_back(c.vertices);
          }
          site::GuestOccupancy occ;
          if (inside) {
            std::vector<std::vector<int>> faces;
            faces.reserve(found.size());
            for (const auto &c : found) {
              faces.push_back(c.faces);
            }
            occ = site::guestOccupancyInside(cloud, rings, faces, guests);
          } else {
            occ = site::guestOccupancy(cloud, cages, guests, guestRadius);
          }
          os << " " << colorizer.longOption("guests") << " " << guests.size() << " occupied "
             << occ.occupied << " multiple " << occ.multiply << " free " << occ.free
             << (inside ? " inside 1" : "");
          if (!occ.occupancyHistogram.empty()) {
            os << " " << colorizer.longOption("occ");
            for (std::size_t k = 0; k < occ.occupancyHistogram.size(); ++k) {
              os << " " << k << ":" << occ.occupancyHistogram[k];
            }
          }
        }
        if (shape) {
          std::vector<std::array<double, 3>> all(static_cast<std::size_t>(cloud.nop));
          for (int i = 0; i < cloud.nop; ++i) {
            const auto &p = cloud.pts[static_cast<std::size_t>(i)];
            all[static_cast<std::size_t>(i)] = {p.x, p.y, p.z};
          }
          os << " " << colorizer.longOption("shape");
          for (const auto &c : found) {
            const auto cageXyz = cage::coordsOfVertices(all, c.vertices);
            const auto sh = cage::shapeOfVertices(cageXyz);
            os << " " << sh.nVertices << ":"
               << (sh.status == 0 ? sh.pointGroup : "off");
          }
        }
        os << "\n";
      }
      return 0;
    };
    if (graphName == "seeded") {
      auto graphs = waterGraphPair(cloud, cutoff, typ, waterTypes, k);
      auto idxU = nneigh::neighbourListByIndex(cloud, graphs.second);
      return emit(idxU);
    }
    const auto graph = nneigh::bondGraphFromName(graphName);
    std::vector<std::vector<int>> nList;
    if (graph == nneigh::BondGraph::Cutoff) {
      nList = cutoffWater(cloud, cutoff, typ, waterTypes);
    } else {
      const bool mutual = graph == nneigh::BondGraph::KnnMutual;
      nList = waterGraph(cloud, cutoff, typ, waterTypes, k, mutual);
    }
    auto idx = nneigh::neighbourListByIndex(cloud, nList);
    return emit(idx);
  }

  int ih = 0;
  int ic = 0;
  int both = 0;
  int water = 0;
  const auto tallyAtoms = [&](const std::vector<bool> &hc,
                              const std::vector<bool> &ddc) {
    // Disjoint: hexagonal only, cubic only, both, water. A molecule on
    // both cage types is `both`, not hexagonal. Per-atom codes are
    // 0 water, 1 hexagonal, 2 cubic, 3 both. The four counters sum to
    // the number of water molecules.
    ih = ic = both = water = 0;
    const int n = static_cast<int>(hc.size());
    for (int i = 0; i < n; ++i) {
      if (i < cloud.nop && !isWaterType(cloud.pts[static_cast<std::size_t>(i)].type,
                                        waterTypes)) {
        continue;
      }
      const bool h = hc[static_cast<std::size_t>(i)];
      const bool d = ddc[static_cast<std::size_t>(i)];
      if (h && d) {
        ++both;
      } else if (h) {
        ++ih;
      } else if (d) {
        ++ic;
      } else {
        ++water;
      }
    }
    if (!perAtomPath.empty()) {
      // 0 water, 1 hexagonal cage, 2 double-diamond cage, 3 both
      std::vector<int> values(static_cast<std::size_t>(cloud.nop), 0);
      for (int i = 0; i < n && i < cloud.nop; ++i) {
        const bool h = hc[static_cast<std::size_t>(i)];
        const bool d = ddc[static_cast<std::size_t>(i)];
        values[static_cast<std::size_t>(i)] = h && d ? 3 : h ? 1 : d ? 2 : 0;
      }
      writePerAtomDump(perAtomPath, cloud, "cage", values);
    }
  };

  if (graphName == "seeded") {
    const bool cageTime = std::getenv("SEAMS_CAGE_TIME") != nullptr;
    const auto cageT0 = std::chrono::steady_clock::now();
    auto graphs = waterGraphPair(cloud, cutoff, typ, waterTypes, k);
    const auto tKnn = std::chrono::steady_clock::now();
    const auto &mutual = graphs.first;
    const auto &uni = graphs.second;
    // Identical rows are one graph. The edge-set sort is only the proof
    // for two row orders of the same undirected edges.
    const bool rowsEqual = mutual == uni;
    auto idxS = nneigh::neighbourListByIndex(cloud, mutual);
    std::vector<std::vector<int>> idxU;
    if (!rowsEqual) {
      idxU = nneigh::neighbourListByIndex(cloud, uni);
    }
    const auto tIdx = std::chrono::steady_clock::now();
    // tum::cageCounts reads one graph and has no ring completion, so the
    // seeded assignment stays on the host whatever SEAMS_OFFLOAD says.
    // Hash first. A match is checked again by comparing every edge.
    const auto tEq0 = std::chrono::steady_clock::now();
    const bool sameGraph =
        rowsEqual ||
        seams::provenEqual(seams::edgeSetOf(idxS), seams::edgeSetOf(idxU));
    const auto tEq1 = std::chrono::steady_clock::now();
    if (sameGraph) {
      const auto &rings = carry.hexRings(GraphSlot::strict, idxS);
      const auto tRing = std::chrono::steady_clock::now();
      const auto six = ring::contractibleRings(rings, cloud);
      const auto tCon = std::chrono::steady_clock::now();
      const auto &once = carry.affiliation(GraphSlot::strict, six, idxS);
      const auto tAff = std::chrono::steady_clock::now();
      const auto aff =
          ring::seededCageAffiliation(six, once, six, once, idxS, complete);
      tallyAtoms(aff.hc, aff.ddc);
      if (cageTime) {
        const auto ms = [](auto a, auto b) {
          return std::chrono::duration<double, std::milli>(b - a).count();
        };
        std::cerr << "cage-detail eq_ms=" << ms(tEq0, tEq1)
                  << " ring_ms=" << ms(tEq1, tRing)
                  << " contract_ms=" << ms(tRing, tCon)
                  << " aff_ms=" << ms(tCon, tAff) << "\n";
      }
    } else {
      const auto sixS = ring::contractibleRings(
          carry.hexRings(GraphSlot::strict, idxS), cloud);
      const auto sixU = ring::contractibleRings(
          carry.hexRings(GraphSlot::permissive, idxU), cloud);
      const auto aff = ring::seededCageAffiliation(
          sixS, carry.affiliation(GraphSlot::strict, sixS, idxS), sixU,
          carry.affiliation(GraphSlot::permissive, sixU, idxU), idxU,
          complete);
      tallyAtoms(aff.hc, aff.ddc);
    }
    if (cageTime) {
      const auto tEnd = std::chrono::steady_clock::now();
      const auto ms = [](auto a, auto b) {
        return std::chrono::duration<double, std::milli>(b - a).count();
      };
      std::cerr << "cage-stages knn_ms=" << ms(cageT0, tKnn)
                << " index_ms=" << ms(tKnn, tIdx)
                << " rest_ms=" << ms(tIdx, tEnd) << "\n";
    }
  } else {
    const auto graph = nneigh::bondGraphFromName(graphName);
    std::vector<std::vector<int>> nList;
    if (graph == nneigh::BondGraph::Cutoff) {
      nList = cutoffWater(cloud, cutoff, typ, waterTypes);
    } else {
      const bool mutual = graph == nneigh::BondGraph::KnnMutual;
      nList = waterGraph(cloud, cutoff, typ, waterTypes, k, mutual);
    }
    auto idx = nneigh::neighbourListByIndex(cloud, nList);
    if (tum::preferOffload()) {
      const auto counts = tum::cageCounts(idx);
      std::vector<bool> hc(static_cast<std::size_t>(cloud.nop), false);
      std::vector<bool> ddc(static_cast<std::size_t>(cloud.nop), false);
      const int n = std::min(cloud.nop, static_cast<int>(counts.atomHc.size()));
      for (int i = 0; i < n; ++i) {
        hc[static_cast<std::size_t>(i)] = counts.atomHc[static_cast<std::size_t>(i)] != 0;
        ddc[static_cast<std::size_t>(i)] = counts.atomDdc[static_cast<std::size_t>(i)] != 0;
      }
      tallyAtoms(hc, ddc);
    } else {
      const auto six = ring::contractibleRings(
          carry.hexRings(GraphSlot::single, idx), cloud);
      const auto &aff = carry.affiliation(GraphSlot::single, six, idx);
      std::vector<bool> hc(static_cast<std::size_t>(cloud.nop), false);
      std::vector<bool> ddc(static_cast<std::size_t>(cloud.nop), false);
      for (std::size_t r = 0; r < six.size(); ++r) {
        for (const int a : six[r]) {
          hc[static_cast<std::size_t>(a)] = hc[static_cast<std::size_t>(a)] || aff.hc[r];
          ddc[static_cast<std::size_t>(a)] = ddc[static_cast<std::size_t>(a)] || aff.ddc[r];
        }
      }
      tallyAtoms(hc, ddc);
    }
  }
  os << colorizer.heading("nop") << " " << waterNop(cloud, waterTypes) << " "
     << colorizer.longOption("graph") << " " << graphName << " "
     << iceColor("hexagonal") << " " << ih << " " << iceColor("cubic") << " "
     << ic << " " << iceColor("both") << " " << both << " "
     << iceColor("water") << " " << water << "\n";
  return 0;
}

int cmdHbonds(std::ostream &os, Cloud &yCloud, Cloud &hCloud, double cutoff,
              int typeI, double distCutoff, double angleCutoff,
              bool allDonors) {
  if (yCloud.nop == 0) {
    os << colorizer.heading("nop") << " 0 "
       << colorizer.longOption("hbonds") << " 0\n";
    return 0;
  }
  const int typ = typeOf(yCloud, typeI);
  auto nList = nneigh::neighListO(cutoff, yCloud, typ);
  std::vector<std::vector<int>> net;
  if (allDonors) {
    std::vector<int> donorHs;
    donorHs.reserve(static_cast<std::size_t>(hCloud.nop));
    for (int i = 0; i < hCloud.nop; ++i) {
      donorHs.push_back(i);
    }
    net = bond::populateHbondsFromDonors(yCloud, hCloud, nList, donorHs,
                                         distCutoff, angleCutoff);
  } else {
    net = bond::populateHbondsWithInputClouds(yCloud, hCloud, nList, distCutoff,
                                              angleCutoff);
  }
  int edges = 0;
  for (const auto &row : net) {
    if (row.size() > 1) {
      edges += static_cast<int>(row.size()) - 1;
    }
  }
  os << colorizer.heading("nop") << " " << yCloud.nop << " "
     << colorizer.longOption("hbonds") << " " << (edges / 2) << "\n";
  return 0;
}

bool parseMolList(std::string_view value, std::vector<int> &ids) {
  ids.clear();
  if (value.empty()) {
    return false;
  }
  std::size_t start = 0;
  while (start <= value.size()) {
    const std::size_t comma = value.find(',', start);
    const auto token =
        trimView(value.substr(start, comma == std::string_view::npos
                                         ? std::string_view::npos
                                         : comma - start));
    if (token.empty()) {
      return false;
    }
    const auto dash = token.find('-');
    try {
      if (dash == std::string_view::npos) {
        ids.push_back(parseIntegral<int>(token));
      } else {
        const int lo = parseIntegral<int>(token.substr(0, dash));
        const int hi = parseIntegral<int>(token.substr(dash + 1));
        if (hi < lo) {
          return false;
        }
        for (int mol = lo; mol <= hi; ++mol) {
          ids.push_back(mol);
        }
      }
    } catch (const ParsingException &) {
      return false;
    }
    if (comma == std::string_view::npos) {
      break;
    }
    start = comma + 1;
  }
  return !ids.empty();
}

bool scoringCommand(std::string_view cmd) {
  return cmd == "chill" || cmd == "chill-plus" || cmd == "chill_plus" ||
         cmd == "cages" || cmd == "fingerprint" || cmd == "steinhardt" ||
         cmd == "rings";
}

} // namespace

int main(int argc, char *argv[]) {
  colorizer = colorizerForFile(environmentColorStatus(), stdout);

  auto cfg = seams::cfg::load(seams::cfg::pathFromArgv(argc, argv));
  int frame = cfg.frame;
  int last = cfg.last;
  int jobs = cfg.jobs;
  bool carryFrames = cfg.carry;
  int typeI = cfg.type;
  double cutoff = cfg.cutoff;
  std::string cageEdge = cfg.cageEdge;
  int k = cfg.k;
  std::string graph = cfg.graph;
  site::Family family = cfg.family;
  bool familyFlag = false;
  std::string familyNameFlag;
  bool printConfig = false;
  bool strictInput = false;
  int htype = 1;
  int ringMax = 6;
  double hdist = 2.42;
  double hangle = 30.0;
  bool allDonors = false;
  std::string cmd;
  std::string file;
  std::string orderSpec;
  SoapFlags soapFlags;
  std::string typesFlag;
  std::string siteSpec;
  bool ionsFlag = false;
  bool completeFlag = false;
  std::string signatureSpec;
  std::string guestTypesFlag;
  double guestRadius = 4.0;
  std::string perAtomPath;
  bool colorTypes = false;
  std::string libraryPath;
  std::string emitLabel;
  int hops = 2;
  std::string ionTypesFlag;
  double ionCutoff = 0.0;
  bool insideFlag = false;
  bool layersFlag = false;
  bool tumLayersFlag = false;
  bool incompleteFlag = false;
  bool shapeFlag = false;
  bool byAtomFlag = false;
  std::string waterTypesFlag;
  std::string molFlag;
  bool molWater = false;
  bool molSet = false;
  std::vector<int> molIds;
  std::string subsetFlag;
  int rdfTypeI = 0;
  int rdfTypeJ = 0;
  bool typesSet = false;
  int bins = 0;
  int densAxis = 2;
  std::string axisFlag;
  std::string outputFormat = "text";
  std::string chillRule;
  bool chillRuleSet = false;
  sinp::ChemfilesLoadOptions loadOptions;
  bool noCite = false;

  const char *progname = argv[0];
  Parser parser;

  parser.add(Option("--help", "-h")
                 .help("show this help message and exit")
                 .handler([&]() {
                   std::cout << colorizer.heading("d-SEAMS") << "\n\n";
                   std::cout << parser.formatHelp(progname, colorizer);
                   std::exit(delivered(EXIT_SUCCESS));
                 }));

  parser.add(Option("--version", "-v")
                 .help("Print version information")
                 .handler([&]() {
#ifdef SEAMS_VERSION
                   std::cout << colorizer.progName("seams") << " "
                             << SEAMS_VERSION << "\n";
#else
                   std::cout << colorizer.progName("seams") << "\n";
#endif
                   std::exit(delivered(EXIT_SUCCESS));
                 }));

  parser.add(Option("--features")
                 .help("Print compile-time backends")
                 .handler([&]() {
                   printFeatures(std::cout);
                   std::exit(delivered(EXIT_SUCCESS));
                 }));

  parser.add(Option("--no-cite")
                 .help("Do not print the citation banner "
                       "(or set DSEAMS_NO_CITE=1)")
                 .handler([&]() { noCite = true; }));

  parser.add(Option("--format")
                 .argName("KIND")
                 .help("Output format: text (default) or json")
                 .handler([&](std::string_view value) {
                   outputFormat = std::string(value);
                 }));

  parser.add(Option("--strict-input")
                 .help("Fail when a requested frame produces no atoms")
                 .handler([&]() { strictInput = true; }));

  parser.add(Option("--frame", "-f")
                 .argName("N")
                 .help("First frame (1-based)")
                 .handler([&](std::string_view value) {
                   frame = parseIntegral<int>(value);
                 }));

  parser.add(Option("--last")
                 .argName("N")
                 .help("Last frame (inclusive). Omit for a single --frame"
#ifdef SEAMS_HAS_MPI
                       ". Under mpiexec the ranks share a dump's frames, "
                       "each with --jobs workers; SEAMS_MPI=0 keeps MPI off"
#endif
                       )
                 .handler([&](std::string_view value) {
                   last = parseIntegral<int>(value);
                 }));

  parser.add(Option("--jobs", "-j")
                 .argName("N")
                 .help("Parallel frame workers (OpenMP). 1 is serial")
                 .handler([&](std::string_view value) {
                   jobs = parseIntegral<int>(value);
                 }));

  parser.add(Option("--rebuild")
                 .help("Recompute rings and cages on every frame. A one-worker "
                       "frame range otherwise updates them from the previous "
                       "frame; the output is the same")
                 .handler([&]() { carryFrames = false; }));

  parser.add(Option("--type", "-t")
                 .argName("I")
                 .help("Atom type (0 guesses the oxygens; "
                       "density-z: 0 is every atom)")
                 .handler([&](std::string_view value) {
                   typeI = parseIntegral<int>(value);
                 }));

  parser.add(Option("--resname")
                 .argName("NAME[,NAME...]")
                 .help("Keep chemfiles residues with these names")
                 .handler([&](std::string_view value) {
                   appendNameList(value, loadOptions.residueNames);
                 }));

  parser.add(Option("--exclude-resname")
                 .argName("NAME[,NAME...]")
                 .help("Exclude chemfiles residues with these names")
                 .handler([&](std::string_view value) {
                   appendNameList(value, loadOptions.excludedResidueNames);
                 }));

  parser.add(Option("--atomname")
                 .argName("NAME[,NAME...]")
                 .help("Keep chemfiles atoms with these names")
                 .handler([&](std::string_view value) {
                   appendNameList(value, loadOptions.atomNames);
                 }));

  parser.add(Option("--exclude-atomname")
                 .argName("NAME[,NAME...]")
                 .help("Exclude chemfiles atoms with these names")
                 .handler([&](std::string_view value) {
                   appendNameList(value, loadOptions.excludedAtomNames);
                 }));

  parser.add(Option("--type-map")
                 .argName("NAME=ID[,NAME=ID...]")
                 .help("Override chemfiles atom names with positive type IDs")
                 .handler([&](std::string_view value) {
                   appendTypeMap(value, loadOptions.typeMap);
                 }));

  parser.add(Option("--l")
                 .argName("LIST")
                 .help("Steinhardt degrees, comma-separated. Default 4,6, "
                       "the solid-harmonic pair. 3, 8 and 12 are computed "
                       "only when named")
                 .handler([&](std::string_view value) {
                   orderSpec = std::string(value);
                 }));

  parser.add(
      Option("--soap-n")
          .argName("N")
          .help("soap: radial functions (default 4)")
          .handler([&](std::string_view value) { soapFlags.radial = parseIntegral<int>(value); }));

  parser.add(
      Option("--soap-l")
          .argName("N")
          .help("soap: largest degree of the harmonics (default 4)")
          .handler([&](std::string_view value) { soapFlags.degree = parseIntegral<int>(value); }));

  parser.add(Option("--soap-sigma")
                 .argName("ANGSTROM")
                 .help("soap: width of the radial functions (default 0.5)")
                 .handler([&](std::string_view value) {
                   soapFlags.sigma = parseFloatingPoint<double>(value);
                 }));

  parser.add(Option("--soap-route")
                 .argName("NAME")
                 .help("soap: component (default, faster) or angle, "
                       "the route of earlier releases (SEAMS_SOAP)")
                 .handler([&](std::string_view value) { soapFlags.route = std::string(value); }));

  parser.add(Option("--cutoff", "-c")
                 .argName("ANGSTROM")
                 .help("Neighbour cutoff (rdf/cn rmax; hbonds heavy-atom nList)")
                 .handler([&](std::string_view value) {
                   cutoff = parseFloatingPoint<double>(value);
                 }));

  parser.add(Option("--cage-edge")
                 .argName("SPEC")
                 .help("cages --signature: keep a face only when every edge "
                       "lies in LO,HI (coordinate units of the file; default "
                       "2.65,3.15). none uses the face census alone "
                       "(SEAMS_CAGE_EDGE)")
                 .handler([&](std::string_view value) {
                   cageEdge = std::string(value);
                 }));

  parser.add(Option("--pair-types")
                 .argName("I,J")
                 .help("Pair types for site-site rdf/cn (default I=J=--type)")
                 .handler([&](std::string_view value) {
                   typesFlag = std::string(value);
                 }));

  // Exact alias. Argum returns an exact key before any longer name
  // that starts with the same characters, so --type and --types both
  // bind. A shorter token such as --ty matches both and is ambiguous.
  parser.add(Option("--types")
                 .argName("I,J")
                 .help("Deprecated exact alias of --pair-types")
                 .handler([&](std::string_view value) {
                   std::cerr << colorizer.warning(
                                    "--types is deprecated; use --pair-types")
                             << "\n";
                   typesFlag = std::string(value);
                 }));

  parser.add(Option("--family")
                 .argName("NAME")
                 .help("Material family (default waterIce): waterIce, "
                       "ionicLiquid, moltenSalt, des, electrolyte, "
                       "confinedIL, confinedWater, networkFormer")
                 .handler([&](std::string_view value) {
                   familyNameFlag = std::string(value);
                   familyFlag = true;
                 }));

  parser.add(Option("--site")
                 .argName("SPEC")
                 .help("Type-to-kind map for ionCloud (1=cationHead,2=anion)")
                 .handler([&](std::string_view value) {
                   siteSpec = std::string(value);
                 }));

  parser.add(Option("--ions")
                 .help("cn on ionCloud cage degree (needs --site)")
                 .handler([&]() { ionsFlag = true; }));

  parser.add(Option("--subset")
                 .argName("KIND")
                 .help("domains subset: polar | apolar")
                 .handler([&](std::string_view value) {
                   subsetFlag = std::string(value);
                 }));

  parser.add(Option("--bins")
                 .argName("N")
                 .help("Histogram bins (rdf: rmax/0.1; density-z: L/0.1)")
                 .handler([&](std::string_view value) {
                   bins = parseIntegral<int>(value);
                 }));

  parser.add(Option("--axis")
                 .argName("XYZ")
                 .help("Axis of density-z, --layers and --tum-layers (x|y|z, default z)")
                 .handler([&](std::string_view value) {
                   axisFlag = std::string(value);
                 }));

  parser.add(Option("-k")
                 .argName("N")
                 .help("k for knn / seeded cages")
                 .handler([&](std::string_view value) {
                   k = parseIntegral<int>(value);
                 }));

  parser.add(Option("--rule")
                 .argName("NAME")
                 .help("chill-plus rule: chill+ (published default) or "
                       "ovito-chill+. A path to a readable file is scanned "
                       "for a rule or chill-plus key. Comments are skipped. "
                       "The file is not executed as Lua or YAML")
                 .handler([&](std::string_view value) {
                   chillRule = std::string(value);
                   chillRuleSet = true;
                 }));

  parser.add(Option("--graph")
                 .argName("KIND")
                 .help(std::string("Bond graph. cages: cutoff | knn | knn-union | seeded. "
                                 "chill and chill-plus: cutoff | mutual. The stored name is ") +
                       graph)
                 .handler([&](std::string_view value) { graph = value; }));

  parser.add(Option("--complete")
                 .help("Seeded cages: fill the last vertex of six-rings whose "
                       "other vertices carry a label (ring completion)")
                 .handler([&]() { completeFlag = true; }));

  parser.add(Option("--shape")
                 .help("cages --signature: point group of each found cage, "
                       "from those vertices only")
                 .handler([&]() { shapeFlag = true; }));

  parser.add(Option("--signature")
                 .argName("SPEC")
                 .help("cages: ring-size census (4:6,6:8) or a named table "
                       "entry (sodalite|alpha|512|51262|51264|51268|sh|hc|ddc); "
                       "join several with + for one line each")
                 .handler([&](std::string_view value) {
                   signatureSpec = std::string(value);
                 }));

  parser.add(Option("--guest-types")
                 .argName("T,U")
                 .help("cages --signature: LAMMPS types of guests (methane, THF, ions) "
                       "placed in the found cages by their periodic centroids")
                 .handler([&](std::string_view value) {
                   guestTypesFlag = std::string(value);
                 }));

  parser.add(Option("--per-atom")
                 .argName("FILE")
                 .help("chill|chill-plus|cages|fingerprint|ions: append a LAMMPS dump frame "
                       "with one extra per-atom column (label, cage, class or state) "
                       "for OVITO or VMD")
                 .handler([&](std::string_view value) {
                   perAtomPath = std::string(value);
                 }));

  parser.add(Option("--guest-radius")
                 .argName("R")
                 .help("cages --signature: a guest belongs to the nearest cage center "
                       "within R (default 4.0)")
                 .handler([&](std::string_view value) {
                   guestRadius = parseFloatingPoint<double>(value);
                 }));

  parser.add(Option("--inside")
                 .help("cages --guest-types: assign by ray-parity inside the "
                       "fan-triangulated faces, not nearest centroid")
                 .handler([&]() { insideFlag = true; }));

  parser.add(Option("--layers")
                 .help("chill-plus: literature I_sd reference from CHILL+ "
                       "molecule bins (Phi_c and H/C string)")
                 .handler([&]() { layersFlag = true; }));

  parser.add(Option("--tum-layers")
                 .help("chill-plus: TUM stacking from HC-basal and "
                       "DDC-equatorial rings, not CHILL+ molecules")
                 .handler([&]() { tumLayersFlag = true; }));

  parser.add(Option("--water-types")
                 .argName("T,U")
                 .help("Neighbour graph on these LAMMPS types only (OW). "
                       "Substrate and ions never enter the 4-NN list. "
                       "A type that is not in the frame is an error")
                 .handler([&](std::string_view value) {
                   waterTypesFlag = std::string(value);
                 }));

  parser.add(Option("--mol")
                 .argName("SPEC")
                 .help("Water oxygens by molecule: water, or ids such as "
                       "1,5-12. Neighbours, CHILL, CHILL+, rings and cages "
                       "then ignore ions. A missing id is an error")
                 .handler([&](std::string_view value) {
                   molFlag = std::string(value);
                 }));

  parser.add(Option("--incomplete")
                 .help("cages --signature: also report cups and incomplete "
                       "cages on the ring graph")
                 .handler([&]() { incompleteFlag = true; }));

  // --colour-types is the 2.13 name of this option. alias() keeps the
  // handler and leaves the old spelling out of help.
  parser.add(Option("--color-types")
                 .alias("--colour-types")
                 .help("fingerprint: color vertices by LAMMPS type, so species "
                       "never match across types")
                 .handler([&]() { colorTypes = true; }));

  parser.add(Option("--library")
                 .argName("FILE")
                 .help("fingerprint: key library (from --emit-library) to name atoms "
                       "by; several, comma separated, at different hop counts name "
                       "each atom by the deepest that knows it")
                 .handler([&](std::string_view value) {
                   libraryPath = std::string(value);
                 }));

  parser.add(Option("--emit-library")
                 .argName("LABEL")
                 .help("fingerprint: print the frame's distinct keys as library lines "
                       "under LABEL instead of the summary")
                 .handler([&](std::string_view value) {
                   emitLabel = std::string(value);
                 }));

  parser.add(Option("--hops")
                 .argName("N")
                 .help("fingerprint: bonds from the center in each local key (default 2)")
                 .handler([&](std::string_view value) {
                   hops = parseIntegral<int>(value);
                 }));

  parser.add(Option("--by-atom")
                 .help("fingerprint: one row per atom with coordination, "
                       "same-species bonds, and primitive rings through that atom")
                 .handler([&]() { byAtomFlag = true; }));

  parser.add(Option("--ion-types")
                 .argName("I,J")
                 .help("ions: LAMMPS types read against the cage assignment")
                 .handler([&](std::string_view value) {
                   ionTypesFlag = std::string(value);
                 }));

  parser.add(Option("--ion-cutoff")
                 .argName("ANGSTROM")
                 .help("ions: first water shell radius (default --cutoff)")
                 .handler([&](std::string_view value) {
                   ionCutoff = parseFloatingPoint<double>(value);
                 }));

  parser.add(Option("--htype")
                 .argName("I")
                 .help("Hydrogen atom type for hbonds and f4")
                 .handler([&](std::string_view value) {
                   htype = parseIntegral<int>(value);
                 }));

  parser.add(Option("--hdist")
                 .argName("ANGSTROM")
                 .help("Acceptor-H distance cutoff for hbonds")
                 .handler([&](std::string_view value) {
                   hdist = parseFloatingPoint<double>(value);
                 }));

  parser.add(Option("--hangle")
                 .argName("DEG")
                 .help("O-O-H angle cutoff for hbonds (acceptor-centered)")
                 .handler([&](std::string_view value) {
                   hangle = parseFloatingPoint<double>(value);
                 }));

  parser.add(Option("--donors")
                 .help("Use every hydrogen as a donor candidate")
                 .handler([&]() { allDonors = true; }));

  parser.add(Option("--config")
                 .argName("FILE")
                 .help("Dotenv file of SEAMS_* / LINKCELL_* knobs "
                       "(or set SEAMS_CONFIG). Env wins over the file")
                 .handler([&](std::string_view) {}));

  parser.add(Option("--print-config")
                 .help("Print the resolved runtime knobs and exit")
                 .handler([&]() { printConfig = true; }));

  parser.add(Option("--tpp")
                 .argName("N")
                 .help("Threads per particle for the device k-NN "
                       "(LINKCELL_TPP). 0 is the occupancy picker")
                 .handler([&](std::string_view value) {
                   cfg.tpp = parseIntegral<int>(value);
                 }));

  parser.add(Option("--block")
                 .argName("N")
                 .help("CUDA block size (LINKCELL_BLOCK / SEAMS_BLOCK)")
                 .handler([&](std::string_view value) {
                   cfg.block = parseIntegral<int>(value);
                 }));

  parser.add(Option("--resident")
                 .argName("FRAC")
                 .help("Fraction of free device memory for a resident batch "
                       "(SEAMS_RESIDENT, default 0.80)")
                 .handler([&](std::string_view value) {
                   cfg.resident = parseFloatingPoint<double>(value);
                 }));

  parser.add(Option("--cell")
                 .argName("ANGSTROM")
                 .help("Link-cell hint so NPT frames share a grid "
                       "(SEAMS_CELL, default 3)")
                 .handler([&](std::string_view value) {
                   cfg.cell = parseFloatingPoint<double>(value);
                 }));

  parser.add(Option("--max-ring")
                 .argName("N")
                 .help("Largest primitive ring kept by rings (default 6)")
                 .handler([&](std::string_view value) {
                   ringMax = parseIntegral<int>(value);
                 }));

  parser.add(Positional("command")
                 .help("read | chill | chill-plus | ovito-chill+ | cages | symmetry | "
                       "rings | prisms | cluster | fingerprint | ions | "
                       "f4 | steinhardt | soap | rdf | cn | hbonds | pairs | "
                       "density-z | "
                       "domains")
                 .occurs(zeroOrOneTime)
                 .handler([&](std::string_view value) { cmd = value; }));

  parser.add(Positional("file")
                 .help("Trajectory file")
                 .occurs(zeroOrOneTime)
                 .handler([&](std::string_view value) { file = value; }));

  try {
    parser.parse(argc, argv);
  } catch (...) {
    std::cerr << colorizer.error(exceptionText()) << "\n";
    std::cerr << colorizer.warning(parser.formatUsage(progname, colorizer))
              << "\n";
    return 2;
  }
  // One rank of a launch prints the results
  bool prints = true;
#ifdef SEAMS_HAS_MPI
  // After parsing: --help, --version and --features leave through std::exit
  const FrameRanks ranks(&argc, &argv);
  prints = ranks.rank == 0;
  if (ranks.active && environmentColorStatus() != ColorStatus::required) {
    // Open MPI gives ranks a terminal even when mpiexec's output is a file
    colorizer = {};
  }
  if (!ranks.sameCommand || (ranks.size > 1 && !perAtomPath.empty())) {
    if (ranks.rank == 0) {
      std::cerr << colorizer.error(
                       ranks.sameCommand
                           ? "--per-atom writes one file; run it on one rank"
                           : "every rank of a launch must run the same command "
                             "in the same place; SEAMS_MPI=0 runs each alone")
                << "\n";
    }
    return 2;
  }
#endif

  if (outputFormat != "text" && outputFormat != "json") {
    std::cerr << colorizer.error("bad --format (want text|json)") << "\n";
    return 2;
  }

  cfg.frame = frame;
  cfg.last = last;
  cfg.jobs = jobs;
  cfg.carry = carryFrames;
  cfg.type = typeI;
  cfg.cutoff = cutoff;
  try {
    cfg.cageEdge = cage::edgeWindowSpec(cage::parseEdgeWindow(cageEdge));
  } catch (...) {
    std::cerr << colorizer.error(exceptionText()) << "\n";
    std::cerr << colorizer.warning(parser.formatUsage(progname, colorizer))
              << "\n";
    return 2;
  }
  cfg.k = k;
  cfg.graph = graph;
  if (familyFlag) {
    try {
      family = site::parseFamily(familyNameFlag);
    } catch (...) {
      std::cerr << colorizer.error(exceptionText()) << "\n";
      std::cerr << colorizer.warning(parser.formatUsage(progname, colorizer))
                << "\n";
      return 2;
    }
  }
  cfg.family = family;
  seams::cfg::exportEnviron(cfg);

  if (printConfig) {
    seams::cfg::dump(cfg, std::cout);
    return prints ? delivered(0) : 0;
  }

  if (!typesFlag.empty()) {
    try {
      if (!parseTypePair(typesFlag, rdfTypeI, rdfTypeJ)) {
        std::cerr << colorizer.error("bad --pair-types (want I,J)") << "\n";
        std::cerr << colorizer.warning(parser.formatUsage(progname, colorizer))
                  << "\n";
        return 2;
      }
    } catch (...) {
      std::cerr << colorizer.error(exceptionText()) << "\n";
      return 2;
    }
    typesSet = true;
  } else {
    rdfTypeI = typeI;
    rdfTypeJ = typeI;
  }
  if (bins < 0) {
    std::cerr << colorizer.error("bad --bins (want N > 0)") << "\n";
    return 2;
  }
  if (!axisFlag.empty()) {
    const auto axisView = trimView(axisFlag);
    if (axisView == "x" || axisView == "X" || axisView == "0") {
      densAxis = 0;
    } else if (axisView == "y" || axisView == "Y" || axisView == "1") {
      densAxis = 1;
    } else if (axisView == "z" || axisView == "Z" || axisView == "2") {
      densAxis = 2;
    } else {
      std::cerr << colorizer.error("bad --axis (want x|y|z)") << "\n";
      std::cerr << colorizer.warning(parser.formatUsage(progname, colorizer))
                << "\n";
      return 2;
    }
  }

  if (cmd.empty() || file.empty()) {
    std::cerr << colorizer.error(
                     "A command and a trajectory file are required")
              << "\n";
    std::cerr << colorizer.warning(parser.formatUsage(progname, colorizer))
              << "\n";
    return 2;
  }

  if (cmd == "ovito-chill+" || cmd == "ovito_chill_plus") {
    if (!chillRuleSet) {
      chillRule = "ovito-chill+";
    }
    cmd = "chill-plus";
  }
  if (!chillRuleSet && chillRule.empty()) {
    if (const char *fromEnv = std::getenv("CHILL_PLUS_RULE")) {
      chillRule = fromEnv;
    }
  }
  const bool iceCmd = cmd == "chill" || cmd == "chill-plus" ||
                      cmd == "chill_plus" || cmd == "cages" || cmd == "ions";
  if (iceCmd && !site::iceScoreAllowed(family)) {
    std::cerr << colorizer.error(site::refuseIceScore(family)) << "\n";
    return 2;
  }

  site::Table siteTable;
  siteTable.family = family;
  if (!siteSpec.empty()) {
    try {
      siteTable = parseSiteSpec(siteSpec, family);
    } catch (...) {
      std::cerr << colorizer.error(exceptionText()) << "\n";
      return 2;
    }
  }
  if (cmd == "ions" && ionTypesFlag.empty()) {
    std::cerr << colorizer.error("ions needs --ion-types") << "\n";
    return 2;
  }
  if (cmd == "pairs" && siteSpec.empty()) {
    std::cerr << colorizer.error("pairs needs --site") << "\n";
    return 2;
  }
  if (cmd == "cn" && ionsFlag && siteSpec.empty()) {
    std::cerr << colorizer.error("cn --ions needs --site") << "\n";
    return 2;
  }
  if (cmd == "domains" && siteSpec.empty()) {
    std::cerr << colorizer.error("domains needs --site") << "\n";
    return 2;
  }
  std::vector<int> askedTypes;
  std::vector<int> ionTypes;
  std::vector<int> guestTypes;
  try {
    askedTypes = typeList(waterTypesFlag, "--water-types");
    ionTypes = typeList(ionTypesFlag, "--ion-types");
    guestTypes = typeList(guestTypesFlag, "--guest-types");
  } catch (...) {
    std::cerr << colorizer.error(exceptionText()) << "\n";
    return 2;
  }
  if (!molFlag.empty()) {
    const auto spec = trimView(molFlag);
    if (spec == "water") {
      molWater = true;
      molSet = true;
    } else if (!parseMolList(spec, molIds)) {
      std::cerr << colorizer.error(
                       "bad --mol (want water or ids such as 1,5-12)")
                << "\n";
      return 2;
    } else {
      molSet = true;
    }
  }
  site::Kind domainKind = site::Kind::polar;
  if (cmd == "domains") {
    if (subsetFlag == "apolar" || subsetFlag == "tail") {
      domainKind = site::Kind::apolar;
    } else if (subsetFlag.empty() || subsetFlag == "polar") {
      domainKind = site::Kind::polar;
    } else {
      std::cerr << colorizer.error("bad --subset (want polar|apolar)") << "\n";
      return 2;
    }
  }
  if (frameSource(file) == FrameSource::dump && isCompressed(file)) {
    if (prints) {
      std::cerr << colorizer.error(sinp::unreadFrame(
                       frame, file, "the file is compressed; decompress it"))
                << "\n";
    }
    return 2;
  }

  auto runOne = [&](std::ostream &os, FrameCarry &carry, Cloud &cloud) {
    if (strictInput && cloud.nop == 0) {
      os << noAtoms(cloud.currentFrame);
      return 2;
    }
    if (cmd != "read" && cloud.nop > 0) {
      const std::string remark = cellRemark(file, cloud);
      if (!remark.empty()) {
        // One write, as a range runs frames in several threads.
        std::cerr << colorizer.warning(remark) + "\n";
      }
    }
    const bool scoring = scoringCommand(cmd);
    // The types that bond in this frame. A selection of molecules replaces
    // them, and a range calls this function from several threads.
    std::vector<int> waterTypes = askedTypes;
    std::vector<water::IonSite> brineIons;
    if (scoring && cloud.nop > 0 &&
        (molSet || !waterTypes.empty() ||
         (typeI <= 0 && frameSource(file) == FrameSource::dump))) {
      try {
        const bool guests = cmd == "cages" && !guestTypesFlag.empty();
        if (!waterTypes.empty() && !molSet) {
          water::Request request;
          request.types = waterTypes;
          request.ion_types = ionTypes;
          // Validates the types. The existing graph path still decides
          // which of those types bond. A missing type is the error.
          (void)water::selectOxygens(cloud, request);
        } else if (molSet ||
                   (typeI <= 0 && water::hasMultiAtomMolecule(cloud))) {
          water::Request request;
          request.ion_types = ionTypes;
          if (!waterTypes.empty()) {
            request.types = waterTypes;
          } else if (typeI > 0) {
            request.type = typeI;
          }
          if (molWater || (!molSet && typeI <= 0)) {
            request.mol_mode = water::MolMode::Water;
          } else if (molSet) {
            request.mol_mode = water::MolMode::Ids;
            request.molecules = molIds;
          }
          const auto selection = water::selectOxygens(cloud, request);
          brineIons = water::collectIons(cloud, selection);
          if (guests) {
            if (waterTypes.empty()) {
              waterTypes = selection.oxygen_types;
            }
          } else {
            cloud = water::subsetCloud(cloud, selection);
            waterTypes.clear();
          }
        } else if (typeI <= 0 && frameSource(file) == FrameSource::dump) {
          cloud = guessedOxygens(file, cloud);
        }
      } catch (...) {
        os << colorizer.error(exceptionText()) << "\n";
        return 2;
      }
    }
    // --family sets the flag in the same handler that replaces the
    // default, so an unset flag is waterIce.
    if (!familyFlag && uniqueTypeCount(cloud) > 2) {
      std::cerr << colorizer.warning(
                       "hint: more than two LAMMPS types; set --family "
                       "(default waterIce)")
                << "\n";
    }
    if (cmd == "read") {
      return cmdRead(os, cloud);
    }
    if (cmd == "symmetry") {
      try {
        return cmdSymmetry(os, cloud);
      } catch (const std::exception &e) {
        os << colorizer.error(e.what()) << "\n";
        return 2;
      } catch (...) {
        os << colorizer.error(exceptionText()) << "\n";
        return 2;
      }
    }
    if (cmd == "chill-plus" || cmd == "chill_plus") {
      try {
        const int rc =
            cmdChillPlus(os, carry, cloud, cutoff, typeI, graph, chillRule,
                         layersFlag, tumLayersFlag, densAxis, 3.7, waterTypes,
                         perAtomPath);
        if (rc == 0 && !brineIons.empty()) {
          const auto report = water::ionFront(cloud, brineIons);
          os << "ion-ice " << report.ice << " ion-liquid " << report.liquid
             << " ion-front " << report.front << "\n";
        }
        return rc;
      } catch (...) {
        os << colorizer.error(exceptionText()) << "\n";
        return 2;
      }
    }
    if (cmd == "chill") {
      try {
        const int rc = cmdChill(os, cloud, cutoff, typeI, graph, waterTypes, perAtomPath);
        if (rc == 0 && !brineIons.empty()) {
          const auto report = water::ionFront(cloud, brineIons);
          os << "ion-ice " << report.ice << " ion-liquid " << report.liquid
             << " ion-front " << report.front << "\n";
        }
        return rc;
      } catch (...) {
        os << colorizer.error(exceptionText()) << "\n";
        return 2;
      }
    }
    if (cmd == "cages") {
      try {
        return cmdCages(os, carry, cloud, cutoff, typeI, k, graph, completeFlag,
                        signatureSpec, guestTypes, guestRadius, perAtomPath,
                        insideFlag, incompleteFlag, waterTypes, shapeFlag,
                        cfg.cageEdge);
      } catch (...) {
        os << colorizer.error(exceptionText()) << "\n";
        return 2;
      }
    }
    if (cmd == "fingerprint") {
      try {
        return cmdFingerprint(os, carry, cloud, cutoff, typeI, k, graph, hops,
                              colorTypes,
                              libraryPath, emitLabel, perAtomPath, byAtomFlag);
      } catch (...) {
        os << colorizer.error(exceptionText()) << "\n";
        return 2;
      }
    }
    if (cmd == "ions") {
      return cmdIons(os, carry, cloud, cutoff, typeI, k, completeFlag, ionTypes,
                     ionCutoff > 0.0 ? ionCutoff : cutoff, perAtomPath,
                     waterTypes);
    }
    if (cmd == "f4") {
      return cmdF4(os, cloud, cutoff, typeI, htype);
    }
    if (cmd == "steinhardt") {
      try {
        return cmdSteinhardt(os, cloud, cutoff, typeI, orderSpec);
      } catch (...) {
        os << colorizer.error(exceptionText()) << "\n";
        return 2;
      }
    }
    if (cmd == "soap") {
      try {
        return cmdSoap(os, cloud, cutoff, soapFlags);
      } catch (...) {
        os << colorizer.error(exceptionText()) << "\n";
        return 2;
      }
    }
    if (cmd == "rdf") {
      return cmdRdf(os, cloud, cutoff, bins, rdfTypeI, rdfTypeJ);
    }
    if (cmd == "cn") {
      if (ionsFlag) {
        return cmdCnIons(os, cloud, cutoff, siteTable);
      }
      return cmdCn(os, cloud, cutoff, bins, rdfTypeI, rdfTypeJ);
    }
    if (cmd == "pairs") {
      return cmdPairs(os, cloud, siteTable);
    }
    if (cmd == "density-z") {
      return cmdDensityZ(os, cloud, typeI, bins, densAxis);
    }
    if (cmd == "domains") {
      return cmdDomains(os, cloud, cutoff, siteTable, domainKind);
    }
    if (cmd == "hbonds") {
      Cloud hCloud;
      try {
        // One type is not both the oxygens and the hydrogens. A caller who
        // names both types may name them equal.
        if (typeI <= 0 && cloud.nop > 0 && typeOf(cloud, typeI) == htype) {
          throw std::invalid_argument("oxygens and hydrogens both have type " +
                                      std::to_string(htype) +
                                      "; pass --type and --htype");
        }
        hCloud = hydrogensOf(file, cloud, typeOf(cloud, typeI), htype, loadOptions);
      } catch (...) {
        std::cerr << colorizer.error(exceptionText()) << "\n";
        return 2;
      }
      return cmdHbonds(os, cloud, hCloud, cutoff, typeI, hdist, hangle,
                       allDonors);
    }
    if (cmd == "rings") {
      return cmdRings(os, cloud, cutoff, typeI, ringMax, waterTypes);
    }
    if (cmd == "prisms") {
      return cmdPrisms(os, cloud, cutoff, typeI);
    }
    if (cmd == "cluster") {
      return cmdCluster(os, cloud, cutoff, typeI);
    }
    os << colorizer.error("unknown command: ") << cmd << "\n";
    return 2;
  };

  const bool scoreGuess =
      scoringCommand(cmd) && typeI <= 0 && askedTypes.empty() && !molSet &&
      frameSource(file) == FrameSource::dump;
  const bool rdfPair = (cmd == "rdf" || cmd == "cn") && typesSet;
  const bool loadAll =
      cmd == "pairs" || cmd == "ions" || cmd == "f4" ||
      (cmd == "cn" && ionsFlag) ||
      (rdfPair && rdfTypeI != rdfTypeJ) ||
      (cmd == "density-z" && typeI <= 0) || cmd == "domains" ||
      !askedTypes.empty() || molSet || scoreGuess;
  int loadType = typeI;
  if (loadAll) {
    loadType = -1;
  } else if (rdfPair && rdfTypeI > 0) {
    loadType = rdfTypeI;
  }

  auto recordCmdCitation = [&](const std::string &subcmd) {
    if (subcmd == "chill-plus" || subcmd == "chill") {
      seams::cite::please_cite(seams::cite::CiteKey::ChillPlus);
    } else if (subcmd == "rings" || subcmd == "cages") {
      seams::cite::please_cite(seams::cite::CiteKey::FranzblauRings);
    } else if (subcmd == "monolayer" || subcmd == "nanotube" || subcmd == "confined") {
      seams::cite::please_cite(seams::cite::CiteKey::DseamsConfined2020);
    } else if (subcmd == "tum" || subcmd == "fingerprint") {
      seams::cite::please_cite(seams::cite::CiteKey::DseamsTum2021);
    } else if (subcmd == "hbonds") {
      seams::cite::please_cite(seams::cite::CiteKey::LuzarChandler);
    } else if (subcmd == "voronoi") {
      seams::cite::please_cite(seams::cite::CiteKey::Voropp);
    }
  };

  if (last <= 0 || last == frame) {
#ifdef SEAMS_HAS_MPI
    if (ranks.rank != 0) {
      return 0;
    }
#endif
    Cloud cloud;
    std::ostringstream line;
    FrameCarry frameCarry(false);
    int rc = 0;
    try {
      cloud = load(file, frame, loadType, loadOptions);
      rc = runOne(line, frameCarry, cloud);
    } catch (...) {
      std::cerr << colorizer.error(exceptionText()) << "\n";
      return 2;
    }
    emitResult(std::cout, outputFormat, cmd, cloud.currentFrame, rc,
               line.str());
    rc = delivered(rc);
    if (rc == 0) {
      recordCmdCitation(cmd);
      seams::cite::emit_citations(std::cerr, {}, noCite);
    }
    return rc;
  }

  std::mutex outMu;
  FrameResults results;
  const int typeFilter = std::max(0, loadType);
  // Set below, before the walk starts, once the frame split is known
  std::unique_ptr<FrameCarry> walkCarry;
  // The walk of a dump guesses no type and reads every atom. A command then
  // takes the oxygens of each frame, as it does of a single one, and seams
  // read shows the whole frame.
  const bool guess = loadType == 0 && cmd != "read" &&
                     frameSource(file) == FrameSource::dump;
  auto processFrame = [&](int fr, Cloud &cloud) {
        if (guess) {
          cloud = guessedOxygens(file, cloud);
        }
        std::ostringstream line;
        FrameCarry fresh(false);
        const int one = runOne(line, walkCarry ? *walkCarry : fresh, cloud);
        const std::lock_guard<std::mutex> lock(outMu);
        results[fr] = {one, line.str()};
      };
  bool reads = true;
  int part = 0;
  int parts = 1;
#ifdef SEAMS_HAS_MPI
  if (ranks.size > 1 && frameSource(file) == FrameSource::dump) {
    part = ranks.rank;
    parts = ranks.size;
  } else if (ranks.rank != 0) {
    // Other readers end a range at its first missing frame, so rank 0
    // reads them alone
    reads = false;
  }
#endif
  // One worker sees every frame of its range in order; RingUpdater state
  // cannot be shared between workers
  if (carryFrames && parts == 1 &&
      (jobs == 1 || frameSource(file) != FrameSource::dump)) {
    walkCarry = std::make_unique<FrameCarry>(true);
  }
  // A truncated frame throws on the rank that reads it. Returning
  // before the gather leaves the other rank blocked in MPI_Gatherv.
  std::string frameError;
  try {
    if (reads) {
      forEachInputFrame(file, frame, last, typeFilter, jobs, loadOptions,
                        processFrame, part, parts);
    }
  } catch (...) {
    frameError = exceptionText();
    std::cerr << colorizer.error(frameError) << "\n";
  }
  bool whole = frameError.empty();
#ifdef SEAMS_HAS_MPI
  if (ranks.size > 1 && !gatherFrameResults(ranks, results, whole)) {
    if (ranks.rank == 0) {
      std::cerr << colorizer.error("frame results did not gather: past 2 GiB, "
                                   "or a record that does not unpack")
                << "\n";
    }
    return 2;
  }
#endif
  // A frame that the file does not have gives no result. The first of them
  // fails a strict range; a line for each would not end for a large --last.
  if (strictInput && prints && whole) {
    const long long missing = firstWithoutResult(results, frame);
    if (missing <= last) {
      const int number = static_cast<int>(missing);
      results[number] = {2, noAtoms(number)};
    }
  }
  int rc = 0;
  for (const auto &[number, result] : results) {
    emitResult(std::cout, outputFormat, cmd, number, result.status,
               result.text);
    if (rc == 0 && result.status != 0) {
      rc = result.status;
    }
  }
  if (prints) {
    rc = delivered(rc);
  }
  if (!frameError.empty()) {
    return 2;
  }
  if (rc == 0) {
    recordCmdCitation(cmd);
    seams::cite::emit_citations(std::cerr, {}, noCite);
  }
  return rc;
}
