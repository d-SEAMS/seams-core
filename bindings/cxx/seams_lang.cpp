// Copyright (c) d-SEAMS developers
#include "seams_lang.h"

#include <bond.hpp>
#include <bop.hpp>
#include <chill_plus_scheme.hpp>
#include <chordless.hpp>
#include <cage_affiliation.hpp>
#include <cage_enum.hpp>
#include <cutoff_frame.hpp>
#include <franzblau.hpp>
#include <mol_sys.hpp>
#include <neighbours.hpp>
#include <order_parameter.hpp>
#include <rdf.hpp>
#include <rdf2d.hpp>
#include <ring.hpp>
#include <seams_c_api.h>
#include <seams_input.hpp>
#include <seams_output.hpp>
#include <team_sizes.hpp>
#include <thread_team.hpp>
#include <topo_bulk.hpp>
#include <topo_one_dim.hpp>
#include <topo_two_dim.hpp>
#include <tum_offload.hpp>
#include <water_select.hpp>

#include <edge_set.hpp>

#include <algorithm>
#include <array>
#include <charconv>
#include <chrono>
#include <climits>
#include <cmath>
#include <cstring>
#include <exception>
#include <fstream>
#include <generic.hpp>
#include <memory>
#include <optional>
#include <set>
#include <string>
#include <string_view>
#include <unordered_map>
#include <vector>

#ifndef SEAMS_LANG_VERSION
#define SEAMS_LANG_VERSION "0"
#endif

namespace {

using Cloud = molSys::PointCloud<molSys::Point<double>, double>;

thread_local std::string g_error;

void set_error(const std::string &message) { g_error = message; }

// Called from a handler. A standard exception keeps its text.
// Any other type is reported as unknown and does not leave the handler.
void remember_exception() {
  try {
    throw;
  } catch (const std::exception &ex) {
    set_error(ex.what());
  } catch (...) {
    set_error("unknown error");
  }
}

void clear_error() { g_error.clear(); }

// A gro frame is a title, an atom count, that many atom lines, and a box.
// A missing file or a short frame is -1.
int countGroFrames(const std::string &path) {
  std::ifstream in(path);
  if (!in) {
    return -1;
  }
  int frames = 0;
  std::string line;
  while (std::getline(in, line)) {
    if (!std::getline(in, line)) {
      return -1;
    }
    const char *first = line.data();
    const char *last = first + line.size();
    while (first < last && (*first == ' ' || *first == '\t')) {
      ++first;
    }
    int n = 0;
    const auto parsed = std::from_chars(first, last, n);
    if (parsed.ec != std::errc{} || n < 0) {
      return -1;
    }
    for (int i = 0; i < n; ++i) {
      if (!std::getline(in, line)) {
        return -1;
      }
    }
    if (!std::getline(in, line)) {
      return -1;
    }
    frames += 1;
  }
  return frames > 0 ? frames : -1;
}

// MODEL records are one frame each. A file with atoms and no MODEL is
// one frame. A missing file is -1.
int countPdbFrames(const std::string &path) {
  std::ifstream in(path);
  if (!in) {
    return -1;
  }
  int models = 0;
  int atoms = 0;
  std::string line;
  while (std::getline(in, line)) {
    if (line.rfind("MODEL", 0) == 0) {
      models += 1;
    } else if (line.rfind("ATOM", 0) == 0 || line.rfind("HETATM", 0) == 0) {
      atoms += 1;
    }
  }
  if (models > 0) {
    return models;
  }
  return atoms > 0 ? 1 : -1;
}

// One xyz frame is a count, a comment, and that many atom lines.
// A missing file, a non-numeric count, or a short frame is -1.
int countXyzFrames(const std::string &path) {
  std::ifstream in(path);
  if (!in) {
    return -1;
  }
  int frames = 0;
  std::string line;
  while (std::getline(in, line)) {
    if (line.empty()) {
      continue;
    }
    int n = 0;
    const char *first = line.data();
    const char *last = first + line.size();
    const auto parsed = std::from_chars(first, last, n);
    if (parsed.ec != std::errc{} || parsed.ptr != last || n < 0) {
      // A later trailer is not another frame. A first line that is not
      // a count means this is not a counted xyz.
      return frames > 0 ? frames : 0;
    }
    if (!std::getline(in, line)) {
      return frames > 0 ? frames : -1;
    }
    for (int i = 0; i < n; ++i) {
      if (!std::getline(in, line)) {
        return -1;
      }
    }
    frames += 1;
  }
  return frames > 0 ? frames : -1;
}

std::string extension_of(const std::string &path) {
  const auto dot = path.find_last_of('.');
  if (dot == std::string::npos) {
    return {};
  }
  return path.substr(dot + 1);
}

bool copy_names(const char *const *values, int count,
                std::vector<std::string> &out) {
  if (count < 0 || (count > 0 && values == nullptr)) {
    return false;
  }
  for (int i = 0; i < count; ++i) {
    if (values[i] == nullptr || values[i][0] == '\0') {
      return false;
    }
    out.emplace_back(values[i]);
  }
  return true;
}

bool load_options(const seams_chemfiles_load_options *input,
                  sinp::ChemfilesLoadOptions &out) {
  if (input == nullptr) {
    return true;
  }
  if (!copy_names(input->resnames, input->resname_count,
                  out.residueNames) ||
      !copy_names(input->excluded_resnames, input->excluded_resname_count,
                  out.excludedResidueNames) ||
      !copy_names(input->atomnames, input->atomname_count, out.atomNames) ||
      !copy_names(input->excluded_atomnames,
                  input->excluded_atomname_count, out.excludedAtomNames) ||
      input->type_map_count < 0 ||
      (input->type_map_count > 0 && input->type_map == nullptr)) {
    set_error("invalid chemfiles load options");
    return false;
  }
  for (int i = 0; i < input->type_map_count; ++i) {
    if (input->type_map[i] == nullptr) {
      set_error("invalid chemfiles type map");
      return false;
    }
    const std::string entry(input->type_map[i]);
    const auto equals = entry.find('=');
    if (equals == std::string::npos || equals == 0 ||
        equals + 1 == entry.size()) {
      set_error("chemfiles type map must use NAME=ID");
      return false;
    }
    int id = 0;
    const char *first = entry.data() + equals + 1;
    const char *last = entry.data() + entry.size();
    const auto parsed = std::from_chars(first, last, id);
    if (parsed.ec != std::errc{} || parsed.ptr != last || id <= 0) {
      set_error("chemfiles type map ID must be a positive integer");
      return false;
    }
    const std::string name = entry.substr(0, equals);
    const auto found = out.typeMap.find(name);
    if (found != out.typeMap.end() && found->second != id) {
      set_error("conflicting chemfiles type map for " + name);
      return false;
    }
    out.typeMap[name] = id;
  }
  return true;
}

int resolve_type(const Cloud &cloud, int requested) {
  if (requested > 0) {
    return requested;
  }
  if (cloud.nop == 0) {
    return 1;
  }
  return cloud.pts[0].type;
}

bool keep_atom(int atom_type, int requested) {
  return requested <= 0 || atom_type == requested;
}

struct HbEdge {
  uint32_t donor = 0;
  uint32_t acceptor = 0;
  uint32_t hydrogen = UINT32_MAX;
  double d_DA = NAN;
  double angle = NAN;
};

std::vector<HbEdge> hbond_edges_lang(const Cloud &cloud, double cutoff, int oxygen_type,
                                     int hydrogen_type, double dist_cutoff, double angle_cutoff,
                                     bool with_h, bool with_geometry) {
  Cloud heavy;
  Cloud hydro;
  molSys::copyCell(cloud, heavy);
  molSys::copyCell(cloud, hydro);
  std::vector<int> heavy_to_frame;
  std::vector<int> hydro_to_frame;
  for (int i = 0; i < cloud.nop; ++i) {
    const auto &point = cloud.pts[static_cast<std::size_t>(i)];
    if (point.type == hydrogen_type) {
      hydro.pts.push_back(point);
      hydro_to_frame.push_back(i);
    } else if (oxygen_type <= 0 || point.type == oxygen_type) {
      heavy.pts.push_back(point);
      if (oxygen_type <= 0) {
        heavy.pts.back().type = 1;
      }
      heavy_to_frame.push_back(i);
    }
  }
  heavy.nop = static_cast<int>(heavy.pts.size());
  hydro.nop = static_cast<int>(hydro.pts.size());
  for (int i = 0; i < heavy.nop; ++i) {
    heavy.idIndexMap[heavy.pts[static_cast<std::size_t>(i)].atomID] = i;
  }
  for (int i = 0; i < hydro.nop; ++i) {
    hydro.idIndexMap[hydro.pts[static_cast<std::size_t>(i)].atomID] = i;
  }
  std::vector<HbEdge> out;
  if (heavy.nop == 0 || hydro.nop == 0) {
    return out;
  }
  const int typ = oxygen_type > 0 ? oxygen_type : 1;
  auto rows = nneigh::neighListO(cutoff, heavy, typ);
  auto molIDlist = molSys::hAtomMolList(hydro, heavy);
  std::unordered_map<int, std::vector<int>> donor_h_by_mol;
  for (const auto &row : molIDlist) {
    if (row.size() < 3) {
      continue;
    }
    donor_h_by_mol[row[0]].push_back(row[1]);
    donor_h_by_mol[row[0]].push_back(row[2]);
  }
  for (const auto &row : rows) {
    if (row.size() < 2) {
      continue;
    }
    const auto it_i = heavy.idIndexMap.find(row[0]);
    if (it_i == heavy.idIndexMap.end()) {
      continue;
    }
    const int iatom = it_i->second;
    for (std::size_t j = 1; j < row.size(); ++j) {
      const auto it_j = heavy.idIndexMap.find(row[j]);
      if (it_j == heavy.idIndexMap.end()) {
        continue;
      }
      const int jatom = it_j->second;
      if (iatom >= jatom) {
        continue;
      }
      const int donors[2] = {iatom, jatom};
      const int acceptors[2] = {jatom, iatom};
      bool accepted = false;
      for (int d = 0; d < 2 && !accepted; ++d) {
        const int donor = donors[d];
        const int acceptor = acceptors[d];
        const auto donor_it = donor_h_by_mol.find(heavy.pts[static_cast<std::size_t>(donor)].molID);
        if (donor_it == donor_h_by_mol.end()) {
          continue;
        }
        const auto oo = gen::relDist(heavy, acceptor, donor);
        const std::vector<double> oo_vec{oo[0], oo[1], oo[2]};
        const double oo_len = std::sqrt(oo[0] * oo[0] + oo[1] * oo[1] + oo[2] * oo[2]);
        const double dist2 = dist_cutoff * dist_cutoff;
        for (const int hindex : donor_it->second) {
          if (hindex < 0 || hindex >= hydro.nop) {
            continue;
          }
          const auto oh = gen::relDistFromPoint(
              heavy, acceptor, hydro.pts[static_cast<std::size_t>(hindex)].x,
              hydro.pts[static_cast<std::size_t>(hindex)].y,
              hydro.pts[static_cast<std::size_t>(hindex)].z);
          const double oh2 = oh[0] * oh[0] + oh[1] * oh[1] + oh[2] * oh[2];
          if (oh2 >= dist2) {
            continue;
          }
          const std::vector<double> oh_vec{oh[0], oh[1], oh[2]};
          const double ang = gen::radDeg(gen::eigenVecAngle(oo_vec, oh_vec));
          if (ang > angle_cutoff) {
            continue;
          }
          HbEdge edge{};
          edge.donor = static_cast<uint32_t>(heavy_to_frame[static_cast<std::size_t>(donor)]);
          edge.acceptor = static_cast<uint32_t>(heavy_to_frame[static_cast<std::size_t>(acceptor)]);
          edge.hydrogen = with_h ? static_cast<uint32_t>(hydro_to_frame[static_cast<std::size_t>(hindex)])
                                 : UINT32_MAX;
          if (with_geometry) {
            edge.d_DA = oo_len;
            edge.angle = ang;
          }
          out.push_back(edge);
          accepted = true;
          break;
        }
      }
    }
  }
  std::sort(out.begin(), out.end(), [](const HbEdge &a, const HbEdge &b) {
    if (a.donor != b.donor) {
      return a.donor < b.donor;
    }
    if (a.acceptor != b.acceptor) {
      return a.acceptor < b.acceptor;
    }
    return a.hydrogen < b.hydrogen;
  });
  return out;
}

void write_ice_labels(seams_frame *frame, int type, int *labels, int counts9[9]);
std::vector<std::vector<int>>
pairs_within(const Cloud &cloud, const std::vector<std::vector<int>> &wide,
             double cutoff);

std::vector<std::vector<int>> bond_list(Cloud &cloud, double cutoff, int typ,
                                        const std::string &graph, int k) {
  const double cand = cutoff + 1.5;
  if (graph == "cutoff") {
    return nneigh::neighListO(cutoff, cloud, typ);
  }
  if (graph == "knn-union" || graph == "union") {
    auto rows = nneigh::kNearestNeighbourList(cloud, k, cand, typ, false);
    return pairs_within(cloud, rows, cand);
  }
  if (graph == "mutual" || graph == "knn" || graph == "knn-mutual" ||
      graph.empty()) {
    auto rows = nneigh::kNearestNeighbourList(cloud, k, cand, typ, true);
    return pairs_within(cloud, rows, cand);
  }
  throw std::invalid_argument(
      "unknown bond graph '" + graph +
      "' (use mutual, cutoff, knn-union, or seeded)");
}

std::vector<std::vector<int>>
six_of(const std::vector<std::vector<int>> &rings) {
  std::vector<std::vector<int>> six;
  for (const auto &ring : rings) {
    if (ring.size() == 6) {
      six.push_back(ring);
    }
  }
  return six;
}

void fill_box(const Cloud &cloud, double box9[9]) {
  // The frame stores a LAMMPS dump: bound spans plus xy, xz, yz.
  // Callers read ox, oy, oz, lx, ly, lz, xy, xz, yz, and lx is
  // xhi - xlo, not xhi_bound - xlo_bound.
  double cell[3][3];
  double origin[3];
  nneigh::dumpBoundsToH(cloud, cell, origin);
  box9[0] = origin[0];
  box9[1] = origin[1];
  box9[2] = origin[2];
  box9[3] = cell[0][0];
  box9[4] = cell[1][1];
  box9[5] = cell[2][2];
  box9[6] = cell[1][0];
  box9[7] = cell[2][0];
  box9[8] = cell[2][1];
}

void apply_box(Cloud &cloud, const double *box9) {
  if (!nneigh::setBoxFromLammpsEdges(cloud, box9[0], box9[1], box9[2], box9[3], box9[4],
                                     box9[5], box9[6], box9[7], box9[8])) {
    cloud.box = {box9[3], box9[4], box9[5]};
    cloud.boxLow = {box9[0], box9[1], box9[2]};
  }
}

int path_nframes_local(const char *path) {
  clear_error();
  if (path == nullptr) {
    set_error("path is null");
    return -1;
  }
  try {
    if (!gen::file_exists(path)) {
      set_error("cannot read " + std::string(path));
      return -1;
    }
    const auto ext = extension_of(path);
    if (ext == "lammpstrj" || ext == "dump") {
      const int frames = sinp::nLammpsFrames(path);
      if (frames <= 0) {
        set_error("unreadable dump");
        return -1;
      }
      return frames;
    }
#ifdef SEAMS_HAS_READCON
    if (ext == "con") {
      return sinp::nConFrames(path);
    }
#endif
    // Chemfiles first. A miss falls through to the native counters.
    const int steps = sinp::chemfilesSteps(path);
    if (steps >= 0) {
      return steps;
    }
    if (ext == "gro") {
      const int frames = countGroFrames(path);
      if (frames < 0) {
        set_error("unreadable trajectory");
        return -1;
      }
      return frames;
    }
    if (ext == "pdb") {
      const int frames = countPdbFrames(path);
      if (frames < 0) {
        set_error("unreadable trajectory");
        return -1;
      }
      return frames;
    }
    if (ext == "dcd") {
      set_error("unreadable trajectory");
      return -1;
    }
    if (ext == "xyz") {
      std::ifstream in(path);
      if (!in) {
        set_error("cannot read " + std::string(path));
        return -1;
      }
      const int frames = countXyzFrames(path);
      if (frames > 0) {
        return frames;
      }
      if (frames < 0) {
        set_error("unreadable trajectory");
        return -1;
      }
      // A readable file that is not a counted xyz block is still one
      // native frame.
      return 1;
    }
    return sinp::nLammpsFrames(path);
  } catch (...) {
    remember_exception();
    return -1;
  }
}

} // namespace

struct seams_frame {
  // The list that seams_frame_chill_rings keeps from call to call.
  struct SkinList {
    double cutoff;
    double skin;
    nneigh::CutoffSkin list;
  };

  Cloud cloud;
  std::vector<double> xyz;
  std::vector<int> types;
  std::vector<int> ids;
  std::vector<int> labels;
  std::vector<double> ql;
  std::vector<double> qlbar;
  std::vector<int> per_atom;
  std::vector<double> rdf_r;
  std::vector<double> rdf_g;
  std::vector<int> ring_counts;
  int neighbour_pairs = -1;
  std::optional<SkinList> skin_list;
  // Empty, or one entry per kept water oxygen. A list shorter than nop
  // means later analyses run on that subset and leave ions unclassified.
  std::vector<int> oxygen_index;
  // Dump the frame was read from. Hydrogen-bond rings re-read type 1
  // from this path; an arrays frame has no path.
  std::string source_path;

  void sync_arrays() {
    const int n = cloud.nop;
    xyz.resize(static_cast<std::size_t>(std::max(n, 0)) * 3);
    types.resize(static_cast<std::size_t>(std::max(n, 0)));
    ids.resize(static_cast<std::size_t>(std::max(n, 0)));
    for (int i = 0; i < n; ++i) {
      const auto &point = cloud.pts[static_cast<std::size_t>(i)];
      xyz[static_cast<std::size_t>(3 * i)] = point.x;
      xyz[static_cast<std::size_t>(3 * i + 1)] = point.y;
      xyz[static_cast<std::size_t>(3 * i + 2)] = point.z;
      types[static_cast<std::size_t>(i)] = point.type;
      ids[static_cast<std::size_t>(i)] = point.atomID;
    }
  }
};

const char *seams_lang_version(void) { return SEAMS_LANG_VERSION; }

const char *seams_lang_last_error(void) { return g_error.c_str(); }

int seams_lang_path_nframes(const char *path) { return path_nframes_local(path); }

// The former names. Programs and bindings built with them look them up here.
const char *seams_last_error(void) { return seams_lang_last_error(); }

int seams_path_nframes(const char *path) { return seams_lang_path_nframes(path); }

seams_frame *seams_frame_read(const char *path, int frame, int type_filter) {
  return seams_frame_read_options(path, frame, type_filter, nullptr);
}

seams_frame *seams_frame_read_options(
    const char *path, int frame, int type_filter,
    const seams_chemfiles_load_options *options) {
  clear_error();
  if (path == nullptr) {
    set_error("path is null");
    return nullptr;
  }
  if (frame < 1) {
    set_error("frame index must be positive");
    return nullptr;
  }
  // A CON file is not counted first: its reader tells a frame past the end from
  // one it cannot read.
  const int nframes = extension_of(path) == "con" ? 0 : path_nframes_local(path);
  if (nframes > 0 && frame > nframes) {
    set_error("frame index is past the end of the trajectory");
    return nullptr;
  }
  clear_error();
  try {
    sinp::ChemfilesLoadOptions parsedOptions;
    if (!load_options(options, parsedOptions)) {
      return nullptr;
    }
    auto owned = std::make_unique<seams_frame>();
    seams_frame *out = owned.get();
    out->cloud = sinp::openFrame(path, frame, type_filter, {}, parsedOptions);
    if (out->cloud.currentFrame <= 0) {
      out->cloud.currentFrame = frame > 0 ? frame : 1;
    }
    out->source_path = path;
    out->sync_arrays();
    return owned.release();
  } catch (...) {
    remember_exception();
    return nullptr;
  }
}

seams_frame *seams_frame_from_arrays(const double *xyz, int n,
                                    const double *box9, const int *types,
                                    const int *ids) {
  clear_error();
  if (xyz == nullptr || box9 == nullptr || n <= 0) {
    set_error("xyz, box, and a positive atom count are required");
    return nullptr;
  }
  try {
    auto owned = std::make_unique<seams_frame>();
    seams_frame *out = owned.get();
    Cloud &cloud = out->cloud;
    cloud.nop = n;
    cloud.currentFrame = 1;
    apply_box(cloud, box9);
    cloud.pts.resize(static_cast<std::size_t>(n));
    for (int i = 0; i < n; ++i) {
      auto &point = cloud.pts[static_cast<std::size_t>(i)];
      point.x = xyz[3 * i];
      point.y = xyz[3 * i + 1];
      point.z = xyz[3 * i + 2];
      point.type = types != nullptr ? types[i] : 1;
      point.atomID = ids != nullptr ? ids[i] : i + 1;
      point.molID = point.atomID;
      cloud.idIndexMap[point.atomID] = i;
    }
    out->sync_arrays();
    return owned.release();
  } catch (...) {
    remember_exception();
    return nullptr;
  }
}

seams_frame *seams_frame_from_species(const double *xyz, int n,
                                     const double *box9, const int *types,
                                     const int *ids, const int *mols) {
  seams_frame *out = seams_frame_from_arrays(xyz, n, box9, types, ids);
  if (out == nullptr || mols == nullptr) {
    return out;
  }
  for (int i = 0; i < n; ++i) {
    out->cloud.pts[static_cast<std::size_t>(i)].molID = mols[i];
  }
  out->sync_arrays();
  return out;
}

seams_frame *seams_frame_from_hydrogen_cloud(
    const double *heavy_xyz, int n_heavy, const int *heavy_types, const int *heavy_ids,
    const int *heavy_mols, const double *hydrogen_xyz, int n_hydrogen,
    const int *hydrogen_types, const int *hydrogen_ids, const int *hydrogen_mols,
    const double *box9) {
  clear_error();
  if (heavy_xyz == nullptr || box9 == nullptr || heavy_types == nullptr || n_heavy <= 0) {
    set_error("heavy coordinates, types, a positive heavy count, and a box are required");
    return nullptr;
  }
  if (n_hydrogen < 0) {
    set_error("hydrogen count must be zero or positive");
    return nullptr;
  }
  if (n_hydrogen > 0 && (hydrogen_xyz == nullptr || hydrogen_types == nullptr)) {
    set_error("hydrogen coordinates and types are required");
    return nullptr;
  }
  if (n_hydrogen > INT_MAX - n_heavy) {
    set_error("atom count does not fit in the frame");
    return nullptr;
  }
  for (int i = 0; i < 9; ++i) {
    if (!std::isfinite(box9[i])) {
      set_error("box contains a non-finite number");
      return nullptr;
    }
  }
  const int n = n_heavy + n_hydrogen;
  try {
    auto owned = std::make_unique<seams_frame>();
    seams_frame *out = owned.get();
    Cloud &cloud = out->cloud;
    if (!nneigh::setBoxFromLammpsEdges(cloud, box9[0], box9[1], box9[2], box9[3], box9[4],
                                       box9[5], box9[6], box9[7], box9[8])) {
      set_error("box edge lengths must be positive");
      return nullptr;
    }
    cloud.nop = n;
    cloud.currentFrame = 1;
    cloud.pts.resize(static_cast<std::size_t>(n));
    for (int i = 0; i < n; ++i) {
      const bool hydrogen = i >= n_heavy;
      const int local = hydrogen ? i - n_heavy : i;
      const double *xyz = hydrogen ? hydrogen_xyz : heavy_xyz;
      const int *types = hydrogen ? hydrogen_types : heavy_types;
      const int *ids = hydrogen ? hydrogen_ids : heavy_ids;
      const int *mols = hydrogen ? hydrogen_mols : heavy_mols;
      const std::size_t offset = static_cast<std::size_t>(3) * static_cast<std::size_t>(local);
      if (!std::isfinite(xyz[offset]) || !std::isfinite(xyz[offset + 1]) ||
          !std::isfinite(xyz[offset + 2])) {
        set_error("a coordinate is not finite");
        return nullptr;
      }
      auto &point = cloud.pts[static_cast<std::size_t>(i)];
      point.x = xyz[offset];
      point.y = xyz[offset + 1];
      point.z = xyz[offset + 2];
      point.type = types[local];
      point.atomID = ids != nullptr ? ids[local] : i + 1;
      point.molID = mols != nullptr ? mols[local] : point.atomID;
      if (!cloud.idIndexMap.emplace(point.atomID, i).second) {
        set_error("atom ids are not unique");
        return nullptr;
      }
    }
    out->sync_arrays();
    return owned.release();
  } catch (...) {
    remember_exception();
    return nullptr;
  }
}

int seams_frame_select(seams_frame *frame, int type, const int *mols, int nmol) {
  clear_error();
  if (frame == nullptr) {
    set_error("frame is null");
    return 1;
  }
  try {
    water::Request request;
    if (type > 0) {
      request.type = type;
    } else if (type < 0) {
      throw std::invalid_argument("atom type must be positive");
    }
    if (mols != nullptr && nmol > 0) {
      request.mol_mode = water::MolMode::Ids;
      request.molecules.assign(mols, mols + nmol);
    } else if (type <= 0) {
      request.mol_mode = water::MolMode::Water;
    }
    const auto selection = water::selectOxygens(frame->cloud, request);
    frame->oxygen_index = selection.index;
    return 0;
  } catch (const std::exception &ex) {
    set_error(ex.what());
    return 1;
  } catch (...) {
    set_error("unknown error");
    return 1;
  }
}

void seams_frame_free(seams_frame *frame) { delete frame; }

int seams_frame_nop(const seams_frame *frame) {
  return frame == nullptr ? 0 : frame->cloud.nop;
}

int seams_frame_index(const seams_frame *frame) {
  return frame == nullptr ? 0 : frame->cloud.currentFrame;
}

void seams_frame_box(const seams_frame *frame, double box9[9]) {
  if (frame == nullptr || box9 == nullptr) {
    return;
  }
  fill_box(frame->cloud, box9);
}

const double *seams_frame_positions(const seams_frame *frame) {
  if (frame == nullptr || frame->xyz.empty()) {
    return nullptr;
  }
  return frame->xyz.data();
}

const int *seams_frame_types(const seams_frame *frame) {
  if (frame == nullptr || frame->types.empty()) {
    return nullptr;
  }
  return frame->types.data();
}

const int *seams_frame_ids(const seams_frame *frame) {
  if (frame == nullptr || frame->ids.empty()) {
    return nullptr;
  }
  return frame->ids.data();
}

namespace {

bool drops_atoms(const seams_frame *frame) {
  return frame != nullptr && !frame->oxygen_index.empty() &&
         static_cast<int>(frame->oxygen_index.size()) < frame->cloud.nop;
}

// Whether a call for this type stays on the calling thread, by the rule for
// its atoms (team_sizes.hpp). A null frame has none.
template <class Rule>
bool stays(const seams_frame *frame, int type, const Rule &rule) {
  if (frame == nullptr) {
    return true;
  }
  if (drops_atoms(frame)) {
    return rule(seams::solo::Atoms{
        frame->cloud, {}, static_cast<int>(frame->oxygen_index.size())});
  }
  const int typ = resolve_type(frame->cloud, type);
  return rule(seams::solo::Atoms{frame->cloud, {&typ, 1}});
}

// Whether the graph is the cutoff list. A null or empty name is the graph a
// call takes by itself.
bool cutoff_graph(const char *graph, bool unnamed) {
  return graph == nullptr || graph[0] == '\0' ? unnamed
                                              : std::strcmp(graph, "cutoff") == 0;
}

seams_frame oxygen_subframe(const seams_frame *frame) {
  water::Selection selection;
  selection.index = frame->oxygen_index;
  selection.n_oxygen = static_cast<int>(selection.index.size());
  selection.keep.assign(static_cast<std::size_t>(std::max(frame->cloud.nop, 0)),
                        0);
  for (int index : selection.index) {
    if (index >= 0 && index < frame->cloud.nop) {
      selection.keep[static_cast<std::size_t>(index)] = 1;
    }
  }
  seams_frame sub;
  sub.cloud = water::subsetCloud(frame->cloud, selection);
  return sub;
}

// Labels of the selected atoms, written over the whole frame. Every other
// atom is unclassified.
void spread_labels(seams_frame *frame, const std::vector<int> &picked,
                   int *labels) {
  const int n = frame->cloud.nop;
  frame->labels.assign(
      static_cast<std::size_t>(std::max(n, 0)),
      static_cast<int>(molSys::atom_state_type::unclassified));
  for (std::size_t k = 0; k < frame->oxygen_index.size(); ++k) {
    const int index = frame->oxygen_index[k];
    if (index >= 0 && index < n) {
      frame->labels[static_cast<std::size_t>(index)] = picked[k];
    }
  }
  if (labels != nullptr && n > 0) {
    std::memcpy(labels, frame->labels.data(),
                static_cast<std::size_t>(n) * sizeof(int));
  }
}

// One value per selected atom, written over the whole frame. Every other
// atom gets zero. Nothing is written to a null out.
void spread_values(const seams_frame *frame, const std::vector<double> &picked,
                   double *out) {
  if (out == nullptr) {
    return;
  }
  const int n = frame->cloud.nop;
  std::fill_n(out, std::max(n, 0), 0.0);
  const std::size_t kept = std::min(picked.size(), frame->oxygen_index.size());
  for (std::size_t k = 0; k < kept; ++k) {
    const int index = frame->oxygen_index[k];
    if (index >= 0 && index < n) {
      out[index] = picked[k];
    }
  }
}

// The order parameters of the last call stay on the frame, here those of
// its selected atoms.
void keep_order(seams_frame *frame, const seams_frame &sub) {
  const auto n = static_cast<std::size_t>(std::max(frame->cloud.nop, 0));
  frame->ql.resize(n);
  spread_values(frame, sub.ql, frame->ql.data());
  frame->qlbar.resize(n);
  spread_values(frame, sub.qlbar, frame->qlbar.data());
}

// q4 and q6 of the selected atoms, written over the whole frame. call fills
// the columns of the frame of those atoms.
template <class Call>
int selected_q4_q6(seams_frame *frame, double *q4, double *q6, double *q4bar,
                   double *q6bar, const Call &call) {
  seams_frame sub = oxygen_subframe(frame);
  const auto size = static_cast<std::size_t>(sub.cloud.nop);
  std::vector<double> sub4(size);
  std::vector<double> sub6(size);
  std::vector<double> bar4(q4bar != nullptr ? size : 0);
  std::vector<double> bar6(q6bar != nullptr ? size : 0);
  const int rc = call(&sub, sub4.data(), sub6.data(),
                      q4bar != nullptr ? bar4.data() : nullptr,
                      q6bar != nullptr ? bar6.data() : nullptr);
  if (rc != 0) {
    return rc;
  }
  spread_values(frame, sub4, q4);
  spread_values(frame, sub6, q6);
  spread_values(frame, bar4, q4bar);
  spread_values(frame, bar6, q6bar);
  keep_order(frame, sub);
  return 0;
}

int classify_chill(seams_frame *frame, double cutoff, int type,
                   const char *graph, bool plus, const char *rule, int *labels,
                   int counts9[9]) {
  const std::string_view named = rule == nullptr ? "" : rule;
  const bool published =
      named.empty() || named == "chill+" || named == "published";
  const seams::FairWidth fair(
      false, stays(frame, type, [&](const seams::solo::Atoms &atoms) {
        if (!cutoff_graph(graph, true)) {
          return seams::solo::nearest(atoms, 4);
        }
        return plus && published ? seams::solo::chillCutoff(atoms)
                                 : seams::solo::cutoffList(atoms, cutoff);
      }));
  clear_error();
  if (frame == nullptr) {
    set_error("frame is null");
    return 1;
  }
  if (!(cutoff > 0.0) || !std::isfinite(cutoff)) {
    set_error("cutoff must be finite and positive");
    return 1;
  }
  if (drops_atoms(frame)) {
    seams_frame sub = oxygen_subframe(frame);
    std::vector<int> subLabels(
        static_cast<std::size_t>(std::max(sub.cloud.nop, 0)));
    int subCounts[9] = {};
    const int rc = classify_chill(&sub, cutoff, type, graph, plus, rule,
                                  sub.cloud.nop > 0 ? subLabels.data() : nullptr,
                                  subCounts);
    if (rc != 0) {
      return rc;
    }
    spread_labels(frame, subLabels, labels);
    if (counts9 != nullptr) {
      std::memcpy(counts9, subCounts, sizeof(subCounts));
    }
    return 0;
  }
  try {
    const int typ = resolve_type(frame->cloud, type);
    const std::string which =
        (graph == nullptr || graph[0] == '\0') ? "cutoff" : graph;
    if (which != "cutoff" && which != "mutual") {
      throw std::invalid_argument("unknown CHILL graph '" + which +
                                  "' (use cutoff or mutual)");
    }
    // Published cutoff CHILL+ reads its own pair rows. The solid-harmonic
    // kernel handles an orthorhombic cell and a restricted triclinic cell.
    // The CSR route covers the same cells when that kernel declines, and
    // every other graph keeps the neighbour list the caller asked for.
    bool publishedCutoff = false;
    if (plus && which == "cutoff" && published &&
        chill::chillPlusPublishedCutoff(frame->cloud, cutoff, typ)) {
      publishedCutoff = true;
    } else if (plus && which == "cutoff" && published) {
      std::vector<int> subset;
      const std::vector<int> *sub = nullptr;
      if (typ > 0) {
        subset.reserve(static_cast<std::size_t>(frame->cloud.nop));
        for (int i = 0; i < frame->cloud.nop; ++i) {
          if (frame->cloud.pts[static_cast<std::size_t>(i)].type == typ) {
            subset.push_back(i);
          }
        }
        sub = &subset;
      }
      std::vector<int> offsets;
      std::vector<int> cols;
      if (nneigh::orthoFullCsr(frame->cloud, sub, cutoff, offsets, cols, false)) {
        chill::chillPlusFromCsr(frame->cloud, offsets, cols);
        write_ice_labels(frame, type, labels, counts9);
        return 0;
      }
    }
    if (!publishedCutoff) {
      auto nList = bond_list(frame->cloud, cutoff, typ, which, 4);
      if (plus) {
        chill::applyChillPlus(frame->cloud, nList, chill::chillPlusRule(named),
                              false);
      } else {
        chill::getCorrel(frame->cloud, nList, false);
        chill::getIceTypeNoPrint(frame->cloud, nList, false);
      }
    }
    const int n = frame->cloud.nop;
    frame->labels.assign(static_cast<std::size_t>(std::max(n, 0)), 6);
    int counts[9] = {};
    for (int i = 0; i < n; ++i) {
      const auto &point = frame->cloud.pts[static_cast<std::size_t>(i)];
      int label = static_cast<int>(point.iceType);
      if (!keep_atom(point.type, type)) {
        label = static_cast<int>(molSys::atom_state_type::unclassified);
      }
      frame->labels[static_cast<std::size_t>(i)] = label;
      if (keep_atom(point.type, type)) {
        counts[label] += 1;
      }
    }
    if (labels != nullptr) {
      if (n > 0) {
        std::memcpy(labels, frame->labels.data(),
                    static_cast<std::size_t>(n) * sizeof(int));
      }
    }
    if (counts9 != nullptr) {
      std::memcpy(counts9, counts, sizeof(counts));
    }
    return 0;
  } catch (...) {
    remember_exception();
    return 1;
  }
}

std::vector<std::vector<int>> index_graph(seams_frame *frame, double cutoff,
                                          int typ, const std::string &graph,
                                          int k) {
  if (graph == "seeded") {
    throw std::invalid_argument("seeded is a cage graph, not a ring graph");
  }
  auto ids = bond_list(frame->cloud, cutoff, typ, graph, k);
  return nneigh::neighbourListByIndex(frame->cloud, ids);
}

// Pairs of a wide list whose nearest image is inside cutoff now, by the test of
// neighListO: a pair on the cutoff is not a neighbour, and a pair within
// rounding of it is settled exactly.
std::vector<std::vector<int>>
pairs_within(const Cloud &cloud, const std::vector<std::vector<int>> &wide,
             double cutoff) {
  const gen::FracBox box = gen::makeFracBox(cloud);
  const seams::exact::CutoffTest test(cutoff, seams::exact::latticeOf(box),
                                      seams::exact::spanOf(cloud, box),
                                      cloud.pts.data());
  std::vector<std::vector<int>> out(wide.size());
  for (std::size_t row = 0; row < wide.size(); ++row) {
    if (wide[row].empty()) {
      continue;
    }
    auto &kept = out[row];
    kept.push_back(wide[row][0]);
    const auto self = cloud.idIndexMap.find(wide[row][0]);
    if (self == cloud.idIndexMap.end()) {
      continue;
    }
    for (std::size_t j = 1; j < wide[row].size(); ++j) {
      const auto other = cloud.idIndexMap.find(wide[row][j]);
      if (other != cloud.idIndexMap.end() &&
          seams::exact::pairInside(test, box, cloud, self->second,
                                   other->second)) {
        kept.push_back(wide[row][j]);
      }
    }
  }
  return out;
}

void write_ice_labels(seams_frame *frame, int type, int *labels, int counts9[9]) {
  const int n = frame->cloud.nop;
  frame->labels.assign(static_cast<std::size_t>(std::max(n, 0)), 6);
  int counts[9] = {};
  for (int i = 0; i < n; ++i) {
    const auto &point = frame->cloud.pts[static_cast<std::size_t>(i)];
    int label = static_cast<int>(point.iceType);
    if (!keep_atom(point.type, type)) {
      label = static_cast<int>(molSys::atom_state_type::unclassified);
    }
    frame->labels[static_cast<std::size_t>(i)] = label;
    if (keep_atom(point.type, type)) {
      counts[label] += 1;
    }
  }
  if (labels != nullptr && n > 0) {
    std::memcpy(labels, frame->labels.data(),
                static_cast<std::size_t>(n) * sizeof(int));
  }
  if (counts9 != nullptr) {
    std::memcpy(counts9, counts, sizeof(counts));
  }
}

} // namespace

int seams_frame_set_positions(seams_frame *frame, const double *xyz, int n,
                             const double *box9) {
  clear_error();
  if (frame == nullptr || xyz == nullptr || box9 == nullptr || n <= 0) {
    set_error("positions need a frame, a box, and a positive atom count");
    return 1;
  }
  if (frame->cloud.nop != n ||
      frame->cloud.pts.size() != static_cast<std::size_t>(n)) {
    set_error("position update needs the same atom count");
    return 1;
  }
  try {
    apply_box(frame->cloud, box9);
    frame->xyz.resize(static_cast<std::size_t>(n) * 3);
    for (int i = 0; i < n; ++i) {
      auto &point = frame->cloud.pts[static_cast<std::size_t>(i)];
      const std::size_t base = static_cast<std::size_t>(3 * i);
      point.x = xyz[base];
      point.y = xyz[base + 1];
      point.z = xyz[base + 2];
      frame->xyz[base] = point.x;
      frame->xyz[base + 1] = point.y;
      frame->xyz[base + 2] = point.z;
    }
    return 0;
  } catch (...) {
    remember_exception();
    return 1;
  }
}

int seams_frame_chill_rings(seams_frame *frame, double cutoff, int type,
                           const char *graph, int max_ring, double skin,
                           int *labels, int counts9[9], int *ring_counts,
                           int ring_counts_len, seams_phase_times *times) {
  const seams::FairWidth fair(
      false, stays(frame, type, [&](const seams::solo::Atoms &atoms) {
        return cutoff_graph(graph, true) ? seams::solo::ringCutoff(atoms, cutoff)
                                         : seams::solo::ringNearest(atoms, 4);
      }));
  clear_error();
  if (frame == nullptr || labels == nullptr || counts9 == nullptr ||
      ring_counts == nullptr || max_ring < 3 ||
      ring_counts_len < max_ring + 1 || !(cutoff > 0.0)) {
    set_error("CHILL+ and rings need a frame, a cutoff, and count buffers");
    return 1;
  }
  try {
    if (drops_atoms(frame)) {
      seams_frame sub = oxygen_subframe(frame);
      std::vector<int> subLabels(static_cast<std::size_t>(sub.cloud.nop));
      // A list kept between calls joins the selected atoms.
      std::swap(sub.skin_list, frame->skin_list);
      const int rc = seams_frame_chill_rings(
          &sub, cutoff, type, graph, max_ring, skin, subLabels.data(), counts9,
          ring_counts, ring_counts_len, times);
      std::swap(sub.skin_list, frame->skin_list);
      if (rc == 0) {
        spread_labels(frame, subLabels, labels);
      }
      return rc;
    }
    using clock = std::chrono::steady_clock;
    const int typ = resolve_type(frame->cloud, type);
    const std::string which =
        (graph == nullptr || graph[0] == '\0') ? std::string("cutoff") : graph;
    const auto t0 = clock::now();
    bool listed = false;
    int reused = 0;
    std::vector<int> fresh_offsets;
    std::vector<int> fresh_cols;
    const std::vector<int> *offsets = &fresh_offsets;
    const std::vector<int> *cols = &fresh_cols;
    if (which == "cutoff") {
      std::vector<int> subset;
      const std::vector<int> *sub = nullptr;
      if (typ > 0) {
        subset.reserve(static_cast<std::size_t>(frame->cloud.nop));
        for (int i = 0; i < frame->cloud.nop; ++i) {
          if (frame->cloud.pts[static_cast<std::size_t>(i)].type == typ) {
            subset.push_back(i);
          }
        }
        sub = &subset;
      }
      if (skin > 0.0) {
        auto &kept = frame->skin_list;
        if (!kept || kept->cutoff != cutoff || kept->skin != skin) {
          kept.emplace(seams_frame::SkinList{
              cutoff, skin, nneigh::CutoffSkin(cutoff, skin)});
        }
        listed = kept->list.update(frame->cloud, sub);
        reused = kept->list.lastReused() ? 1 : 0;
        offsets = &kept->list.offsets();
        cols = &kept->list.cols();
      } else {
        listed = nneigh::orthoFullCsr(frame->cloud, sub, cutoff, fresh_offsets,
                                      fresh_cols, false);
      }
    }
    std::vector<std::vector<int>> bonds;
    if (!listed) {
      // Leave the OpenMP team as it is. Changing its width sleeps the
      // workers and the ring search pays to create them again. The guard
      // clears the flag if the neighbour build throws.
      struct SerialCutoffGuard {
        SerialCutoffGuard() { nneigh::preferSerialCutoff(true); }
        ~SerialCutoffGuard() { nneigh::preferSerialCutoff(false); }
      };
      const SerialCutoffGuard guard;
      bonds = bond_list(frame->cloud, cutoff, typ, which, 4);
    }
    const auto t1 = clock::now();
    if (listed) {
      chill::chillPlusFromCsr(frame->cloud, *offsets, *cols);
    } else {
      chill::applyChillPlus(frame->cloud, bonds, chill::chillPlusRule(""),
                            false);
    }
    write_ice_labels(frame, type, labels, counts9);
    const auto t2 = clock::now();
    const auto rings =
        listed ? primitive::ringNetwork(*offsets, *cols, max_ring)
               : primitive::ringNetwork(
                     nneigh::neighbourListByIndex(frame->cloud, bonds),
                     max_ring);
    std::fill(ring_counts, ring_counts + ring_counts_len, 0);
    for (const auto &ring : rings) {
      const int size = static_cast<int>(ring.size());
      if (size >= 0 && size < ring_counts_len) {
        ring_counts[size] += 1;
      }
    }
    const auto t3 = clock::now();
    if (times != nullptr) {
      const auto seconds = [](clock::duration span) {
        return std::chrono::duration<double>(span).count();
      };
      times->neighbours = seconds(t1 - t0);
      times->chill = seconds(t2 - t1);
      times->rings = seconds(t3 - t2);
      times->reused = reused;
    }
    return 0;
  } catch (...) {
    remember_exception();
    return 1;
  }
}

int seams_frame_chill_plus(seams_frame *frame, double cutoff, int type,
                           const char *graph, int *labels, int counts9[9]) {
  return classify_chill(frame, cutoff, type, graph, true, nullptr, labels,
                        counts9);
}

int seams_frame_chill_plus_rule(seams_frame *frame, double cutoff, int type,
                                const char *graph, const char *rule,
                                int *labels, int counts9[9]) {
  return classify_chill(frame, cutoff, type, graph, true, rule, labels,
                        counts9);
}

int seams_frame_chill(seams_frame *frame, double cutoff, int type,
                      const char *graph, int *labels, int counts9[9]) {
  return classify_chill(frame, cutoff, type, graph, false, nullptr, labels,
                        counts9);
}

int seams_frame_rings(seams_frame *frame, double cutoff, int type,
                      const char *graph, int max_depth, int *counts,
                      int counts_len) {
  // Hydrogen bonds are looked for among all atoms of the trajectory's frame.
  const bool hydrogens = graph != nullptr && std::strcmp(graph, "hbond") == 0;
  const seams::FairWidth fair(
      false,
      !hydrogens && stays(frame, type, [&](const seams::solo::Atoms &atoms) {
        return cutoff_graph(graph, false) ? seams::solo::ringCutoff(atoms, cutoff)
                                          : seams::solo::ringNearest(atoms, 4);
      }));
  clear_error();
  if (frame == nullptr || counts == nullptr || max_depth < 3 ||
      counts_len < max_depth + 1) {
    set_error("rings need a frame, max_depth >= 3, and counts_len");
    return 1;
  }
  if (!(cutoff > 0.0) || !std::isfinite(cutoff)) {
    set_error("cutoff must be finite and positive");
    return 1;
  }
  if (drops_atoms(frame)) {
    seams_frame sub = oxygen_subframe(frame);
    return seams_frame_rings(&sub, cutoff, type, graph, max_depth, counts,
                             counts_len);
  }
  try {
    const int typ = resolve_type(frame->cloud, type);
    const std::string which = graph == nullptr ? "mutual" : graph;
    if (which == "hbond") {
      if (frame->source_path.empty()) {
        set_error("hydrogen-bond rings need a trajectory path");
        return 1;
      }
      // pydseamslib 2.11.1: a type-2 oxygen dump uses H type 1, the
      // 2.42 A acceptor-H distance, and a 30 degree O-O-H angle.
      auto ids = nneigh::neighListO(cutoff, frame->cloud, typ);
      auto hb = bond::populateHbonds(frame->source_path, frame->cloud, ids,
                                     frame->cloud.currentFrame, 1);
      auto idx = nneigh::neighbourListByIndex(frame->cloud, hb);
      const auto rings = primitive::ringNetwork(idx, max_depth);
      std::fill(counts, counts + counts_len, 0);
      for (const auto &ring : rings) {
        const int size = static_cast<int>(ring.size());
        if (size >= 0 && size < counts_len) {
          counts[size] += 1;
        }
      }
      return 0;
    }
    if (which == "cutoff") {
      std::vector<int> subset;
      const std::vector<int> *sub = nullptr;
      if (typ > 0) {
        subset.reserve(static_cast<std::size_t>(frame->cloud.nop));
        for (int i = 0; i < frame->cloud.nop; ++i) {
          if (frame->cloud.pts[static_cast<std::size_t>(i)].type == typ) {
            subset.push_back(i);
          }
        }
        sub = &subset;
      }
      std::vector<int> offsets;
      std::vector<int> cols;
      if (nneigh::orthoFullCsr(frame->cloud, sub, cutoff, offsets, cols, false)) {
        const auto rings = primitive::ringNetwork(offsets, cols, max_depth);
        std::fill(counts, counts + counts_len, 0);
        for (const auto &ring : rings) {
          const int size = static_cast<int>(ring.size());
          if (size >= 0 && size < counts_len) {
            counts[size] += 1;
          }
        }
        return 0;
      }
    }
    auto idx = index_graph(frame, cutoff, typ, which, 4);
    const auto rings = primitive::ringNetwork(idx, max_depth);
    std::fill(counts, counts + counts_len, 0);
    for (const auto &ring : rings) {
      counts[static_cast<int>(ring.size())] += 1;
    }
    return 0;
  } catch (...) {
    remember_exception();
    return 1;
  }
}

int seams_graph_rings(const int *offsets, int n_offsets, const int *columns,
                      int n_columns, int max_depth, int *histogram,
                      int histogram_len, int *ring_offsets,
                      int ring_offsets_cap, int *vertices, int vertices_cap,
                      int *n_rings, int *n_vertices) {
  clear_error();
  if (offsets == nullptr || n_offsets < 1 || n_columns < 0 ||
      (columns == nullptr && n_columns != 0) || max_depth < 3 ||
      max_depth > 12 ||
      histogram == nullptr || histogram_len < max_depth + 1 ||
      n_rings == nullptr || n_vertices == nullptr) {
    set_error("explicit rings need valid CSR, histogram, and size outputs");
    return 1;
  }
  try {
    const std::vector<int> off(offsets, offsets + n_offsets);
    std::vector<int> cols;
    if (n_columns != 0) {
      cols.assign(columns, columns + n_columns);
    }
    const auto rings =
        primitive::ringNetworkSymmetrized(off, cols, max_depth);
    const auto counts = primitive::ringSizeHistogram(rings, max_depth);
    std::copy(counts.begin(), counts.end(), histogram);
    std::size_t flat = 0;
    for (const auto &cycle : rings) {
      flat += cycle.size();
    }
    if (rings.size() > static_cast<std::size_t>(INT_MAX) ||
        flat > static_cast<std::size_t>(INT_MAX)) {
      set_error("explicit ring output is too large");
      return 1;
    }
    *n_rings = static_cast<int>(rings.size());
    *n_vertices = static_cast<int>(flat);
    if (ring_offsets == nullptr && vertices == nullptr) {
      return 0;
    }
    if (ring_offsets == nullptr || vertices == nullptr ||
        ring_offsets_cap < *n_rings + 1 || vertices_cap < *n_vertices) {
      set_error("explicit ring output buffer is short");
      return 1;
    }
    int at = 0;
    ring_offsets[0] = 0;
    for (int i = 0; i < *n_rings; ++i) {
      for (const int vertex : rings[static_cast<std::size_t>(i)]) {
        vertices[at++] = vertex;
      }
      ring_offsets[i + 1] = at;
    }
    return 0;
  } catch (...) {
    remember_exception();
    return 1;
  }
}

int seams_frame_ring_winding(const seams_frame *frame,
                             const int *ring_offsets, int n_rings,
                             const int *vertices, int n_vertices, int axis,
                             int *axis_winding, int *contractible) {
  clear_error();
  if (frame == nullptr || ring_offsets == nullptr || n_rings < 0 ||
      n_vertices < 0 || (vertices == nullptr && n_vertices != 0) ||
      axis < 0 || axis > 2 || axis_winding == nullptr ||
      contractible == nullptr) {
    set_error("ring winding input is invalid");
    return 1;
  }
  if (ring_offsets[0] != 0 || ring_offsets[n_rings] != n_vertices) {
    set_error("packed ring offsets do not span the vertices");
    return 1;
  }
  try {
    std::vector<std::vector<int>> rings(
        static_cast<std::size_t>(n_rings));
    for (int i = 0; i < n_rings; ++i) {
      const int begin = ring_offsets[i];
      const int end = ring_offsets[i + 1];
      if (begin < 0 || end < begin || end > n_vertices) {
        set_error("packed ring offsets are not monotone");
        return 1;
      }
      if (end - begin < 3) {
        set_error("a packed ring has fewer than three vertices");
        return 1;
      }
      rings[static_cast<std::size_t>(i)].assign(vertices + begin,
                                                vertices + end);
    }
    const auto winding = ring::ringWindings(rings, frame->cloud);
    for (int i = 0; i < n_rings; ++i) {
      const auto &shift = winding[static_cast<std::size_t>(i)];
      axis_winding[i] = shift[static_cast<std::size_t>(axis)];
      contractible[i] =
          shift[0] == 0 && shift[1] == 0 && shift[2] == 0 ? 1 : 0;
    }
    return 0;
  } catch (...) {
    remember_exception();
    return 1;
  }
}

namespace {

// The graph seams_neighbours_build makes, so the cycles carry the same
// indices as seams_rings_chordless on the same frame. A type <= 0 on a
// frame with more than one species bonds every atom.
void chordless_graph(const Cloud &cloud, double cutoff, int type,
                     const std::string &graph, std::vector<int> &offsets,
                     std::vector<int> &cols) {
  if (graph == "cutoff") {
    std::vector<int> subset;
    const std::vector<int> *sub = nullptr;
    if (type > 0) {
      bool uniform = cloud.nop > 0;
      for (int i = 0; i < cloud.nop && uniform; ++i) {
        uniform = cloud.pts[static_cast<std::size_t>(i)].type == type;
      }
      if (!uniform) {
        for (int i = 0; i < cloud.nop; ++i) {
          if (cloud.pts[static_cast<std::size_t>(i)].type == type) {
            subset.push_back(i);
          }
        }
        sub = &subset;
      }
    }
    if (nneigh::orthoFullCsr(cloud, sub, cutoff, offsets, cols, false)) {
      return;
    }
  }
  Cloud work = cloud;
  int typ = type;
  if (type <= 0) {
    typ = work.nop > 0 && work.pts[0].type > 0 ? work.pts[0].type : 1;
    bool mixed = work.nop > 0 && work.pts[0].type <= 0;
    for (int i = 1; i < work.nop && !mixed; ++i) {
      mixed = work.pts[static_cast<std::size_t>(i)].type != work.pts[0].type;
    }
    if (mixed) {
      typ = 1;
    }
    for (auto &point : work.pts) {
      point.type = typ;
    }
  }
  const auto rows =
      graph == "mutual"
          ? pairs_within(
                work,
                nneigh::kNearestNeighbourList(work, 4, cutoff + 1.5, typ, true),
                cutoff + 1.5)
          : nneigh::neighListO(cutoff, work, typ);
  auto idx = nneigh::neighbourListByIndex(work, rows);
  const int n = work.nop;
  idx.resize(static_cast<std::size_t>(std::max(n, 0)));
  offsets.assign(static_cast<std::size_t>(n + 1), 0);
  cols.clear();
  for (int i = 0; i < n; ++i) {
    for (int id : idx[static_cast<std::size_t>(i)]) {
      if (id != i) {
        cols.push_back(id);
      }
    }
    offsets[static_cast<std::size_t>(i + 1)] = static_cast<int>(cols.size());
  }
}

} // namespace

int seams_frame_chordless(seams_frame *frame, double cutoff, int type,
                          const char *graph, int size, int *rings,
                          int rings_len, int *n_rings, int *per_atom) {
  clear_error();
  if (frame == nullptr) {
    set_error("frame is null");
    return 1;
  }
  if (rings != nullptr && n_rings == nullptr) {
    set_error("rings needs n_rings");
    return 1;
  }
  if (rings == nullptr && n_rings == nullptr && per_atom == nullptr) {
    set_error("rings, n_rings and per_atom are all null");
    return 1;
  }
  if (size < 3 || size > chordless::kMaxSize) {
    set_error("size must be from 3 to 12");
    return 1;
  }
  if (!(cutoff > 0.0) || !std::isfinite(cutoff)) {
    set_error("cutoff must be positive");
    return 1;
  }
  try {
    const std::string which =
        (graph == nullptr || graph[0] == '\0') ? "cutoff" : graph;
    if (which != "cutoff" && which != "mutual" && which != "knn") {
      throw std::invalid_argument("unknown chordless graph '" + which +
                                  "' (use cutoff or mutual)");
    }
    const std::string kind = which == "knn" ? "mutual" : which;
    const bool selected = drops_atoms(frame);
    seams_frame sub;
    if (selected) {
      sub = oxygen_subframe(frame);
    }
    const Cloud &work = selected ? sub.cloud : frame->cloud;
    std::vector<int> offsets;
    std::vector<int> cols;
    chordless_graph(work, cutoff, type, kind, offsets, cols);
    std::vector<int> found;
    std::vector<int> local(static_cast<std::size_t>(std::max(work.nop, 0)), 0);
    const std::size_t count = chordless::cycles(
        offsets, cols, size, rings != nullptr ? &found : nullptr,
        per_atom != nullptr ? local.data() : nullptr);
    if (selected) {
      // oxygen_index is ascending, so the mapped rows stay canonical and
      // sorted.
      for (int &vertex : found) {
        vertex = frame->oxygen_index[static_cast<std::size_t>(vertex)];
      }
    }
    if (per_atom != nullptr) {
      const int n = frame->cloud.nop;
      std::fill(per_atom, per_atom + std::max(n, 0), 0);
      for (std::size_t k = 0; k < local.size(); ++k) {
        const int atom =
            selected ? frame->oxygen_index[k] : static_cast<int>(k);
        per_atom[atom] = local[k];
      }
    }
    if (n_rings != nullptr) {
      *n_rings = static_cast<int>(count);
    }
    if (rings != nullptr) {
      if (rings_len < 0 ||
          static_cast<std::size_t>(rings_len) < found.size()) {
        set_error("rings buffer is short");
        return 1;
      }
      std::copy(found.begin(), found.end(), rings);
    }
    return 0;
  } catch (...) {
    remember_exception();
    return 1;
  }
}

int seams_frame_neighbours(seams_frame *frame, double cutoff, int type,
                            const char *graph) {
  const seams::FairWidth fair(
      false, stays(frame, type, [&](const seams::solo::Atoms &atoms) {
        return cutoff_graph(graph, true) ? seams::solo::cutoffList(atoms, cutoff)
                                         : seams::solo::nearest(atoms, 4);
      }));
  clear_error();
  if (frame == nullptr || !(cutoff > 0.0) || !std::isfinite(cutoff)) {
    set_error("neighbours need a frame and a finite positive cutoff");
    return 1;
  }
  try {
    if (drops_atoms(frame)) {
      seams_frame sub = oxygen_subframe(frame);
      const int rc = seams_frame_neighbours(&sub, cutoff, type, graph);
      if (rc == 0) {
        frame->neighbour_pairs = sub.neighbour_pairs;
      }
      return rc;
    }
    const int typ = resolve_type(frame->cloud, type);
    const std::string which = graph == nullptr ? "cutoff" : graph;
    auto rows = bond_list(frame->cloud, cutoff, typ, which, 4);
    // Each row begins with the molecule itself. The pairs are the rest.
    int pairs = 0;
    for (const auto &row : rows) {
      if (!row.empty()) {
        pairs += static_cast<int>(row.size()) - 1;
      }
    }
    frame->neighbour_pairs = pairs;
    return rows.size() == static_cast<std::size_t>(std::max(frame->cloud.nop, 0))
               ? 0
               : 1;
  } catch (...) {
    remember_exception();
    return 1;
  }
}

int seams_frame_neighbour_pairs(const seams_frame *frame) {
  return frame == nullptr ? -1 : frame->neighbour_pairs;
}

int seams_frame_hbond_edges(seams_frame *frame, double cutoff, int oxygen_type,
                            int hydrogen_type, double dist_cutoff, double angle_cutoff,
                            int fields, uint32_t *donor, uint32_t *acceptor,
                            uint32_t *hydrogen, double *d_DA, double *angle, int cap,
                            int *n_out) {
  clear_error();
  if (frame == nullptr || n_out == nullptr) {
    set_error("hbond edges need a frame and output length");
    return 1;
  }
  if (!(cutoff > 0.0) || !(dist_cutoff > 0.0) || !(angle_cutoff > 0.0) ||
      !std::isfinite(cutoff) || !std::isfinite(dist_cutoff) || !std::isfinite(angle_cutoff)) {
    set_error("cutoffs must be finite and positive");
    return 1;
  }
  if (hydrogen_type <= 0) {
    set_error("hydrogen type must be positive");
    return 1;
  }
  constexpr int with_h_mask = 1;
  constexpr int with_geom_mask = 2;
  if ((fields & ~(with_h_mask | with_geom_mask)) != 0) {
    set_error("unknown hbond edge fields");
    return 1;
  }
  const bool with_h = (fields & with_h_mask) != 0;
  const bool with_geometry = (fields & with_geom_mask) != 0;
  try {
    const auto rows = hbond_edges_lang(frame->cloud, cutoff, oxygen_type, hydrogen_type,
                                       dist_cutoff, angle_cutoff, with_h, with_geometry);
    *n_out = static_cast<int>(rows.size());
    if (donor == nullptr && acceptor == nullptr && hydrogen == nullptr && d_DA == nullptr &&
        angle == nullptr) {
      return 0;
    }
    if (cap < *n_out) {
      set_error("hbond edge buffers are short");
      return 1;
    }
    for (int i = 0; i < *n_out; ++i) {
      if (donor != nullptr) {
        donor[i] = rows[static_cast<std::size_t>(i)].donor;
      }
      if (acceptor != nullptr) {
        acceptor[i] = rows[static_cast<std::size_t>(i)].acceptor;
      }
      if (hydrogen != nullptr) {
        hydrogen[i] = rows[static_cast<std::size_t>(i)].hydrogen;
      }
      if (d_DA != nullptr) {
        d_DA[i] = rows[static_cast<std::size_t>(i)].d_DA;
      }
      if (angle != nullptr) {
        angle[i] = rows[static_cast<std::size_t>(i)].angle;
      }
    }
    return 0;
  } catch (...) {
    remember_exception();
    return 1;
  }
}

int seams_frame_directed_hbonds(seams_frame *frame, double pair_cutoff, double dist_cutoff,
                                double angle_cutoff, const int *donor_types, int n_donor_types,
                                const int *acceptor_types, int n_acceptor_types, int hydrogen_type,
                                int exclude_same_mol, uint32_t *donor, uint32_t *hydrogen,
                                uint32_t *acceptor, double *d_AH, double *d_DA, double *angle,
                                int cap, int *n_out) {
  clear_error();
  if (frame == nullptr || n_out == nullptr) {
    set_error("directed hbonds need a frame and output length");
    return 1;
  }
  if ((n_donor_types > 0 && donor_types == nullptr) ||
      (n_acceptor_types > 0 && acceptor_types == nullptr)) {
    set_error("type set is null");
    return 1;
  }
  if (n_donor_types < 0 || n_acceptor_types < 0) {
    set_error("type count must be zero or positive");
    return 1;
  }
  if (!(pair_cutoff > 0.0) || !(dist_cutoff > 0.0) || !(angle_cutoff > 0.0) ||
      !std::isfinite(pair_cutoff) || !std::isfinite(dist_cutoff) || !std::isfinite(angle_cutoff)) {
    set_error("cutoffs must be finite and positive");
    return 1;
  }
  if (hydrogen_type <= 0) {
    set_error("hydrogen type must be positive");
    return 1;
  }
  if (exclude_same_mol != 0 && exclude_same_mol != 1) {
    set_error("exclude_same_mol is 0 or 1");
    return 1;
  }
  try {
    std::vector<int> donors;
    std::vector<int> acceptors;
    if (n_donor_types > 0) {
      donors.assign(donor_types, donor_types + n_donor_types);
    }
    if (n_acceptor_types > 0) {
      acceptors.assign(acceptor_types, acceptor_types + n_acceptor_types);
    }
    for (const int typ : donors) {
      if (typ == hydrogen_type) {
        set_error("hydrogen type is distinct from the donor types");
        return 1;
      }
    }
    for (const int typ : acceptors) {
      if (typ == hydrogen_type) {
        set_error("hydrogen type is distinct from the acceptor types");
        return 1;
      }
    }
    const auto rows = bond::directedHydrogenBonds(
        frame->cloud, pair_cutoff, dist_cutoff, angle_cutoff, donors, acceptors, hydrogen_type,
        exclude_same_mol != 0);
    *n_out = static_cast<int>(rows.size());
    if (donor == nullptr && hydrogen == nullptr && acceptor == nullptr && d_AH == nullptr &&
        d_DA == nullptr && angle == nullptr) {
      return 0;
    }
    if (cap < *n_out) {
      set_error("directed hbond buffers are short");
      return 1;
    }
    for (int i = 0; i < *n_out; ++i) {
      const auto &row = rows[static_cast<std::size_t>(i)];
      if (donor != nullptr) {
        donor[i] = static_cast<uint32_t>(row.donor);
      }
      if (hydrogen != nullptr) {
        hydrogen[i] = static_cast<uint32_t>(row.hydrogen);
      }
      if (acceptor != nullptr) {
        acceptor[i] = static_cast<uint32_t>(row.acceptor);
      }
      if (d_AH != nullptr) {
        d_AH[i] = row.d_AH;
      }
      if (d_DA != nullptr) {
        d_DA[i] = row.d_DA;
      }
      if (angle != nullptr) {
        angle[i] = row.angle;
      }
    }
    return 0;
  } catch (...) {
    remember_exception();
    return 1;
  }
}

int seams_frame_steinhardt(seams_frame *frame, double cutoff, int type,
                           int order_l, double *ql, double *qlbar) {
  clear_error();
  if (frame == nullptr) {
    set_error("frame is null");
    return 1;
  }
  // Orthorhombic and restricted-triclinic frames use the cutoff shell,
  // the same neighbours OVITO's cutoff Steinhardt reads. Anything else
  // keeps the mutual four-nearest graph. seams_frame_steinhardt_graph
  // still honours an explicit graph.
  const char *which = "mutual";
  if (frame->cloud.box.size() == 3 || frame->cloud.box.size() >= 6) {
    which = "cutoff";
  }
  return seams_frame_steinhardt_graph(frame, cutoff, type, order_l, which, ql,
                                      qlbar);
}

int seams_frame_steinhardt_graph(seams_frame *frame, double cutoff, int type,
                                 int order_l, const char *graph, double *ql,
                                 double *qlbar) {
  // The call for the selected atoms alone always takes the average.
  const bool local = qlbar == nullptr && !drops_atoms(frame);
  const seams::FairWidth fair(
      false, stays(frame, type, [&](const seams::solo::Atoms &atoms) {
        return cutoff_graph(graph, false)
                   ? seams::solo::orderCutoff(atoms, cutoff, order_l, local)
                   : seams::solo::orderNearest(atoms, 4);
      }));
  clear_error();
  if (frame == nullptr) {
    set_error("frame is null");
    return 1;
  }
  if (!(cutoff > 0.0) || !std::isfinite(cutoff)) {
    set_error("cutoff must be finite and positive");
    return 1;
  }
  if (order_l != 3 && order_l != 4 && order_l != 6 && order_l != 8 &&
      order_l != 12) {
    set_error("Steinhardt degree must be 3, 4, 6, 8, or 12");
    return 1;
  }
  if (drops_atoms(frame)) {
    seams_frame sub = oxygen_subframe(frame);
    std::vector<double> subQl(static_cast<std::size_t>(std::max(sub.cloud.nop, 0)));
    std::vector<double> subBar(subQl.size());
    const int rc = seams_frame_steinhardt_graph(
        &sub, cutoff, type, order_l, graph, sub.cloud.nop > 0 ? subQl.data() : nullptr,
        sub.cloud.nop > 0 ? subBar.data() : nullptr);
    if (rc != 0) {
      return rc;
    }
    spread_values(frame, subQl, ql);
    spread_values(frame, subBar, qlbar);
    keep_order(frame, sub);
    return 0;
  }
  try {
    const int typ = resolve_type(frame->cloud, type);
    const std::string which =
        (graph == nullptr || graph[0] == '\0') ? "mutual" : graph;
    // A null qlbar skips the Lechner-Dellago pass. Cutoff reads the
    // shared CSR. Mutual uses the packed four-nearest kernel, and a box
    // that kernel cannot take falls back to the explicit neighbour rows.
    const bool average = qlbar != nullptr;
    chill::SteinhardtQl result;
    if (which == "cutoff") {
      result = chill::steinhardtQlCutoff(frame->cloud, cutoff, order_l, typ, average);
    } else if (which == "mutual" || which == "knn" || which == "knn-mutual") {
      auto nList = bond_list(frame->cloud, cutoff, typ, "mutual", 4);
      result = chill::steinhardtQl(frame->cloud, nList, order_l);
    } else {
      throw std::invalid_argument("steinhardt graph is cutoff or mutual");
    }
    const int n = frame->cloud.nop;
    frame->ql = result.ql;
    frame->qlbar = result.qlBar;
    if (ql != nullptr && n > 0) {
      std::memcpy(ql, frame->ql.data(),
                  static_cast<std::size_t>(n) * sizeof(double));
    }
    if (qlbar != nullptr && n > 0) {
      std::memcpy(qlbar, frame->qlbar.data(),
                  static_cast<std::size_t>(n) * sizeof(double));
    }
    return 0;
  } catch (...) {
    remember_exception();
    return 1;
  }
}

int seams_frame_wl(seams_frame *frame, double cutoff, int type, int order_l,
                   double *wl) {
  const seams::FairWidth fair(
      false, stays(frame, type, [&](const seams::solo::Atoms &atoms) {
        return seams::solo::orderCutoff(atoms, cutoff, order_l, false);
      }));
  clear_error();
  if (frame == nullptr || wl == nullptr) {
    set_error("wl needs a frame");
    return 1;
  }
  if (order_l != 4 && order_l != 6) {
    set_error("wl is defined here for l = 4 and l = 6");
    return 1;
  }
  try {
    if (drops_atoms(frame)) {
      seams_frame sub = oxygen_subframe(frame);
      std::vector<double> picked(static_cast<std::size_t>(sub.cloud.nop));
      const int rc = seams_frame_wl(&sub, cutoff, type, order_l, picked.data());
      if (rc == 0) {
        spread_values(frame, picked, wl);
      }
      return rc;
    }
    const int typ = resolve_type(frame->cloud, type);
    if (!(frame->cloud.box.size() == 3 || frame->cloud.box.size() >= 6)) {
      set_error("wl needs an orthorhombic or restricted triclinic frame");
      return 1;
    }
    const chill::SteinhardtQl result =
        chill::steinhardtQlCutoff(frame->cloud, cutoff, order_l, typ, false, true);
    if (result.wl.size() != static_cast<std::size_t>(std::max(frame->cloud.nop, 0))) {
      set_error("wl was not computed");
      return 1;
    }
    const int n = frame->cloud.nop;
    if (n > 0) {
      std::memcpy(wl, result.wl.data(), static_cast<std::size_t>(n) * sizeof(double));
    }
    return 0;
  } catch (...) {
    remember_exception();
    return 1;
  }
}

int seams_frame_q4_q6(seams_frame *frame, double cutoff, int type, double *q4,
                      double *q6, double *q4bar, double *q6bar) {
  const seams::FairWidth fair(
      false, stays(frame, type, [&](const seams::solo::Atoms &atoms) {
        return seams::solo::orderCutoff(atoms, cutoff, 6,
                                        q4bar == nullptr && q6bar == nullptr);
      }));
  clear_error();
  if (frame == nullptr || q4 == nullptr || q6 == nullptr) {
    set_error("q4, q6 and a frame are required");
    return 1;
  }
  if (!(cutoff > 0.0) || !std::isfinite(cutoff)) {
    set_error("q4 and q6 need a finite positive cutoff");
    return 1;
  }
  try {
    if (drops_atoms(frame)) {
      return selected_q4_q6(
          frame, q4, q6, q4bar, q6bar,
          [&](seams_frame *sub, double *s4, double *s6, double *b4, double *b6) {
            return seams_frame_q4_q6(sub, cutoff, type, s4, s6, b4, b6);
          });
    }
    const int typ = resolve_type(frame->cloud, type);
    chill::SteinhardtQl a4;
    chill::SteinhardtQl a6;
    const bool bar4 = q4bar != nullptr;
    const bool bar6 = q6bar != nullptr;
    // The shared list is used when both degrees take the same average
    // flag. A mixed request keeps each cutoff call, so a local column
    // stays on the local kernel.
    if (!(bar4 == bar6 &&
          chill::steinhardtQ4Q6Cutoff(frame->cloud, cutoff, typ, bar4, a4, a6))) {
      a4 = chill::steinhardtQlCutoff(frame->cloud, cutoff, 4, typ, bar4);
      a6 = chill::steinhardtQlCutoff(frame->cloud, cutoff, 6, typ, bar6);
    }
    const int n = frame->cloud.nop;
    if (static_cast<int>(a4.ql.size()) != n || static_cast<int>(a6.ql.size()) != n) {
      set_error("q4 and q6 were not computed");
      return 1;
    }
    if (n > 0) {
      std::memcpy(q4, a4.ql.data(), static_cast<std::size_t>(n) * sizeof(double));
      std::memcpy(q6, a6.ql.data(), static_cast<std::size_t>(n) * sizeof(double));
      if (q4bar != nullptr) {
        std::memcpy(q4bar, a4.qlBar.data(), static_cast<std::size_t>(n) * sizeof(double));
      }
      if (q6bar != nullptr) {
        std::memcpy(q6bar, a6.qlBar.data(), static_cast<std::size_t>(n) * sizeof(double));
      }
    }
    frame->ql = a6.ql;
    frame->qlbar = q6bar != nullptr ? a6.qlBar : std::vector<double>(static_cast<std::size_t>(std::max(n, 0)), 0.0);
    return 0;
  } catch (...) {
    remember_exception();
    return 1;
  }
}

int seams_frame_tetrahedral(seams_frame *frame, const int *centres,
                            int n_centres, const int *partners,
                            int n_partners, int convention, double cutoff,
                            double *q) {
  clear_error();
  if (frame == nullptr || q == nullptr || n_centres < 0 || n_partners < 0 ||
      (centres == nullptr && n_centres != 0) ||
      (partners == nullptr && n_partners != 0) ||
      (convention != 0 && convention != 1)) {
    set_error("tetrahedral selection or convention is invalid");
    return 1;
  }
  try {
    std::vector<int> centreSelection;
    std::vector<int> partnerSelection;
    if (n_centres != 0) {
      centreSelection.assign(centres, centres + n_centres);
    }
    if (n_partners != 0) {
      partnerSelection.assign(partners, partners + n_partners);
    }
    const auto mode =
        convention == 0
            ? topoparam::TetrahedralNeighbours::NearestFour
            : topoparam::TetrahedralNeighbours::WithinCutoff;
    const auto values = topoparam::tetrahedralOrder(
        frame->cloud, centreSelection, partnerSelection, mode, cutoff);
    if (!values.empty()) {
      std::memcpy(q, values.data(), values.size() * sizeof(double));
    }
    return 0;
  } catch (...) {
    remember_exception();
    return 1;
  }
}

int seams_frame_lsi(seams_frame *frame, const int *centres, int n_centres,
                    const int *partners, int n_partners, double cutoff,
                    double *lsi) {
  clear_error();
  if (frame == nullptr || lsi == nullptr || n_centres < 0 ||
      n_partners < 0 || (centres == nullptr && n_centres != 0) ||
      (partners == nullptr && n_partners != 0)) {
    set_error("LSI selection is invalid");
    return 1;
  }
  try {
    std::vector<int> centreSelection;
    std::vector<int> partnerSelection;
    if (n_centres != 0) {
      centreSelection.assign(centres, centres + n_centres);
    }
    if (n_partners != 0) {
      partnerSelection.assign(partners, partners + n_partners);
    }
    const auto values = topoparam::localStructureIndex(
        frame->cloud, centreSelection, partnerSelection, cutoff);
    if (!values.empty()) {
      std::memcpy(lsi, values.data(), values.size() * sizeof(double));
    }
    return 0;
  } catch (...) {
    remember_exception();
    return 1;
  }
}

int seams_frame_q4_q6_chill(seams_frame *frame, double cutoff, int type,
                            double *q4, double *q6, double *q4bar,
                            double *q6bar, int *labels, int counts9[9]) {
  const seams::FairWidth fair(
      false, stays(frame, type, [&](const seams::solo::Atoms &atoms) {
        return seams::solo::orderChillCutoff(atoms, cutoff);
      }));
  clear_error();
  if (frame == nullptr || q4 == nullptr || q6 == nullptr) {
    set_error("q4, q6 and a frame are required");
    return 1;
  }
  if (!(cutoff > 0.0) || !std::isfinite(cutoff)) {
    set_error("q4, q6 and CHILL+ need a finite positive cutoff");
    return 1;
  }
  try {
    const int n = frame->cloud.nop;
    if (n <= 0) {
      frame->ql.clear();
      frame->qlbar.clear();
      frame->labels.clear();
      if (counts9 != nullptr) {
        std::memset(counts9, 0, 9 * sizeof(int));
      }
      return 0;
    }
    if (drops_atoms(frame)) {
      std::vector<int> picked(frame->oxygen_index.size());
      const int rc = selected_q4_q6(
          frame, q4, q6, q4bar, q6bar,
          [&](seams_frame *sub, double *s4, double *s6, double *b4, double *b6) {
            return seams_frame_q4_q6_chill(sub, cutoff, type, s4, s6, b4, b6,
                                           picked.data(), counts9);
          });
      if (rc == 0) {
        spread_labels(frame, picked, labels);
      }
      return rc;
    }
    const int typ = resolve_type(frame->cloud, type);
    std::vector<double> out4;
    std::vector<double> out6;
    std::vector<double> bar4;
    std::vector<double> bar6;
    if (!chill::q4q6ChillPlus(frame->cloud, cutoff, typ, out4, out6, bar4, bar6)) {
      set_error("fused q4 q6 CHILL+ is not available for this frame");
      return 1;
    }
    if (n > 0) {
      std::memcpy(q4, out4.data(), static_cast<std::size_t>(n) * sizeof(double));
      std::memcpy(q6, out6.data(), static_cast<std::size_t>(n) * sizeof(double));
      if (q4bar != nullptr) {
        std::memcpy(q4bar, bar4.data(), static_cast<std::size_t>(n) * sizeof(double));
      }
      if (q6bar != nullptr) {
        std::memcpy(q6bar, bar6.data(), static_cast<std::size_t>(n) * sizeof(double));
      }
    }
    frame->ql = std::move(out6);
    frame->qlbar = std::move(bar6);
    frame->labels.assign(static_cast<std::size_t>(std::max(n, 0)), 6);
    int counts[9] = {};
    for (int i = 0; i < n; ++i) {
      const auto &point = frame->cloud.pts[static_cast<std::size_t>(i)];
      int label = static_cast<int>(point.iceType);
      if (!keep_atom(point.type, type)) {
        label = static_cast<int>(molSys::atom_state_type::unclassified);
      }
      frame->labels[static_cast<std::size_t>(i)] = label;
      if (keep_atom(point.type, type)) counts[label] += 1;
    }
    if (labels != nullptr && n > 0) {
      std::memcpy(labels, frame->labels.data(),
                  static_cast<std::size_t>(n) * sizeof(int));
    }
    if (counts9 != nullptr) std::memcpy(counts9, counts, sizeof(counts));
    return 0;
  } catch (...) {
    remember_exception();
    return 1;
  }
}

int seams_frame_cages(seams_frame *frame, double cutoff, int type, int k,
                      const char *graph, int complete, int *per_atom,
                      int *n_hex, int *n_cubic, int *n_water, int *n_both) {
  const seams::FairWidth fair;
  clear_error();
  if (frame == nullptr) {
    set_error("frame is null");
    return 1;
  }
  if (!(cutoff > 0.0) || !std::isfinite(cutoff)) {
    set_error("cutoff must be finite and positive");
    return 1;
  }
  const std::string requested_graph = graph == nullptr ? "seeded" : graph;
  if (requested_graph != "cutoff" && requested_graph != "mutual" &&
      requested_graph != "knn" && requested_graph != "knn-mutual" &&
      requested_graph != "knn-union" && requested_graph != "union" &&
      requested_graph != "seeded") {
    set_error("unknown cage graph '" + requested_graph + "'");
    return 1;
  }
  if (k <= 0) {
    k = 4;
  }
  if (drops_atoms(frame)) {
    seams_frame sub = oxygen_subframe(frame);
    std::vector<int> subPer(static_cast<std::size_t>(std::max(sub.cloud.nop, 0)));
    int ih = 0;
    int ic = 0;
    int iw = 0;
    int ib = 0;
    const int rc = seams_frame_cages(
        &sub, cutoff, type, k, graph, complete,
        sub.cloud.nop > 0 ? subPer.data() : nullptr, &ih, &ic, &iw, &ib);
    if (rc != 0) {
      return rc;
    }
    const int n = frame->cloud.nop;
    frame->per_atom.assign(static_cast<std::size_t>(std::max(n, 0)), 0);
    for (std::size_t s = 0; s < frame->oxygen_index.size() && s < subPer.size();
         ++s) {
      const int index = frame->oxygen_index[s];
      if (index >= 0 && index < n) {
        frame->per_atom[static_cast<std::size_t>(index)] = subPer[s];
      }
    }
    if (per_atom != nullptr && n > 0) {
      std::memcpy(per_atom, frame->per_atom.data(),
                  static_cast<std::size_t>(n) * sizeof(int));
    }
    if (n_hex != nullptr) {
      *n_hex = ih;
    }
    if (n_cubic != nullptr) {
      *n_cubic = ic;
    }
    if (n_water != nullptr) {
      *n_water = iw;
    }
    if (n_both != nullptr) {
      *n_both = ib;
    }
    return 0;
  }
  try {
    const int n = frame->cloud.nop;
    const int typ = resolve_type(frame->cloud, type);
    const std::string which = graph == nullptr ? "seeded" : graph;
    std::vector<char> hc(static_cast<std::size_t>(std::max(n, 0)), 0);
    std::vector<char> ddc(static_cast<std::size_t>(std::max(n, 0)), 0);

    auto tally_flags = [&](const std::vector<char> &hc_flags,
                           const std::vector<char> &ddc_flags) {
      int ih = 0;
      int ic = 0;
      int water = 0;
      int both = 0;
      frame->per_atom.assign(static_cast<std::size_t>(n), 0);
      for (int i = 0; i < n; ++i) {
        const auto &point = frame->cloud.pts[static_cast<std::size_t>(i)];
        if (!keep_atom(point.type, type)) {
          continue;
        }
        const bool h = hc_flags[static_cast<std::size_t>(i)] != 0;
        const bool d = ddc_flags[static_cast<std::size_t>(i)] != 0;
        // Per-atom codes: 0 water, 1 hexagonal only, 2 double-diamond only,
        // 3 both. The four counters are disjoint and sum to the kept atoms.
        const int code = h && d ? 3 : h ? 1 : d ? 2 : 0;
        frame->per_atom[static_cast<std::size_t>(i)] = code;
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
      if (per_atom != nullptr && n > 0) {
        std::memcpy(per_atom, frame->per_atom.data(),
                    static_cast<std::size_t>(n) * sizeof(int));
      }
      if (n_hex != nullptr) {
        *n_hex = ih;
      }
      if (n_cubic != nullptr) {
        *n_cubic = ic;
      }
      if (n_water != nullptr) {
        *n_water = water;
      }
      if (n_both != nullptr) {
        *n_both = both;
      }
    };

    if (n == 0) {
      tally_flags(hc, ddc);
      return 0;
    }

    const double cand = cutoff + 1.5;
    if (which == "seeded") {
      // tum::cageCounts reads one graph and has no ring completion, so the
      // seeded assignment stays on the host whatever SEAMS_OFFLOAD says.
      // The same rule as the CLI (GEM-6).
      auto raw_graphs =
          nneigh::kNearestNeighbourPair(frame->cloud, k, cand, typ);
      std::pair<std::vector<std::vector<int>>, std::vector<std::vector<int>>>
          graphs{pairs_within(frame->cloud, raw_graphs.first, cand),
                 pairs_within(frame->cloud, raw_graphs.second, cand)};
      // The two nominations are often the same undirected graph. One ring
      // search and one cage affiliation then match the pair of searches.
      if (graphs.first == graphs.second) {
        auto idx = nneigh::neighbourListByIndex(frame->cloud, graphs.first);
        auto six = six_of(ring::contractibleRings(
            primitive::ringNetwork(idx, 6), frame->cloud));
        const auto once = ring::cageAffiliation(six, idx);
        const auto aff = ring::seededCageAffiliation(six, once, six, once, idx,
                                                     complete != 0);
        const int m = std::min(n, static_cast<int>(aff.hc.size()));
        for (int i = 0; i < m; ++i) {
          hc[static_cast<std::size_t>(i)] = aff.hc[static_cast<std::size_t>(i)];
          ddc[static_cast<std::size_t>(i)] = aff.ddc[static_cast<std::size_t>(i)];
        }
        tally_flags(hc, ddc);
        return 0;
      }
      auto idx_strict = nneigh::neighbourListByIndex(frame->cloud, graphs.first);
      auto idx_union = nneigh::neighbourListByIndex(frame->cloud, graphs.second);
      // The mutual and union lists are the same edges on a crystal whose
      // shell is exactly k neighbours. One ring search and one affiliation
      // then match the two-graph call, which is what the CLI does.
      const bool sameGraph = seams::provenEqual(seams::edgeSetOf(idx_strict),
                                                seams::edgeSetOf(idx_union));
      ring::SeededAtomLabels aff;
      if (sameGraph) {
        auto six = six_of(ring::contractibleRings(
            primitive::ringNetwork(idx_strict, 6), frame->cloud));
        const auto once = ring::cageAffiliation(six, idx_strict);
        aff = ring::seededCageAffiliation(six, once, six, once, idx_strict,
                                          complete != 0);
      } else {
        auto six_strict = six_of(ring::contractibleRings(
            primitive::ringNetwork(idx_strict, 6), frame->cloud));
        auto six_union = six_of(ring::contractibleRings(
            primitive::ringNetwork(idx_union, 6), frame->cloud));
        aff = ring::seededCageAffiliation(six_strict, idx_strict, six_union,
                                          idx_union, complete != 0);
      }
      const int m = std::min(n, static_cast<int>(aff.hc.size()));
      for (int i = 0; i < m; ++i) {
        hc[static_cast<std::size_t>(i)] = aff.hc[static_cast<std::size_t>(i)];
        ddc[static_cast<std::size_t>(i)] = aff.ddc[static_cast<std::size_t>(i)];
      }
      tally_flags(hc, ddc);
      return 0;
    }

    auto ids = bond_list(frame->cloud, cutoff, typ, which, k);
    auto idx = nneigh::neighbourListByIndex(frame->cloud, ids);
    if (tum::preferOffload()) {
      const auto counts = tum::cageCounts(idx);
      const int m = std::min(n, static_cast<int>(counts.atomHc.size()));
      for (int i = 0; i < m; ++i) {
        hc[static_cast<std::size_t>(i)] =
            counts.atomHc[static_cast<std::size_t>(i)] != 0;
        ddc[static_cast<std::size_t>(i)] =
            counts.atomDdc[static_cast<std::size_t>(i)] != 0;
      }
    } else {
      auto six = six_of(ring::contractibleRings(
          primitive::ringNetwork(idx, 6), frame->cloud));
      const auto aff = ring::cageAffiliation(six, idx);
      for (std::size_t r = 0; r < six.size(); ++r) {
        for (const int atom : six[r]) {
          hc[static_cast<std::size_t>(atom)] =
              hc[static_cast<std::size_t>(atom)] || aff.hc[r];
          ddc[static_cast<std::size_t>(atom)] =
              ddc[static_cast<std::size_t>(atom)] || aff.ddc[r];
        }
      }
    }
    tally_flags(hc, ddc);
    return 0;
  } catch (...) {
    remember_exception();
    return 1;
  }
}

namespace {

std::vector<std::vector<int>>
signature_vertex_lists(seams_frame *frame, double cutoff, int type,
                       const char *graph, const char *spec, const char *edge) {
  const int typ = resolve_type(frame->cloud, type);
  const std::string which =
      (graph == nullptr || graph[0] == '\0') ? "cutoff" : graph;
  std::vector<std::vector<int>> idx;
  if (which == "cutoff") {
    auto ids = nneigh::neighListLinkcell(cutoff, frame->cloud, typ);
    if (ids.empty()) {
      ids = nneigh::neighListO(cutoff, frame->cloud, typ);
    }
    idx = nneigh::neighbourListByIndex(frame->cloud, ids);
  } else {
    idx = index_graph(frame, cutoff, typ, which, 4);
  }
  const auto signature = cage::Signature::parse(spec);
  const int depth = std::max(signature.maxRingSize(), 3);
  const auto rings = ring::cageRings(primitive::ringNetwork(idx, depth),
                                     frame->cloud, cutoff);
  const auto window = cage::parseEdgeWindow(edge == nullptr ? "" : edge);
  std::vector<std::array<double, 3>> xyz;
  const std::vector<std::array<double, 3>> *xyzPtr = nullptr;
  const std::vector<double> *boxPtr = nullptr;
  if (window.enabled) {
    xyz.resize(static_cast<std::size_t>(frame->cloud.nop));
    for (int i = 0; i < frame->cloud.nop; ++i) {
      const auto &p = frame->cloud.pts[static_cast<std::size_t>(i)];
      xyz[static_cast<std::size_t>(i)] = {p.x, p.y, p.z};
    }
    xyzPtr = &xyz;
    boxPtr = &frame->cloud.box;
  }
  const auto foundOf = cage::findBySignatures(
      rings, idx, std::vector<cage::Signature>{signature}, {}, xyzPtr, boxPtr,
      window, &frame->cloud.boxLow, &frame->cloud.boxEdges);
  std::vector<std::vector<int>> lists;
  lists.reserve(foundOf.at(0).size());
  for (const auto &cage_i : foundOf.at(0)) {
    lists.push_back(cage_i.vertices);
  }
  return lists;
}

} // namespace

int seams_frame_signature(seams_frame *frame, double cutoff, int type,
                          const char *graph, const char *spec, int *n_cages,
                          int *n_atoms) {
  return seams_frame_signature_edge(frame, cutoff, type, graph, spec, nullptr,
                                    n_cages, n_atoms);
}

int seams_frame_signature_edge(seams_frame *frame, double cutoff, int type,
                               const char *graph, const char *spec,
                               const char *edge, int *n_cages, int *n_atoms) {
  const seams::FairWidth fair;
  clear_error();
  if (frame == nullptr || spec == nullptr || n_cages == nullptr ||
      n_atoms == nullptr) {
    set_error("signature needs a frame, a census, and count pointers");
    return 1;
  }
  try {
    const auto lists =
        signature_vertex_lists(frame, cutoff, type, graph, spec, edge);
    std::set<int> atoms;
    for (const auto &verts : lists) {
      atoms.insert(verts.begin(), verts.end());
    }
    *n_cages = static_cast<int>(lists.size());
    *n_atoms = static_cast<int>(atoms.size());
    return 0;
  } catch (...) {
    remember_exception();
    return 1;
  }
}

int seams_frame_signature_vertices(seams_frame *frame, double cutoff, int type,
                                   const char *graph, const char *spec,
                                   int cage_index, int *vertices, int cap,
                                   int *n_vertices) {
  return seams_frame_signature_vertices_edge(frame, cutoff, type, graph, spec, nullptr,
                                             cage_index, vertices, cap, n_vertices);
}

int seams_frame_signature_vertices_edge(seams_frame *frame, double cutoff, int type,
                                        const char *graph, const char *spec,
                                        const char *edge, int cage_index, int *vertices,
                                        int cap, int *n_vertices) {
  clear_error();
  if (frame == nullptr || spec == nullptr || n_vertices == nullptr) {
    set_error("signature vertices need a frame, a census, and a length");
    return 1;
  }
  try {
    const auto lists =
        signature_vertex_lists(frame, cutoff, type, graph, spec, edge);
    if (cage_index < 0 || cage_index >= static_cast<int>(lists.size())) {
      set_error("cage index is outside the signature match");
      return 1;
    }
    const auto &verts = lists[static_cast<std::size_t>(cage_index)];
    *n_vertices = static_cast<int>(verts.size());
    if (vertices != nullptr) {
      const int nwrite = std::min(cap, *n_vertices);
      for (int i = 0; i < nwrite; ++i) {
        vertices[i] = verts[static_cast<std::size_t>(i)];
      }
    }
    return 0;
  } catch (...) {
    remember_exception();
    return 1;
  }
}

namespace {

// A number of bins as an int, or one when no int holds it.
int bin_count(double bins) {
  return bins >= 1.0 && bins <= INT_MAX ? static_cast<int>(bins) : 1;
}

// The width of the bins of a monolayer RDF, 0.05 when none is given.
double rdf2d_width(double binwidth) { return binwidth > 0.0 ? binwidth : 0.05; }

} // namespace

int seams_frame_rdf_nbins(double rmax, int nbins) {
  return nbins > 0 ? nbins : bin_count(std::round(rmax / 0.1));
}

int seams_frame_rdf(const seams_frame *frame, double rmax, int nbins,
                    int type_i, int type_j, double *r, double *g, int *count,
                    double *volume) {
  const seams::FairWidth fair;
  clear_error();
  if (frame == nullptr || r == nullptr || g == nullptr || count == nullptr) {
    set_error("rdf needs a frame and r, g, count buffers");
    return 1;
  }
  if (nbins <= 0) {
    set_error("rdf needs a positive bin count");
    return 1;
  }
  try {
    const int bins = nbins;
    const int typ_i = resolve_type(frame->cloud, type_i);
    const int typ_j = type_j > 0 ? type_j : typ_i;
    const auto histogram =
        rdf::partialRdf(frame->cloud, typ_i, typ_j, rmax, bins);
    const int n = static_cast<int>(histogram.r.size());
    for (int i = 0; i < bins; ++i) {
      r[i] = 0.0;
      g[i] = 0.0;
      count[i] = 0;
    }
    for (int i = 0; i < n && i < bins; ++i) {
      r[i] = histogram.r[static_cast<std::size_t>(i)];
      g[i] = histogram.g[static_cast<std::size_t>(i)];
      count[i] = histogram.count[static_cast<std::size_t>(i)];
    }
    if (volume != nullptr) {
      *volume = histogram.volume;
    }
    return 0;
  } catch (...) {
    remember_exception();
    return 1;
  }
}

int seams_frame_rdf2d_nbin(double cutoff, double binwidth) {
  return bin_count(cutoff / rdf2d_width(binwidth));
}

int seams_frame_rdf2d(seams_frame *frame, double cutoff, double binwidth,
                      const char *output_dir, double *r, double *g) {
  const seams::FairWidth fair;
  clear_error();
  if (frame == nullptr || r == nullptr || g == nullptr) {
    set_error("rdf2d needs a frame and r, g buffers");
    return 1;
  }
  try {
    const int nbin = seams_frame_rdf2d_nbin(cutoff, binwidth);
    const double width = rdf2d_width(binwidth);
    if (output_dir != nullptr && output_dir[0] != '\0') {
      std::string dir(output_dir);
      if (dir.back() != '/') {
        dir.push_back('/');
      }
      std::vector<double> values;
      const int frame_no = frame->cloud.currentFrame > 0
                               ? frame->cloud.currentFrame
                               : 1;
      frame->cloud.currentFrame = frame_no;
      rdf2::rdf2Danalysis_AA(dir, values, frame->cloud, cutoff, width,
                             frame_no, frame_no);
      for (int i = 0; i < nbin; ++i) {
        r[i] = width * (static_cast<double>(i) + 0.5);
        g[i] = i < static_cast<int>(values.size()) ? values[static_cast<std::size_t>(i)]
                                                   : 0.0;
      }
      return 0;
    }
    auto histogram = rdf2::sampleRDF_AA(frame->cloud, cutoff, width, nbin);
    std::vector<double> values(static_cast<std::size_t>(nbin), 0.0);
    auto lengths = rdf2::getSystemLengths(frame->cloud);
    rdf2::normalizeRDF(frame->cloud.nop, values, histogram, width, nbin,
                       lengths, 1);
    for (int i = 0; i < nbin; ++i) {
      r[i] = width * (static_cast<double>(i) + 0.5);
      g[i] = values[static_cast<std::size_t>(i)];
    }
    return 0;
  } catch (...) {
    remember_exception();
    return 1;
  }
}

int seams_frame_prisms(seams_frame *frame, double cutoff, int type,
                       int max_depth, const char *output_dir,
                       seams_prism_row *rows, int *n_rows) {
  const seams::FairWidth fair;
  clear_error();
  if (frame == nullptr || max_depth < 3) {
    set_error("prisms need a frame and max_depth >= 3");
    return 1;
  }
  const int expect = max_depth - 2;
  if (rows == nullptr) {
    if (n_rows != nullptr) {
      *n_rows = expect;
    }
    return 0;
  }
  if (n_rows == nullptr || *n_rows < expect) {
    set_error("prism row buffer is short");
    return 1;
  }
  try {
    const int typ = resolve_type(frame->cloud, type);
    auto ids = bond_list(frame->cloud, cutoff, typ, "mutual", 4);
    auto idx = nneigh::neighbourListByIndex(frame->cloud, ids);
    const auto rings = primitive::ringNetwork(idx, max_depth);
    if (output_dir != nullptr && output_dir[0] != '\0') {
      std::string dir(output_dir);
      if (dir.back() != '/') {
        dir.push_back('/');
      }
      int atom_id = 0;
      const int frame_no =
          frame->cloud.currentFrame > 0 ? frame->cloud.currentFrame : 1;
      ring::prismAnalysis(dir, rings, idx, frame->cloud, max_depth, atom_id,
                          frame_no, frame_no, false);
    }
    for (int size = 3; size <= max_depth; ++size) {
      auto one = ring::getSingleRingSize(rings, size);
      seams_prism_row &row = rows[size - 3];
      row.size = size;
      row.perfect = 0;
      row.imperfect = 0;
      if (one.empty()) {
        continue;
      }
      std::vector<ring::strucType> ring_type(one.size());
      std::vector<double> rmsd(static_cast<std::size_t>(frame->cloud.nop), -1.0);
      int perfect = 0;
      int imperfect = 0;
      ring::findPrisms(one, ring_type, perfect, imperfect, idx, frame->cloud,
                       rmsd, false);
      row.perfect = perfect;
      row.imperfect = imperfect;
    }
    *n_rows = expect;
    return 0;
  } catch (...) {
    remember_exception();
    return 1;
  }
}

int seams_frame_monolayer(seams_frame *frame, double cutoff, int type,
                          int max_depth, double sheet_area,
                          const char *output_dir, int *counts, int counts_len) {
  const seams::FairWidth fair;
  clear_error();
  if (frame == nullptr || counts == nullptr || max_depth < 3 ||
      counts_len < max_depth + 1) {
    set_error("monolayer rings need a frame and a counts buffer");
    return 1;
  }
  try {
    const int typ = resolve_type(frame->cloud, type);
    std::vector<int> subset;
    subset.reserve(static_cast<std::size_t>(std::max(frame->cloud.nop, 0)));
    for (int i = 0; i < frame->cloud.nop; ++i) {
      if (frame->cloud.pts[static_cast<std::size_t>(i)].type == typ) {
        subset.push_back(i);
      }
    }
    std::vector<int> offsets;
    std::vector<int> cols;
    const std::vector<int> *sub =
        static_cast<int>(subset.size()) == frame->cloud.nop ? nullptr : &subset;
    // Depth 3 to 6 is the streamed coverage. The areas are summed while
    // the rings are counted, and the ring vectors are built only when the
    // caller asked for the data file and the census still fits.
    const bool streamed =
        max_depth <= 6 &&
        nneigh::orthoFullCsr(frame->cloud, sub, cutoff, offsets, cols, false);
    if (streamed) {
      const bool write_output = output_dir != nullptr && output_dir[0] != '\0';
      if (write_output && (!(sheet_area > 0.0) || !std::isfinite(sheet_area))) {
        throw std::invalid_argument(
            "monolayer needs a positive sheet area and a ring depth of at least three");
      }
      const auto sum =
          topoparam::primitiveRingCoverage(frame->cloud, offsets, cols, max_depth);
      const std::int64_t raw[4] = {sum.n3, sum.n4, sum.n5, sum.n6};
      bool fits = true;
      std::uint64_t total = 0;
      for (int size = 3; size <= max_depth; ++size) {
        const std::int64_t n = raw[size - 3];
        if (n < 0 || n > static_cast<std::int64_t>(INT_MAX)) {
          fits = false;
          break;
        }
        total += static_cast<std::uint64_t>(n);
      }
      if (!fits) {
        throw std::invalid_argument("ring count does not fit");
      }
      std::fill(counts, counts + counts_len, 0);
      for (int size = 3; size <= max_depth; ++size) {
        counts[size] = static_cast<int>(raw[size - 3]);
      }
      const bool store = total <= 50000000ull;
      if (write_output) {
        std::string dir(output_dir);
        if (dir.back() != '/') {
          dir.push_back('/');
        }
        const int frame_no =
            frame->cloud.currentFrame > 0 ? frame->cloud.currentFrame : 1;
        const int nsize = max_depth - 2;
        std::vector<int> nRingList(static_cast<std::size_t>(nsize));
        std::vector<double> covXY(static_cast<std::size_t>(nsize));
        std::vector<double> covXZ(static_cast<std::size_t>(nsize));
        std::vector<double> covYZ(static_cast<std::size_t>(nsize));
        for (int depth = 3; depth <= max_depth; ++depth) {
          const std::size_t slot = static_cast<std::size_t>(depth - 3);
          nRingList[slot] = counts[depth];
          covXY[slot] = sum.by_size[slot][0] / sheet_area * 100.0;
          covXZ[slot] = sum.by_size[slot][1] / sheet_area * 100.0;
          covYZ[slot] = sum.by_size[slot][2] / sheet_area * 100.0;
        }
        if (store) {
          auto ids = bond_list(frame->cloud, cutoff, typ, "cutoff", 4);
          auto idx = nneigh::neighbourListByIndex(frame->cloud, ids);
          auto rings = primitive::ringNetwork(idx, max_depth);
          std::fill(counts, counts + counts_len, 0);
          for (const auto &ring : rings) {
            const int size = static_cast<int>(ring.size());
            if (size >= 0 && size < counts_len) {
              counts[size] += 1;
            }
          }
          for (int size = 3; size <= max_depth; ++size) {
            nRingList[static_cast<std::size_t>(size - 3)] = counts[size];
          }
          sout::writeRingNum(dir, frame->cloud.currentFrame, nRingList, covXY, covXZ,
                             covYZ, max_depth, frame_no);
          std::vector<int> atomTypes(
              static_cast<std::size_t>(std::max(frame->cloud.nop, 0)), 1);
          ring::assignPolygonType(rings, atomTypes, nRingList);
          sout::writeLAMMPSdataAllRings(frame->cloud, idx, atomTypes, max_depth, dir);
        } else {
          sout::writeRingNum(dir, frame->cloud.currentFrame, nRingList, covXY, covXZ,
                             covYZ, max_depth, frame_no);
        }
      }
      return 0;
    }
    auto ids = bond_list(frame->cloud, cutoff, typ, "cutoff", 4);
    auto idx = nneigh::neighbourListByIndex(frame->cloud, ids);
    auto rings = primitive::ringNetwork(idx, max_depth);
    if (output_dir != nullptr && output_dir[0] != '\0') {
      std::string dir(output_dir);
      if (dir.back() != '/') {
        dir.push_back('/');
      }
      const int frame_no =
          frame->cloud.currentFrame > 0 ? frame->cloud.currentFrame : 1;
      ring::polygonRingAnalysis(dir, rings, idx, frame->cloud, max_depth,
                                sheet_area, frame_no);
    }
    std::fill(counts, counts + counts_len, 0);
    for (const auto &ring : rings) {
      counts[static_cast<int>(ring.size())] += 1;
    }
    return 0;
  } catch (...) {
    remember_exception();
    return 1;
  }
}

int seams_frame_symmetry(seams_frame *frame, double shell_rmsd, int *labels) {
  const seams::FairWidth fair;
  clear_error();
  if (frame == nullptr || labels == nullptr) {
    set_error("symmetry needs a frame and a label buffer");
    return 1;
  }
  const int n = frame->cloud.nop;
  if (n <= 0) {
    return 0;
  }
  std::vector<double> xyz(static_cast<std::size_t>(n) * 3);
  for (int i = 0; i < n; ++i) {
    const auto &point = frame->cloud.pts[static_cast<std::size_t>(i)];
    xyz[static_cast<std::size_t>(3 * i)] = point.x;
    xyz[static_cast<std::size_t>(3 * i + 1)] = point.y;
    xyz[static_cast<std::size_t>(3 * i + 2)] = point.z;
  }
  double lattice[9] = {1, 0, 0, 0, 1, 0, 0, 0, 1};
  const auto &box = frame->cloud.box;
  if (box.size() >= 3) {
    lattice[0] = box[0];
    lattice[4] = box[1];
    lattice[8] = box[2];
  }
  if (box.size() >= 6) {
    lattice[3] = box[3];
    lattice[6] = box[4];
    lattice[7] = box[5];
  }
  const int code =
      seams_symmetry_classify_tol(xyz.data(), n, lattice, shell_rmsd, labels);
  if (code != 0) {
    set_error("symmetry classify failed");
  }
  return code;
}

int seams_frames_jump_tau90(const seams_frame *first, const seams_frame *second,
                            double dt, int oxygen_type, int hydrogen_type,
                            double *tau) {
  clear_error();
  if (first == nullptr || second == nullptr || tau == nullptr) {
    set_error("jump tau needs two frames and an output");
    return 1;
  }
  *tau = topoparam::jumpRotorTau90(first->cloud, second->cloud, dt, oxygen_type,
                                   hydrogen_type);
  return 0;
}
