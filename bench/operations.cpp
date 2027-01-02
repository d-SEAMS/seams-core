// Copyright (c) d-SEAMS developers
// SPDX-License-Identifier: MIT
//
// One line for each analysis: its name, the time of a call in microseconds and
// a value of its result. Two builds of the library compare by the lines of
// this driver, run in turn. bench/operations.py does that.
//
//   seams_operations [--case NAME] [--millis M]

#include <bond.hpp>
#include <bop.hpp>
#include <brine_front.hpp>
#include <density.hpp>
#include <generic.hpp>
#include <interface_order.hpp>
#include <local_symmetry.hpp>
#include <neighbours.hpp>
#include <nucleation_pathway.hpp>
#include <order_parameter.hpp>
#include <phase.hpp>
#include <pore.hpp>
#include <radical_cells.hpp>
#include <rdf.hpp>
#include <rdf2d.hpp>
#include <science_front.hpp>
#include <site.hpp>
#include <smooth_cv.hpp>
#include <structure_desc.hpp>
#include <trajectory.hpp>
#include <voronoi_qlm.hpp>
#include <water_select.hpp>

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <functional>
#include <memory>
#include <numeric>
#include <string>
#include <tuple>
#include <vector>

namespace {

using Cloud = molSys::PointCloud<molSys::Point<double>, double>;

// A library without SOAP routes takes the angles always.
template <class... Route>
void soapFromAngles(void (*spectra)(const Cloud &, int, int, double, double, double *, Route...),
                    const Cloud &cloud, double *values) {
  spectra(cloud, 4, 6, 5.0, 0.5, values, static_cast<Route>(2)...);
}

constexpr int kOxygen = 1;
constexpr int kHydrogen = 2;
constexpr int kIon = 3;

// Uniform in [-1, 1), the same on every platform.
class Noise {
public:
  double operator()() {
    state_ = state_ * 6364136223846793005ULL + 1442695040888963407ULL;
    return static_cast<double>(state_ >> 11) * 0x1p-52 - 1.0;
  }

private:
  std::uint64_t state_ = 20261229;
};

struct Frames {
  Cloud oxygen;
  Cloud water; // oxygen and hydrogen
  Cloud brine; // oxygen with ions in one plane in eight
};

void add(Cloud &cloud, double x, double y, double z, int type, int molecule) {
  molSys::Point<double> p{};
  p.type = type;
  p.molID = molecule;
  p.atomID = cloud.nop + 1;
  p.x = x;
  p.y = y;
  p.z = z;
  p.inSlice = true;
  cloud.idIndexMap[p.atomID] = cloud.nop;
  cloud.pts.push_back(p);
  cloud.nop += 1;
}

// Cubic ice with every site displaced, in a straight or a sheared box.
Frames ice(int cells, bool tilt, double noise) {
  const double edge = 6.35;
  const double length = cells * edge;
  constexpr double kBasis[8][3] = {{0, 0, 0},          {0, 0.5, 0.5},      {0.5, 0, 0.5},
                                   {0.5, 0.5, 0},      {0.25, 0.25, 0.25}, {0.25, 0.75, 0.75},
                                   {0.75, 0.25, 0.75}, {0.75, 0.75, 0.25}};
  const double xy = tilt ? 0.20 * length : 0.0;
  const double xz = tilt ? 0.05 * length : 0.0;
  const double yz = tilt ? 0.12 * length : 0.0;
  Frames out;
  for (Cloud *cloud : {&out.oxygen, &out.water, &out.brine}) {
    cloud->currentFrame = 1;
    cloud->nop = 0;
    if (tilt) {
      cloud->box = {length + xy + xz, length + yz, length, xy, xz, yz};
    } else {
      cloud->box = {length, length, length};
    }
    cloud->boxLow = {0.0, 0.0, 0.0};
  }
  Noise draw;
  int molecule = 0;
  for (int i = 0; i < cells; ++i) {
    for (int j = 0; j < cells; ++j) {
      for (int k = 0; k < cells; ++k) {
        for (int b = 0; b < 8; ++b) {
          const double s0 = (i + kBasis[b][0]) / cells;
          const double s1 = (j + kBasis[b][1]) / cells;
          const double s2 = (k + kBasis[b][2]) / cells;
          const double x = length * s0 + xy * s1 + xz * s2 + noise * draw();
          const double y = length * s1 + yz * s2 + noise * draw();
          const double z = length * s2 + noise * draw();
          ++molecule;
          add(out.oxygen, x, y, z, kOxygen, molecule);
          add(out.water, x, y, z, kOxygen, molecule);
          add(out.brine, x, y, z, (i == 0 && b % 4 == 0) ? kIon : kOxygen, molecule);
          const double sign = b < 4 ? 1.0 : -1.0;
          const double h = sign * 0.97 / std::sqrt(3.0);
          add(out.water, x + h, y + h, z + h, kHydrogen, molecule);
          add(out.water, x + h, y - h, z - h, kHydrogen, molecule);
        }
      }
    }
  }
  return out;
}

// Body-centred cubic iron, 250 atoms with a thermal displacement.
Cloud ironCrystal() {
  constexpr int cells = 5;
  constexpr double edge = 2.8665;
  Cloud out;
  out.currentFrame = 1;
  out.nop = 0;
  out.box = {cells * edge, cells * edge, cells * edge};
  out.boxLow = {0.0, 0.0, 0.0};
  Noise draw;
  for (int k = 0; k < 2 * cells * cells * cells; ++k) {
    const double half = 0.5 * (k % 2);
    const int cell = k / 2;
    add(out, edge * (cell % cells + half) + 0.03 * draw(),
        edge * (cell / cells % cells + half) + 0.03 * draw(),
        edge * (cell / (cells * cells) + half) + 0.03 * draw(), 1, k + 1);
  }
  return out;
}

double total(const std::vector<double> &values) {
  double sum = 0.0;
  for (const double v : values) {
    sum += std::isfinite(v) ? v : 0.0;
  }
  return sum;
}

double count(const std::vector<std::vector<int>> &rows) {
  double sum = 0.0;
  for (const auto &row : rows) {
    sum += static_cast<double>(row.size());
  }
  return sum;
}

std::vector<double> packed(const Cloud &cloud) {
  std::vector<double> xyz;
  for (const auto &p : cloud.pts) {
    xyz.insert(xyz.end(), {p.x, p.y, p.z});
  }
  return xyz;
}

struct Case {
  std::string name;
  std::function<double()> run;
};

void addFrame(std::vector<Case> &cases, const std::string &tag, const Frames &f) {
  const Cloud &o = f.oxygen;
  const Cloud &w = f.water;
  const Cloud &b = f.brine;
  // Bond order and template rows hold atom IDs. The bond score
  // reads cloud indices in a CSR with no self entry.
  const auto rows =
      std::make_shared<std::vector<std::vector<int>>>(nneigh::neighListO(3.5, o, kOxygen));
  auto offsets = std::make_shared<std::vector<int>>(1, 0);
  auto cols = std::make_shared<std::vector<int>>();
  for (const auto &row : *rows) {
    for (std::size_t j = 1; j < row.size(); ++j) {
      cols->push_back(o.idIndexMap.at(row[j]));
    }
    offsets->push_back(static_cast<int>(cols->size()));
  }
  std::vector<int> all(static_cast<std::size_t>(o.nop));
  std::iota(all.begin(), all.end(), 0);
  std::vector<int> ions;
  std::vector<int> waters;
  for (int i = 0; i < b.nop; ++i) {
    (b.pts[static_cast<std::size_t>(i)].type == kIon ? ions : waters).push_back(i);
  }
  std::vector<bool> solid(static_cast<std::size_t>(b.nop));
  for (std::size_t i = 0; i < solid.size(); ++i) {
    solid[i] = b.pts[i].x > 0.5 * b.box[0];
  }
  const auto put = [&](const std::string &name, std::function<double()> run) {
    cases.push_back({name + "/" + tag, std::move(run)});
  };

  // Geometry.
  put("minimum image, all pairs", [&o] {
    const auto box = gen::makeFracBox(o);
    double sum = 0.0;
    for (int i = 0; i < 64; ++i) {
      for (int j = 0; j < o.nop; ++j) {
        sum += gen::periodicDistSq(box, o, i, j);
      }
    }
    return sum;
  });
  put("neighbour list, cutoff", [&o] { return count(nneigh::neighListO(3.5, o, kOxygen)); });
  put("neighbour list, four nearest",
      [&o] { return count(nneigh::kNearestNeighbourList(o, 4, 6.0, kOxygen)); });
  put("nearest unlike site", [&b] {
    double sum = 0.0;
    for (const auto &[i, j, r] : nneigh::nearestUnlike(b, kOxygen, kIon)) {
      sum += r;
    }
    return sum;
  });
  put("shell separation", [&o] {
    const auto gap = nneigh::shellSeparation(o, 4, kOxygen);
    return gap.first + gap.second;
  });
  put("Voronoi cells", [&o] { return total(chill::voronoiPacked(o, 6.0).volumes); });
  put("Voronoi facet weights",
      [&o] { return static_cast<double>(chill::voronoiFacetWeights(o, 6.0).size()); });
  put("radical cells", [&b, n = static_cast<std::size_t>(b.nop)] {
    std::vector<double> radii(n, 1.4);
    for (std::size_t i = 0; i < n; ++i) {
      radii[i] = b.pts[i].type == kIon ? 1.0 : 1.4;
    }
    return total(chill::radicalCells(b, radii).volumes);
  });
  put("Voronoi features", [&o] {
    double sum = 0.0;
    for (const auto &row : chill::voronoiFeatures(o, 6.0)) {
      sum += total(row);
    }
    return sum;
  });

  // Bond order.
  for (const int l : {3, 4, 6, 8}) {
    put("Steinhardt q" + std::to_string(l),
        [&o, rows, l] { return total(chill::steinhardtQl(o, *rows, l).ql); });
  }
  put("Steinhardt q6 on Voronoi cells",
      [&o, cells = std::make_shared<std::vector<chill::VoronoiWeights>>(chill::voronoiFacetWeights(
               o, 6.0))] { return total(chill::steinhardtQlVoronoi(o, *cells, 6).ql); });
  put("CHILL", [o = Cloud(o), rows]() mutable {
    chill::getCorrel(o, *rows);
    chill::getIceTypeNoPrint(o, *rows);
    double ice = 0.0;
    for (const auto &p : o.pts) {
      ice += static_cast<double>(p.iceType);
    }
    return ice;
  });
  put("CHILL+", [o = Cloud(o), rows]() mutable {
    chill::getCorrelPlus(o, *rows);
    chill::getIceTypePlusNoPrint(o, *rows);
    double ice = 0.0;
    for (const auto &p : o.pts) {
      ice += static_cast<double>(p.iceType);
    }
    return ice;
  });
  put("averaged q6 (getq6)",
      [o = Cloud(o), rows]() mutable { return total(chill::getq6(o, *rows)); });
  put("q6 bond score",
      [&o, offsets, cols] { return total(nucleation::q6DotScore(o, *offsets, *cols)); });
  put("interface labels", [&o] {
    return static_cast<double>(iface::studyCloud(o, science::kCutoffA, 1.0, false).nDisagree);
  });
  put("nucleus atom labels", [&o] {
    double members = 0.0;
    for (const auto &atom : science::labelAtoms(o)) {
      members += atom.inExtended;
    }
    return members;
  });
  put("nucleus frame", [o = Cloud(o)]() mutable {
    const auto rec = nucleation::analyzeFrame(o, science::kCutoffA, 6, kOxygen,
                                               nucleation::kQ6BarIceCut, 1);
    return static_cast<double>(rec.nChillExt);
  });

  // Descriptors.
  put("SOAP n4 l6", [&o] {
    std::vector<double> values(chill::packedSoapWidth(4, 6) * static_cast<std::size_t>(o.nop));
    chill::writePackedSoap(o, 4, 6, 5.0, 0.5, values.data());
    return total(values);
  });
  put("SOAP n4 l6, angle route", [&o] {
    std::vector<double> values(chill::packedSoapWidth(4, 6) * static_cast<std::size_t>(o.nop));
    soapFromAngles(&chill::writePackedSoap, o, values.data());
    return total(values);
  });
  put("template match", [&o, rows] {
    double sum = 0.0;
    for (const auto &hit : chill::classifyTemplates(o, *rows, 12)) {
      sum += static_cast<double>(hit.kind);
    }
    return sum;
  });
  put("ice shell match", [&o] {
    std::vector<int> kind;
    symm::classifyIceCloud(o, kind);
    return static_cast<double>(std::accumulate(kind.begin(), kind.end(), 0));
  });

  // Order parameters.
  put("tetrahedral order, four nearest", [&o, all] {
    return total(topoparam::tetrahedralOrder(o, all, all,
                                             topoparam::TetrahedralNeighbours::NearestFour, 0.0));
  });
  put("local structure index",
      [&o, all] { return total(topoparam::localStructureIndex(o, all, all, 3.7)); });
  put("F4 order", [&w] {
    static thread_local const Cloud *seen = nullptr;
    static thread_local std::vector<std::vector<int>> list;
    if (seen != &w) {
      list = nneigh::neighListO(3.5, w, kOxygen);
      seen = &w;
    }
    return total(topoparam::rodgerF4(w, list, kOxygen, kHydrogen));
  });
  put("layer cubicity, no ice", [&o] { return topoparam::layerCubicity(o).phiC; });
  auto labelled = std::make_shared<Cloud>(o);
  for (std::size_t i = 0; i < labelled->pts.size(); ++i) {
    labelled->pts[i].iceType = i % 3 == 0   ? molSys::atom_state_type::cubic
                               : i % 5 != 0 ? molSys::atom_state_type::hexagonal
                                            : molSys::atom_state_type::water;
  }
  put("layer cubicity", [labelled] { return topoparam::layerCubicity(*labelled).phiC; });

  // Distributions.
  put("partial RDF", [&b] {
    const auto h = rdf::partialRdf(b, kOxygen, kIon, 9.0, 90);
    return total(h.g);
  });
  put("RDF histogram", [&o] {
    const auto h = rdf2::sampleRDF_AA(o, 9.0, 0.1, 90);
    return static_cast<double>(std::accumulate(h.begin(), h.end(), 0L));
  });
  put("local density", [&o] { return total(phase::localDensity(o, 6.0)); });
  put("density profile", [&o] { return total(site::densityZ(o, kOxygen, 64, 2).rho); });
  put("concentration profile", [&b, solid, waters, ions] {
    return static_cast<double>(site::concentrationProfile(b, solid, waters, ions, 32).bins.size());
  });
  put("brine pockets", [&b, solid, waters, ions] {
    const auto census = site::brinePockets(b, solid, waters, ions, 3.5);
    return static_cast<double>(census.reservoirWaters + census.nPockets);
  });

  // Sites and bonds.
  put("ion environment", [&b, solid, ions] {
    const auto env = site::ionEnvironment(b, solid, ions, kOxygen, 3.5);
    return total(env.iceFraction);
  });
  put("directed hydrogen bonds", [&w] {
    double sum = 0.0;
    for (const auto &edge :
         bond::directedHydrogenBonds(w, 3.5, 2.42, 30.0, {kOxygen}, {kOxygen}, kHydrogen)) {
      sum += edge.d_DA;
    }
    return sum;
  });
  put("pore profiles", [&b] {
    const auto p =
        pore::poreProfiles(b, kOxygen, 32, 36, 32, 0.0, 2, nullptr, nullptr, kIon, 0.0, nullptr);
    return total(p.radial.volume) + total(p.azimuthal.number_density);
  });
  put("host and guest", [&b] { return total(pore::hostGuest(b, kIon, kOxygen, 3.5).distance); });

  // Collective variables.
  for (const auto &[name, kind, arg] :
       {std::tuple{"ring count CV", smooth::Kind::RingCount, 6},
        std::tuple{"gyration CV", smooth::Kind::GyrationVolume, -1},
        std::tuple{"basal pair CV", smooth::Kind::HexBasalPairs, 0}}) {
    auto work =
        std::make_shared<smooth::Workspace>(smooth::makeSwitch(3.2, 0.0, 12, 24, 3.4, 3.8), 6);
    work->rebuild(o, all, 0.3);
    put(name, [&o, work, variable = kind, parameter = arg] {
      std::vector<double> grad(3 * static_cast<std::size_t>(o.nop));
      return work->value(o, variable, parameter, grad.data());
    });
  }

  // Trajectories.
  auto frames = std::make_shared<std::vector<double>>();
  auto vectors = std::make_shared<std::vector<double>>();
  constexpr std::size_t kFrames = 24;
  Noise draw;
  std::vector<double> xyz = packed(w);
  const std::size_t atoms = static_cast<std::size_t>(w.nop);
  for (std::size_t t = 0; t < kFrames; ++t) {
    for (double &x : xyz) {
      x += 0.3 * draw();
      vectors->push_back(draw());
    }
    frames->insert(frames->end(), xyz.begin(), xyz.end());
  }
  const auto cell = traj::BoxCell::fromCloud(w);
  auto box9 = std::make_shared<std::array<double, 9>>();
  cell.toBox9(box9->data());
  put("unwrap trajectory", [frames, box9, atoms] {
    std::vector<double> out(frames->size());
    traj::unwrapPositions(frames->data(), kFrames, atoms, box9->data(), 1, out.data());
    return total(out);
  });
  put("mean squared displacement", [frames, atoms] {
    const double axis[3] = {0.0, 0.6, 0.8};
    traj::MsdAccumulator msd(atoms, 0, 1, 0.5, axis);
    for (std::size_t t = 0; t < kFrames; ++t) {
      msd.push(frames->data() + 3 * atoms * t, atoms);
    }
    std::vector<double> lag, all3, axial, lateral;
    std::vector<std::size_t> origins;
    msd.curve(lag, all3, axial, lateral, origins);
    return total(all3) + 3.0 * total(axial) + 5.0 * total(lateral);
  });
  put("reorientation", [vectors, atoms] {
    traj::ReorientationAccumulator turn(atoms, 0, 1, 0.5);
    for (std::size_t t = 0; t < kFrames; ++t) {
      turn.push(vectors->data() + 3 * atoms * t, atoms);
    }
    std::vector<double> lag, c1, c2;
    std::vector<std::size_t> origins;
    turn.curve(lag, c1, c2, origins);
    return total(c1) + 3.0 * total(c2);
  });
  put("water orientation vectors", [&w] {
    traj::WaterVectorsResult out;
    traj::waterOrientationVectors(w, kOxygen, kHydrogen, out);
    return total(out.bisectorUnit);
  });
  put("dipole vectors", [&w] {
    traj::DipoleVectorsResult out;
    traj::moleculeDipoleVectors(w, nullptr, nullptr, out);
    return total(out.magnitudes);
  });
}

} // namespace

int main(int argc, char **argv) {
  const char *only = nullptr;
  double millis = 40.0;
  for (int i = 1; i + 1 < argc; i += 2) {
    if (std::strcmp(argv[i], "--case") == 0) {
      only = argv[i + 1];
    } else if (std::strcmp(argv[i], "--millis") == 0) {
      millis = std::atof(argv[i + 1]);
    }
  }
  const Frames straight = ice(6, false, 0.25);
  const Frames sheared = ice(6, true, 0.25);
  std::vector<Case> cases;
  addFrame(cases, "straight", straight);
  addFrame(cases, "sheared", sheared);
  cases.push_back({"Willard-Chandler surface/straight",
                   [&straight] { return iface::willardChandler(straight.oxygen).meanRadius; }});
  const Cloud iron = ironCrystal();
  // The water frames can have no sites with six neighbours. In iron
  // the first shell contains eight sites even with the displacement.
  std::vector<int> ironOffsets, ironCols;
  if (!nneigh::orthoFullCsr(iron, nullptr, 2.7, ironOffsets, ironCols)) {
    std::fprintf(stderr, "could not list the iron neighbours\n");
    return 1;
  }
  cases.push_back({"template match BCC/straight", [&iron, &ironOffsets, &ironCols] {
                     double bcc = 0.0;
                     for (const auto &hit : chill::classifyTemplates(iron, ironOffsets, ironCols, 8)) {
                       bcc += hit.kind == chill::CrystalKind::bcc;
                     }
                     return bcc;
                   }});
  const std::vector<int> atoms = [&iron] {
    std::vector<int> all(iron.pts.size());
    std::iota(all.begin(), all.end(), 0);
    return all;
  }();
  // Every atom has 88 neighbours, which selects the matrix products.
  auto metal =
      std::make_shared<smooth::Workspace>(smooth::makeSwitch(0.5, 5.0, 6, 0, 6.2, 6.35), 6);
  metal->rebuild(iron, atoms, 0.05);
  // The sums are kept until a weight changes, so each call takes two frames.
  Cloud moved = iron;
  moved.pts[0].x += 0.001;
  cases.push_back({"dense ring count/straight", [&iron, moved, metal] {
                     return metal->value(iron, smooth::Kind::RingCount, 6, nullptr) +
                            metal->value(moved, smooth::Kind::RingCount, 6, nullptr);
                   }});
  cases.push_back({"spherical harmonics from angles, l = 6/none", [] {
                     double sum = 0.0;
                     std::vector<std::complex<double>> y;
                     for (int k = 1; k <= 1000; ++k) {
                       sph::spheriHarmoInto(6, sph::radialCoord({0.1 * k, 1.0 - 0.01 * k, 0.3}), y);
                       sum += std::norm(y[3]);
                     }
                     return sum;
                   }});
  // The ring signal precedes the ice signal by three frames.
  std::vector<double> times(148), front(148), rings(148), frozen(148), sizes(148);
  Noise noise;
  for (std::size_t i = 0; i < times.size(); ++i) {
    const auto frame = static_cast<double>(i);
    times[i] = 0.05 * frame;
    front[i] = 57.0 - 0.04 * frame + 1.6 * noise();
    rings[i] = 0.25 + 0.003 * frame + 0.05 * noise();
    frozen[i] = rings[i < 3 ? 0 : i - 3];
    sizes[i] = std::round(500.0 * frozen[i]);
  }
  cases.push_back({"front velocity/none", [&times, &front] {
                     const auto fit = site::linearFit(times, front);
                     return fit.slope + fit.slopeStdErr;
                   }});
  cases.push_back({"front slope interval/none", [&times, &front] {
                     const auto ci = science::bootstrapSlope(times, front, 2000, 27011);
                     return ci.hi - ci.lo;
                   }});
  cases.push_back({"critical size/none", [&sizes] {
                     const auto estimate = science::criticalSize(sizes, 2000, 27011);
                     return estimate.nStar + estimate.sigma + (estimate.hi - estimate.lo);
                   }});
  cases.push_back({"ring lead/none", [&rings, &frozen] {
                     const auto lead = nucleation::ringLead(rings, frozen);
                     return lead.corrLag + lead.corr;
                   }});
  using Clock = std::chrono::steady_clock;
  for (const auto &item : cases) {
    if (only != nullptr && item.name.find(only) == std::string::npos) {
      continue;
    }
    double value = item.run();
    long calls = 0;
    const auto start = Clock::now();
    double spent = 0.0;
    do {
      value = item.run();
      ++calls;
      spent = std::chrono::duration<double, std::milli>(Clock::now() - start).count();
    } while (spent < millis);
    std::printf("%s\t%.6g\t%.17g\n", item.name.c_str(), 1e3 * spent / static_cast<double>(calls),
                value);
    std::fflush(stdout);
  }
  return 0;
}
