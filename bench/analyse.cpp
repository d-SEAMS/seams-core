// Copyright (c) d-SEAMS developers
/*
** Timed driver for bulk analyses, cutoff decisions, fits and smooth variables.
**
**   seams_bench [--cells N] [--traj PATH] [--frame N] [--type N]
**               [--cutoff R] [--case all|neigh|q3|q6|rings|ice|cutoff|horn|overlay|assignment|switch|switch13|steep|states]
**               [--warmup K] [--reps K]
**
** Default input is a periodic diamond (ice Ic) lattice, 8x8x8
** conventional cells, 4096 molecules, lattice constant 6.37 Angstrom,
** the same size as the SHA-256-verified input/traj/mW_cubic.lammpstrj
** fetched by input/fetch.py. Setup is outside
** the timed region. Each line is one full run of one analysis.
*/

#include <absOrientation.hpp>
#include <bop.hpp>
#include <cage.hpp>
#include <franzblau.hpp>
#include <interface_order.hpp>
#include <local_symmetry.hpp>
#include <mol_sys.hpp>
#include <neighbours.hpp>
#include <ring.hpp>
#include <seams_input.hpp>
#include <smooth_cv.hpp>
#include <topo_bulk.hpp>

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <numeric>
#include <string>
#include <utility>
#include <vector>

#ifdef SEAMS_HAS_OPENMP
#include <omp.h>
#endif

namespace {

using Cloud = molSys::PointCloud<molSys::Point<double>, double>;
using Clock = std::chrono::steady_clock;

void mix(std::uint64_t &h, std::uint64_t v) {
  h ^= v;
  h *= 0x100000001b3ULL;
}

void mixInt(std::uint64_t &h, int v) {
  mix(h, static_cast<std::uint64_t>(static_cast<std::uint32_t>(v)));
}

void mixDouble(std::uint64_t &h, double x) {
  std::uint64_t u = 0;
  std::memcpy(&u, &x, sizeof(u));
  mix(h, u);
}

std::uint64_t hashRows(const std::vector<std::vector<int>> &rows) {
  std::uint64_t h = 0xcbf29ce484222325ULL;
  mixInt(h, static_cast<int>(rows.size()));
  for (const auto &row : rows) {
    mixInt(h, static_cast<int>(row.size()));
    for (const int v : row) {
      mixInt(h, v);
    }
  }
  return h;
}

std::uint64_t hashDoubles(const std::vector<double> &xs) {
  std::uint64_t h = 0xcbf29ce484222325ULL;
  mixInt(h, static_cast<int>(xs.size()));
  for (const double x : xs) {
    mixDouble(h, x);
  }
  return h;
}

Cloud diamondIce(int cells) {
  // Conventional cubic diamond cell. Nearest neighbour is a*sqrt(3)/4.
  constexpr double a = 6.37;
  constexpr double basis[8][3] = {
      {0.00, 0.00, 0.00}, {0.50, 0.50, 0.00}, {0.50, 0.00, 0.50},
      {0.00, 0.50, 0.50}, {0.25, 0.25, 0.25}, {0.75, 0.75, 0.25},
      {0.75, 0.25, 0.75}, {0.25, 0.75, 0.75},
  };
  Cloud cloud;
  const double L = a * static_cast<double>(cells);
  cloud.box = {L, L, L};
  cloud.boxLow = {0.0, 0.0, 0.0};
  cloud.currentFrame = 1;
  const int n = cells * cells * cells * 8;
  cloud.pts.reserve(static_cast<std::size_t>(n));
  int id = 0;
  for (int ix = 0; ix < cells; ++ix) {
    for (int iy = 0; iy < cells; ++iy) {
      for (int iz = 0; iz < cells; ++iz) {
        for (const auto &b : basis) {
          molSys::Point<double> pt;
          pt.type = 1;
          pt.molID = id;
          pt.atomID = id;
          pt.x = (static_cast<double>(ix) + b[0]) * a;
          pt.y = (static_cast<double>(iy) + b[1]) * a;
          pt.z = (static_cast<double>(iz) + b[2]) * a;
          cloud.pts.push_back(pt);
          cloud.idIndexMap[id] = id;
          ++id;
        }
      }
    }
  }
  cloud.nop = id;
  return cloud;
}

struct Prepared {
  Cloud cloud;
  std::vector<std::vector<int>> byId;
  std::vector<std::vector<int>> byIndex;
  std::vector<std::vector<int>> rings;
  std::vector<std::vector<int>> six;
};

void buildNeighbours(Prepared &prep, double cutoff) {
  prep.byId = nneigh::neighListO(cutoff, prep.cloud, 1);
  prep.byIndex = nneigh::neighbourListByIndex(prep.cloud, prep.byId);
}

void buildRings(Prepared &prep) {
  prep.rings = primitive::ringNetwork(prep.byIndex, 6);
  prep.six = ring::getSingleRingSize(prep.rings, 6);
}

std::uint64_t runNeigh(const Cloud &cloud, double cutoff) {
  const auto rows = nneigh::neighListO(cutoff, cloud, 1);
  return hashRows(rows);
}

std::uint64_t runQl(const Prepared &prep, int orderL) {
  const auto ql = chill::steinhardtQl(prep.cloud, prep.byId, orderL);
  std::uint64_t h = 0xcbf29ce484222325ULL;
  mix(h, hashDoubles(ql.ql));
  mix(h, hashDoubles(ql.qlBar));
  return h;
}

std::uint64_t runRings(const Prepared &prep) {
  const auto rings = primitive::ringNetwork(prep.byIndex, 6);
  return hashRows(rings);
}

std::uint64_t runIce(const Prepared &prep) {
  std::vector<ring::strucType> ringType(prep.six.size(),
                                        ring::strucType::unclassified);
  std::vector<cage::Cage> cages;
  const auto index = ring::buildRingSearchIndex(prep.six, prep.cloud);
  const auto hc = ring::findHC(prep.six, ringType, prep.byIndex, cages, index);
  const auto ddc =
      ring::findDDC(prep.six, ringType, hc, cages, index);
  std::uint64_t h = 0xcbf29ce484222325ULL;
  mixInt(h, static_cast<int>(hc.size()));
  for (const int id : hc) {
    mixInt(h, id);
  }
  mixInt(h, static_cast<int>(ddc.size()));
  for (const int id : ddc) {
    mixInt(h, id);
  }
  mixInt(h, static_cast<int>(cages.size()));
  for (const auto &cage : cages) {
    mixInt(h, static_cast<int>(cage.type));
    for (const int ringId : cage.rings) {
      mixInt(h, ringId);
    }
  }
  for (const auto kind : ringType) {
    mixInt(h, static_cast<int>(kind));
  }
  return h;
}

double secondsSince(Clock::time_point t0) {
  return std::chrono::duration<double>(Clock::now() - t0).count();
}

template <typename Fn>
double timeCall(Fn &&fn, std::uint64_t &digest) {
  asm volatile("" ::: "memory");
  const auto t0 = Clock::now();
  digest = fn();
  asm volatile("" : "+m"(digest)::"memory");
  return secondsSince(t0);
}

void report(const char *name, int rep, double seconds, std::uint64_t digest) {
  std::printf("case %s rep %d seconds %.9f checksum %016llx\n", name, rep,
              seconds, static_cast<unsigned long long>(digest));
}

struct Options {
  int cells = 8;
  int frame = 1;
  int type = 1;
  int warmup = 1;
  int reps = 1;
  double cutoff = 3.5;
  std::string traj;
  std::string which = "all";
};

template <typename Fn>
void measure(const Options &opt, const char *name, Fn &&fn) {
  std::uint64_t digest = 0;
  for (int i = 0; i < opt.warmup; ++i) {
    digest = fn();
  }
  for (int rep = 0; rep < opt.reps; ++rep) {
    const double seconds = timeCall(fn, digest);
    report(name, rep, seconds, digest);
    std::fflush(stdout);
  }
}

// Two axial and four diagonal neighbours lie exactly on each open sphere.
int runCutoff(const Options &opt) {
  constexpr int n = 16;
  Cloud cloud;
  cloud.box = {3.0 * n, 4.0 * n, 5.0 * n};
  cloud.boxLow = {0.0, 0.0, 0.0};
  cloud.currentFrame = 1;
  cloud.nop = n * n * n;
  for (int id = 0; id < cloud.nop; ++id) {
    molSys::Point<double> p{};
    p.type = 1;
    p.atomID = p.molID = id;
    p.x = 3.0 * (id % n);
    p.y = 4.0 * (id / n % n);
    p.z = 5.0 * (id / (n * n));
    cloud.pts.push_back(p);
    cloud.idIndexMap[id] = id;
  }
  const auto rows = nneigh::neighListO(5.0, cloud, 1);
  if (rows.size() != cloud.pts.size()) {
    return 1;
  }
  for (int i = 0; i < cloud.nop; ++i) {
    const int x = i % n, y = i / n % n;
    const std::array<int, 4> expected = {
        i + (x == 0 ? n - 1 : -1), i + (x == n - 1 ? 1 - n : 1),
        i + n * (y == 0 ? n - 1 : -1), i + n * (y == n - 1 ? 1 - n : 1)};
    const auto &row = rows[static_cast<std::size_t>(i)];
    if (row.size() != 5 || row[0] != i ||
        !std::is_permutation(row.begin() + 1, row.end(), expected.begin())) {
      std::fprintf(stderr, "wrong open sphere at site %d\n", i);
      return 1;
    }
  }
  measure(opt, "cutoff", [&] { return runNeigh(cloud, 5.0); });
  return 0;
}

// The grid makes both the cyclic rotation and the large translation exact
// in binary64. Any change in RMSD with the origin comes from the fit.
struct FitInput {
  Eigen::MatrixXd reference, local, translated;
};

std::vector<FitInput> fitInputs(bool reflections) {
  std::vector<FitInput> inputs;
  for (auto kind : {symm::Kind::iceIh, symm::Kind::iceIc, symm::Kind::cage512}) {
    for (int k = 0; k < 4; ++k) {
      FitInput f;
      f.reference = symm::points(kind);
      for (Eigen::Index i = 0; i < f.reference.size(); ++i) {
        f.reference(i) = (std::round(f.reference(i) * 256) + static_cast<double>((i + k) % 5 - 2)) / 256;
      }
      f.local = f.reference;
      f.local.col(0) = f.reference.col(1);
      f.local.col(1) = f.reference.col(2);
      f.local.col(2) = f.reference.col(0);
      if (reflections && k % 2 == 1) {
        f.local.col(2) *= -1;
      }
      f.translated = f.local.rowwise() + Eigen::RowVector3d(0x1p42, -0x1p41, 0x1p40);
      inputs.push_back(std::move(f));
    }
  }
  return inputs;
}

// In the derivative of (1 - x^n) / (1 - x^m), both
// numerator and denominator contain (1 - x)^2. Cancel it symbolically
// and evaluate the remaining positive coefficients in long double.
long double switchDerivative(int n, int m, long double x) {
  if (m == 2 * n) {
    const long double p = std::pow(x, n);
    return -n * p / (x * (1 + p) * (1 + p));
  }
  long double numerator = 0, denominator = 1;
  for (int i = m - 2; i >= 0; --i) {
    const int coefficient = i < m - n ? n * (i + 1) : (m - n) * (m - 1 - i);
    numerator = x * numerator + coefficient;
    denominator = x * denominator + 1;
  }
  return -(numerator / denominator) * (std::pow(x, n - 1) / denominator);
}

int runFits(const Options &opt) {
  const bool known = opt.which == "horn";
  const bool overlay = opt.which == "overlay";
  const auto inputs = fitInputs(overlay);
  const auto *backend = overlay ? "kernel" : "kabsch";
  std::vector<double> quat, distances;
  auto fit = [&](const FitInput &f, const Eigen::MatrixXd &mobile, std::uint64_t &h) {
    double rms = 0.0;
    if (known) {
      double scale = 0.0;
      const int status = absor::hornAbsOrientation(f.reference, mobile, quat, rms, distances, scale);
      mixInt(h, status);
      mix(h, distances.size());
      if (status != 0) {
        std::exit(1);
      }
    } else {
      const auto hit = symm::best(mobile, backend);
      mixInt(h, static_cast<int>(hit.kind));
      mix(h, hit.permutation.size());
      if (hit.status != 0) {
        std::exit(1);
      }
      rms = hit.rmsd;
    }
    if (!std::isfinite(rms) || rms < 0) {
      std::exit(1);
    }
    return rms;
  };
  std::uint64_t digest = 0;
  double error = 0;
  for (const auto &f : inputs) {
    const double near = fit(f, f.local, digest);
    const double far = fit(f, f.translated, digest);
    error = std::max(error, known ? std::max(near, far) : std::abs(far - near));
  }
  const int batches = known ? 512 : overlay ? 32 : 4;
  std::printf("fits %zu %s %.17g\n", inputs.size() * static_cast<std::size_t>(batches),
              known ? "max_rmsd" : "max_translation_drift", error);
  auto batch = [&] {
    std::uint64_t h = 0xcbf29ce484222325ULL;
    for (int i = 0; i < batches; ++i) {
      for (const auto &f : inputs) {
        fit(f, i % 2 ? f.local : f.translated, h);
      }
    }
    return h;
  };
  measure(opt, opt.which.c_str(), batch);
  return 0;
}

bool parseInt(const char *text, int &out) {
  char *end = nullptr;
  const long v = std::strtol(text, &end, 10);
  if (end == text || *end != '\0') {
    return false;
  }
  out = static_cast<int>(v);
  return true;
}

bool parseDouble(const char *text, double &out) {
  char *end = nullptr;
  const double v = std::strtod(text, &end);
  if (end == text || *end != '\0') {
    return false;
  }
  out = v;
  return true;
}

void usage() {
  std::fprintf(stderr,
               "usage: seams_bench [--cells N] [--traj PATH] [--frame N]\n"
               "                   [--type N] [--cutoff R]\n"
               "                   [--case all|neigh|q3|q6|rings|ice|cutoff|census|horn|overlay|assignment|switch|switch13|steep|states]\n"
               "                   [--warmup K] [--reps K]\n");
}

} // namespace

int main(int argc, char **argv) {
  Options opt;
  for (int i = 1; i < argc; ++i) {
    const std::string arg = argv[i];
    auto need = [&](const char *flag) -> const char * {
      if (i + 1 >= argc) {
        std::fprintf(stderr, "missing value for %s\n", flag);
        std::exit(2);
      }
      return argv[++i];
    };
    if (arg == "--cells") {
      if (!parseInt(need("--cells"), opt.cells) || opt.cells < 1) {
        std::fprintf(stderr, "bad --cells\n");
        return 2;
      }
    } else if (arg == "--traj") {
      opt.traj = need("--traj");
    } else if (arg == "--frame") {
      if (!parseInt(need("--frame"), opt.frame) || opt.frame < 1) {
        std::fprintf(stderr, "bad --frame\n");
        return 2;
      }
    } else if (arg == "--type") {
      if (!parseInt(need("--type"), opt.type)) {
        std::fprintf(stderr, "bad --type\n");
        return 2;
      }
    } else if (arg == "--cutoff") {
      if (!parseDouble(need("--cutoff"), opt.cutoff) || !(opt.cutoff > 0.0)) {
        std::fprintf(stderr, "bad --cutoff\n");
        return 2;
      }
    } else if (arg == "--case") {
      opt.which = need("--case");
    } else if (arg == "--warmup") {
      if (!parseInt(need("--warmup"), opt.warmup) || opt.warmup < 0) {
        std::fprintf(stderr, "bad --warmup\n");
        return 2;
      }
    } else if (arg == "--reps") {
      if (!parseInt(need("--reps"), opt.reps) || opt.reps < 1) {
        std::fprintf(stderr, "bad --reps\n");
        return 2;
      }
    } else if (arg == "--help") {
      usage();
      return 0;
    } else {
      std::fprintf(stderr, "unknown argument %s\n", arg.c_str());
      usage();
      return 2;
    }
  }

#ifdef SEAMS_HAS_OPENMP
  omp_set_dynamic(0);
  if (const char *env = std::getenv("SEAMS_BENCH_THREADS")) {
    omp_set_num_threads(std::max(1, std::atoi(env)));
  }
#endif

  if (opt.which == "cutoff") {
    return runCutoff(opt);
  }
  if (opt.which == "horn" || opt.which == "overlay" || opt.which == "assignment") {
    return runFits(opt);
  }
  Cloud cloud;
  if (!opt.traj.empty()) {
    cloud = sinp::readLammpsTrjO(opt.traj, opt.frame, cloud, opt.type);
  } else {
    cloud = diamondIce(opt.cells);
  }
  if (cloud.nop <= 0) {
    std::fprintf(stderr, "empty configuration\n");
    return 1;
  }

  if (opt.which == "census") {
    measure(opt, "census", [&]() {
      const auto study = iface::studyCloud(cloud, opt.cutoff);
      std::uint64_t h = 0xcbf29ce484222325ULL;
      for (int count : {study.n, study.cnaCrystal, study.cnaOther, study.diamondCubic,
                        study.diamondHex, study.ptmPass, study.nDisagree}) {
        mixInt(h, count);
      }
      return h;
    });
    return 0;
  }
  const bool all = opt.which == "all";
  const bool wantNeigh = all || opt.which == "neigh";
  const bool wantQ3 = all || opt.which == "q3";
  const bool wantQ6 = all || opt.which == "q6";
  const bool wantRings = all || opt.which == "rings";
  const bool wantIce = all || opt.which == "ice";
  const bool wantSwitch = opt.which == "switch" || opt.which == "switch13" || opt.which == "steep";
  const bool wantStates = opt.which == "states";
  if (!wantNeigh && !wantQ3 && !wantQ6 && !wantRings && !wantIce && !wantSwitch && !wantStates) {
    std::fprintf(stderr, "unknown case %s\n", opt.which.c_str());
    usage();
    return 2;
  }

  // Neighbour rows and rings are inputs of the later analyses.
  // Building them here keeps each timed case to its own work.
  Prepared prep;
  prep.cloud = std::move(cloud);
  if (wantQ3 || wantQ6 || wantRings || wantIce) {
    buildNeighbours(prep, opt.cutoff);
  }
  if (wantIce) {
    buildRings(prep);
  }

  std::printf("nop %d six %zu rings %zu\n", prep.cloud.nop, prep.six.size(),
              prep.rings.size());
  std::fflush(stdout);

  if (wantSwitch) {
    const bool steep = opt.which == "steep";
    const int n = steep ? 100 : 6;
    const int m = steep ? 1100 : opt.which == "switch13" ? 13 : 12;
    const auto sw = smooth::makeSwitch(1.0, 0.0, n, m, 2.0, 3.0);
    constexpr int steps = 32768;
    // Keep the derivative in the normal range for a relative error.
    const int first = steep ? steps / 16 : 1;
    const int last = steep ? 3 * steps / 4 : steps;
    double maxError = 0.0;
    for (int i = first; i <= last; ++i) {
      const long double x = 2.0L * i / steps;
      const long double expected = switchDerivative(n, m, x);
      double slope = 0;
      sw(static_cast<double>(x), slope);
      maxError = std::max(maxError, static_cast<double>(std::abs(slope / expected - 1)));
    }
    std::printf("max_relative_slope_error %.17g\n", maxError);
    measure(opt, opt.which.c_str(), [&]() {
      std::uint64_t h = 0xcbf29ce484222325ULL;
      for (int j = 0; j < 16; ++j) {
        for (int i = first; i <= last; ++i) {
          double slope = 0;
          const double value = sw(2.0 * i / steps, slope);
          mixInt(h, value > 0.5);
          if (!std::isfinite(slope)) {
            std::exit(1);
          }
        }
      }
      return h;
    });
  }
  if (wantStates) {
    using smooth::Kind;
    const auto sw = smooth::makeSwitch(0.3, 2.6, 6, 12, 3.0, 3.5);
    smooth::Workspace ws(sw, 6);
    std::vector<int> selected(static_cast<std::size_t>(prep.cloud.nop));
    std::iota(selected.begin(), selected.end(), 0);
    ws.rebuild(prep.cloud, std::move(selected), 0.4);
    const double radius2 = ws.value(prep.cloud, Kind::GyrationRg2, -1, nullptr);
    ws.addClause(0, Kind::GyrationRg2, -1, radius2 - 40, 1, true);
    ws.addClause(1, Kind::State, 0, 0, 0, false);
    ws.addClause(2, Kind::GyrationVolume, -1, 1000, 1000, true);
    double chi[3];
    std::vector<double> gradients(9 * static_cast<std::size_t>(prep.cloud.nop));
    ws.states(prep.cloud, chi, gradients.data());
    std::printf("complement %.17g volume_factor %.17g\n", chi[1], chi[2]);
    measure(opt, "states", [&]() {
      std::uint64_t h = 0xcbf29ce484222325ULL;
      for (int j = 0; j < 16; ++j) {
        ws.states(prep.cloud, chi, j % 2 == 0 ? gradients.data() : nullptr);
        for (double v : chi) {
          mixInt(h, v >= 0.5);
        }
      }
      return h;
    });
  }
  if (wantNeigh) {
    measure(opt, "neigh", [&]() { return runNeigh(prep.cloud, opt.cutoff); });
  }
  if (wantQ3) {
    measure(opt, "q3", [&]() { return runQl(prep, 3); });
  }
  if (wantQ6) {
    measure(opt, "q6", [&]() { return runQl(prep, 6); });
  }
  if (wantRings) {
    measure(opt, "rings", [&]() { return runRings(prep); });
  }
  if (wantIce) {
    measure(opt, "ice", [&]() { return runIce(prep); });
  }
  return 0;
}
