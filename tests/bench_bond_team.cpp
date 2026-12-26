//-----------------------------------------------------------------------------------
// d-SEAMS - Deferred Structural Elucidation Analysis for Molecular Simulations
//
// Copyright (c) d-SEAMS developers
//
// SPDX-License-Identifier: MIT
//-----------------------------------------------------------------------------------

// CHILL+ on cubic ice of 8 n^3 molecules, for every product and every sum.
// The width is OMP_NUM_THREADS. Each coordinate moves by up to 0.15
// angstrom from a fixed generator, so that no harmonic is exactly zero and
// every width reads the same frame.
//
//   bench_bond_team [samples [idle_ms]]
//
// One untimed call precedes the samples of a row. idle_ms is a sleep before
// each sample. With 0 the workers still spin from the call before it, and
// after 20 ms they sleep. Bonds and labels are timed apart, because the
// product enters the bonds alone. A cost that only some of the calls pay
// parts the mean from the median. waited_ms is the time in which a thread of
// this process was ready to run and had no cpu, summed over the samples. A
// row on cores of its own waits for nothing. The last column is a hash of the
// labels. One CSV row per frame and arithmetic goes to standard output.

#include <bop.hpp>
#include <neighbours.hpp>
#include <ozaki.hpp>

#include "slab_frames.hpp"

#include <algorithm>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <numeric>
#include <random>
#include <system_error>
#include <thread>
#include <vector>

#ifdef SEAMS_HAS_OPENMP
#include <omp.h>
#endif

namespace {

using Clock = std::chrono::steady_clock;
using Cloud = molSys::PointCloud<molSys::Point<double>, double>;
using seams::product::Mode;
using seams::product::Reduction;

struct Arithmetic {
  Mode product;
  Reduction sum;
};

constexpr Arithmetic kArithmetic[] = {
    {Mode::Fp64, Reduction::Left},     {Mode::Dot2, Reduction::Left},
    {Mode::OzakiI, Reduction::Left},   {Mode::OzakiII, Reduction::Left},
    {Mode::Repro, Reduction::Left},    {Mode::Fp64, Reduction::Pairwise},
    {Mode::Fp64, Reduction::Neumaier}, {Mode::Fp64, Reduction::Repro},
    {Mode::Repro, Reduction::Repro}};

Cloud frameOf(int cells) {
  Cloud cloud = seams::frames::iceLattice(cells, cells, cells);
  std::mt19937_64 bits(static_cast<std::uint64_t>(cells));
  const auto shift = [&bits] {
    return 0.3 * (static_cast<double>(bits() >> 11) * 0x1.0p-53 - 0.5);
  };
  for (auto &p : cloud.pts) {
    p.x += shift();
    p.y += shift();
    p.z += shift();
  }
  return cloud;
}

std::uint64_t hashLabels(const Cloud &cloud) {
  std::uint64_t h = 14695981039346656037ull;
  for (const auto &p : cloud.pts) {
    h ^= static_cast<std::uint64_t>(p.iceType);
    h *= 1099511628211ull;
  }
  return h;
}

double middle(std::vector<double> &v) {
  std::sort(v.begin(), v.end());
  const std::size_t half = v.size() / 2;
  return v.size() % 2 == 1 ? v[half] : 0.5 * (v[half - 1] + v[half]);
}

double millis(Clock::time_point from, Clock::time_point to) {
  return std::chrono::duration<double, std::milli>(to - from).count();
}

// Second field of schedstat, over the threads of this process. Zero where
// the system has no such file.
double waitedMillis() {
  double sum = 0.0;
  std::error_code absent;
  for (const auto &task :
       std::filesystem::directory_iterator("/proc/self/task", absent)) {
    std::ifstream stat(task.path() / "schedstat");
    double ran = 0.0;
    double waited = 0.0;
    if (stat >> ran >> waited) {
      sum += 1.0e-6 * waited;
    }
  }
  return sum;
}

} // namespace

int main(int argc, char **argv) {
  const int samples = argc > 1 ? std::atoi(argv[1]) : 31;
  const int idle = argc > 2 ? std::atoi(argv[2]) : 0;
  if (samples < 1 || idle < 0) {
    std::fprintf(stderr, "usage: bench_bond_team [samples [idle_ms]]\n");
    return 2;
  }
  int threads = 1;
#ifdef SEAMS_HAS_OPENMP
  threads = omp_get_max_threads();
#endif
  std::printf("molecules,product,sum,threads,idle_ms,bonds_median_ms,bonds_mean_ms,"
              "bonds_min_ms,bonds_max_ms,labels_median_ms,waited_ms,labels\n");
  for (const int cells : {5, 6, 7, 8, 9, 10, 11, 12, 13, 14}) {
    Cloud cloud = frameOf(cells);
    const auto rows = nneigh::neighListO(3.5, cloud, 1);
    for (const auto &use : kArithmetic) {
      seams::product::setMode(use.product);
      seams::product::setReduction(use.sum);
      std::vector<double> bonds;
      std::vector<double> labels;
      double waited = 0.0;
      for (int sample = -1; sample < samples; sample++) {
        if (sample == 0) {
          waited = waitedMillis();
        }
        if (idle > 0) {
          std::this_thread::sleep_for(std::chrono::milliseconds(idle));
        }
        const auto began = Clock::now();
        chill::getCorrelPlus(cloud, rows, false);
        const auto bonded = Clock::now();
        chill::getIceTypePlusNoPrint(cloud, rows, false);
        const auto labelled = Clock::now();
        if (sample >= 0) {
          bonds.push_back(millis(began, bonded));
          labels.push_back(millis(bonded, labelled));
        }
      }
      waited = waitedMillis() - waited;
      const double bondsAt = middle(bonds);
      const double bondsMean = std::accumulate(bonds.begin(), bonds.end(), 0.0) / samples;
      std::printf("%d,%s,%s,%d,%d,%.5f,%.5f,%.5f,%.5f,%.5f,%.3f,%016llx\n", cloud.nop,
                  seams::product::modeName(use.product),
                  seams::product::reductionName(use.sum), threads, idle, bondsAt, bondsMean,
                  bonds.front(), bonds.back(), middle(labels), waited,
                  static_cast<unsigned long long>(hashLabels(cloud)));
      std::fflush(stdout);
    }
  }
  return 0;
}
