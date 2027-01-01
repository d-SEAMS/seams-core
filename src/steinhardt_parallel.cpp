//-----------------------------------------------------------------------------------
// d-SEAMS - Deferred Structural Elucidation Analysis for Molecular Simulations
//
// Copyright (c) 2018--present d-SEAMS core team
//
// This program is free software: you can redistribute it and/or modify
// it under the terms of the MIT License as published by
// the Open Source Initiative.
//-----------------------------------------------------------------------------------

#include <chrono>

#include <bop.hpp>
#include <domain.hpp>
#include <delta_row.hpp>
#include <generic.hpp>
#include <harmonic_arithmetic.hpp>
#include <index_cast.hpp>
#include <neighbours.hpp>
#include <order_rows.hpp>
#include <ozaki.hpp>
#include <region_errors.hpp>
#include <sphericart_ylm.hpp>
#include <steinhardt_device.hpp>
#include <team_run.hpp>
#include <team_sizes.hpp>
#include <thread_team.hpp>
#include <vec3.hpp>
#include <wigner_wl.hpp>
#include <ylm_batch.hpp>

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <cstdlib>
#include <cstring>
#include <iostream>
#include <numeric>
#include <vector>

#ifdef SEAMS_HAS_MPI
#include <mpi.h>
#endif

#ifdef SEAMS_HAS_OPENMP
#include <omp.h>
#endif

namespace {

// Whether a loop over atoms gets a team. The entry points below keep a sum
// that one thread is done with first on the caller (seams::CallerOnly), so a
// loop takes the width it finds.
[[maybe_unused]] bool teamRuns() {
#ifdef SEAMS_HAS_OPENMP
  return omp_get_max_threads() > 1 && !omp_in_parallel();
#else
  return false;
#endif
}

struct NeighbourCSR {
  std::vector<double> dr;
  std::vector<int> offsets;
  std::vector<int> cols;
  int nop = 0;
};

NeighbourCSR flatten(const molSys::PointCloud<molSys::Point<double>, double> &yCloud,
                     const std::vector<std::vector<int>> &nList) {
  NeighbourCSR g;
  g.nop = yCloud.nop;
  g.offsets.resize(static_cast<size_t>(g.nop) + 1, 0);

  int maxId = 0;
  for (int i = 0; i < g.nop; i++) {
    if (yCloud.pts[static_cast<size_t>(i)].atomID > maxId) {
      maxId = yCloud.pts[static_cast<size_t>(i)].atomID;
    }
  }
  // Frame IDs stay large on a rank that holds only its block.
  const bool dense = maxId > 0 && maxId < 4000000;
  std::vector<int> idToIdx;
  if (dense) {
    idToIdx.assign(static_cast<size_t>(maxId) + 1, -1);
    for (int i = 0; i < g.nop; i++) {
      idToIdx[static_cast<size_t>(yCloud.pts[static_cast<size_t>(i)].atomID)] = i;
    }
  }

  // The cloud index of a neighbour's atom ID; negative when it has none
  const auto indexOf = [&](int atomId) {
    int jidx = -1;
    if (dense && atomId >= 0 && atomId <= maxId) {
      jidx = idToIdx[static_cast<size_t>(atomId)];
    } else {
      const auto it = yCloud.idIndexMap.find(atomId);
      if (it != yCloud.idIndexMap.end()) {
        jidx = it->second;
      }
    }
    return jidx < g.nop ? jidx : -1;
  };
  const int nRows = std::min(g.nop, static_cast<int>(nList.size()));

  // nvc++ -mp=gpu SIGSEGVs host parallel-fors in libnvomp.
  // The thread test is outside the pragma. An `if` clause on the pragma
  // is read again by each worker, which races with the master's stack.
#if defined(SEAMS_HAS_OPENMP) && !defined(SEAMS_HAS_OFFLOAD)
  const bool useThreads = teamRuns();
#else
  const bool useThreads = false;
#endif
  const auto forBlocks = [&](int count, const auto &body) {
    constexpr int kBlock = 64;
    const int blocks = (count + kBlock - 1) / kBlock;
    const auto run = [&](int block) {
      body(block * kBlock, std::min(count, (block + 1) * kBlock));
    };
#if defined(SEAMS_HAS_OPENMP) && !defined(SEAMS_HAS_OFFLOAD)
    if (useThreads) {
      seams::RegionErrors errors;
#pragma omp parallel for schedule(static)
      for (int block = 0; block < blocks; block++) {
        errors.run([&] { run(block); });
      }
      errors.rethrow();
      return;
    }
#endif
    for (int block = 0; block < blocks; block++) {
      run(block);
    }
  };

  // Each row first gets room for every entry it lists. An entry that is
  // unknown or repeated leaves a gap, and the rows then close up.
  for (int i = 0; i < nRows; i++) {
    const auto listed = nList[static_cast<size_t>(i)].size();
    g.offsets[static_cast<size_t>(i) + 1] =
        g.offsets[static_cast<size_t>(i)] + (listed > 1 ? static_cast<int>(listed) - 1 : 0);
  }
  std::fill(g.offsets.begin() + nRows + 1, g.offsets.end(), g.offsets[static_cast<size_t>(nRows)]);
  g.cols.resize(static_cast<size_t>(g.offsets[static_cast<size_t>(g.nop)]));
  std::vector<int> kept(static_cast<size_t>(nRows), 0);
  forBlocks(nRows, [&](int begin, int end) {
    for (int i = begin; i < end; i++) {
      const auto &row = nList[static_cast<size_t>(i)];
      int *const first = g.cols.data() + g.offsets[static_cast<size_t>(i)];
      int *last = first;
      for (size_t j = 1; j < row.size(); j++) {
        const int jidx = indexOf(row[j]);
        if (jidx >= 0 && std::find(first, last, jidx) == last) {
          *last++ = jidx;
        }
      }
      kept[static_cast<size_t>(i)] = static_cast<int>(last - first);
    }
  });
  int nnz = 0;
  for (int i = 0; i < nRows; i++) {
    const int from = g.offsets[static_cast<size_t>(i)];
    const int count = kept[static_cast<size_t>(i)];
    if (from != nnz) {
      std::copy_n(g.cols.begin() + from, count, g.cols.begin() + nnz);
    }
    g.offsets[static_cast<size_t>(i)] = nnz;
    nnz += count;
  }
  std::fill(g.offsets.begin() + nRows, g.offsets.end(), nnz);
  g.cols.resize(static_cast<size_t>(nnz));
  g.dr.resize(static_cast<size_t>(nnz) * 3);

  const gen::DeltaRow wraps(gen::makeFracBox(yCloud), gen::coordinateSpan(yCloud));
  forBlocks(nRows, [&](int begin, int end) {
    const auto first = static_cast<size_t>(g.offsets[static_cast<size_t>(begin)]);
    const auto count = static_cast<size_t>(g.offsets[static_cast<size_t>(end)]) - first;
    thread_local std::vector<double> work;
    work.resize(7 * count);
    double *const back = work.data();
    double *const d = back + 3 * count;
    for (int i = begin; i < end; i++) {
      const auto &pi = yCloud.pts[static_cast<size_t>(i)];
      for (auto k = static_cast<size_t>(g.offsets[static_cast<size_t>(i)]);
           k < static_cast<size_t>(g.offsets[static_cast<size_t>(i) + 1]); k++) {
        const auto &pj = yCloud.pts[static_cast<size_t>(g.cols[k])];
        back[k - first] = pj.x - pi.x;
        back[k - first + count] = pj.y - pi.y;
        back[k - first + 2 * count] = pj.z - pi.z;
      }
    }
    wraps(0.0, 0.0, 0.0, back, back + count, back + 2 * count, count, d, d + count, d + 2 * count,
          d + 3 * count);
    for (size_t k = 0; k < count; k++) {
      for (size_t c = 0; c < 3; c++) {
        g.dr[3 * (first + k) + c] = d[c * count + k];
      }
    }
  });
  return g;
}

void atomRange(int n, int rank, int nranks, int &begin, int &end) {
  const int base = n / nranks;
  const int rem = n % nranks;
  begin = rank * base + std::min(rank, rem);
  end = begin + base + (rank < rem ? 1 : 0);
}

void qlmAddBond12(double dx, double dy, double dz, double *row, int &nUsed) {
  if (seams::vec3::squared(dx, dy, dz) == 0.0) {
    return;
  }
  seams::ylm::ylm12AddBonds(&dx, &dy, &dz, 1, row);
  nUsed++;
}

void runPass1Host12(const NeighbourCSR &g, int begin, int end,
                    std::vector<double> &qlm) {
  constexpr int nComp = 25;
#ifdef SEAMS_HAS_OPENMP
  const bool useThreads = teamRuns();
#pragma omp parallel for schedule(static) if (useThreads)
#endif
  for (int i = begin; i < end; i++) {
    const int row = i * nComp;
    for (int m = 0; m < nComp; m++) {
      qlm[static_cast<size_t>(2 * (row + m))] = 0.0;
      qlm[static_cast<size_t>(2 * (row + m) + 1)] = 0.0;
    }
    const int j0 = g.offsets[static_cast<size_t>(i)];
    const int j1 = g.offsets[static_cast<size_t>(i) + 1];
    int nUsed = 0;
    double xs[8];
    double ys[8];
    double zs[8];
    int filled = 0;
    double *rowQ = qlm.data() + static_cast<std::size_t>(2 * row);
    auto flush = [&]() {
      seams::ylm::ylm12AddBonds(xs, ys, zs, filled, rowQ);
      filled = 0;
    };
    for (int p = j0; p < j1; p++) {
      const double dx = g.dr[static_cast<size_t>(3 * p)];
      const double dy = g.dr[static_cast<size_t>(3 * p + 1)];
      const double dz = g.dr[static_cast<size_t>(3 * p + 2)];
      if (seams::vec3::squared(dx, dy, dz) == 0.0) {
        continue;
      }
      xs[filled] = dx;
      ys[filled] = dy;
      zs[filled] = dz;
      ++filled;
      ++nUsed;
      if (filled == 8) {
        flush();
      }
    }
    flush();
    if (nUsed == 0) {
      continue;
    }
    const double inv = 1.0 / static_cast<double>(nUsed);
    for (int m = 0; m < nComp; m++) {
      qlm[static_cast<size_t>(2 * (row + m))] *= inv;
      qlm[static_cast<size_t>(2 * (row + m) + 1)] *= inv;
    }
  }
}

#ifdef SEAMS_HAS_SPHERICART
bool runPass1Sphericart(const NeighbourCSR &g, int orderL, int begin, int end,
                        std::vector<double> &qlm, const seams::harmonics::Arithmetic &math) {
  const std::size_t width = 2 * static_cast<std::size_t>(2 * orderL + 1);
  const int nBonds = g.offsets[static_cast<std::size_t>(end)] -
                     g.offsets[static_cast<std::size_t>(begin)];
  std::vector<double> cart(static_cast<std::size_t>(nBonds) * 3);
  // Zero-length bonds do not contribute to the mean. Keep the compacted
  // row boundaries so normalisation visits each bond once.
  std::vector<int> offsets(static_cast<std::size_t>(end - begin) + 1, 0);
  int b = 0;
  for (int i = begin; i < end; i++) {
    for (int p = g.offsets[static_cast<size_t>(i)];
         p < g.offsets[static_cast<size_t>(i) + 1]; p++) {
      const double dx = g.dr[static_cast<size_t>(3 * p)];
      const double dy = g.dr[static_cast<size_t>(3 * p + 1)];
      const double dz = g.dr[static_cast<size_t>(3 * p + 2)];
      const double r2 = seams::vec3::squared(dx, dy, dz);
      if (r2 == 0.0) {
        continue;
      }
      const double inv = 1.0 / rgsafemath::sqrt_inline(r2);
      cart[static_cast<size_t>(3 * b)] = dx * inv;
      cart[static_cast<size_t>(3 * b + 1)] = dy * inv;
      cart[static_cast<size_t>(3 * b + 2)] = dz * inv;
      ++b;
    }
    offsets[static_cast<std::size_t>(i - begin + 1)] = b;
  }
  std::vector<double> ylm(static_cast<std::size_t>(b) * width);
  if (b && seams::sphericart_ylm::ylmCartesian(orderL, cart.data(), b, ylm.data()) != 0) {
    return false;
  }
  for (int i = begin; i < end; ++i) {
    const auto row = static_cast<std::size_t>(i - begin);
    const int start = offsets[row];
    math.mean(qlm.data() + static_cast<std::size_t>(i) * width, static_cast<int>(width),
              offsets[row + 1] - start, [&](int k) {
                return ylm.data() + static_cast<std::size_t>(start + k) * width;
              });
  }
  return true;
}
#endif

void qlmOneAtomReduced(int iatom, int orderL, const double *dr, const int *offsets,
                       double *qlm, const seams::harmonics::Arithmetic &math) {
  const int nComp = 2 * orderL + 1;
  const int width = 2 * nComp;
  const int begin = offsets[iatom], end = offsets[iatom + 1];
  if (orderL == 12 && math.sum == seams::product::Reduction::Pairwise && end - begin <= 8) {
    double xs[8], ys[8], zs[8];
    int count = 0;
    for (int p = begin; p < end; ++p) {
      const double x = dr[3 * p], y = dr[3 * p + 1], z = dr[3 * p + 2];
      if (seams::vec3::squared(x, y, z) == 0.0)
        continue;
      xs[count] = x;
      ys[count] = y;
      zs[count++] = z;
    }
    double *dst = qlm + static_cast<std::ptrdiff_t>(iatom) * width;
    std::fill_n(dst, width, 0.0);
    if (count > 0) {
      seams::ylm::ylm12AddBonds(xs, ys, zs, count, dst, true);
      const double inv = 1.0 / count;
      for (int c = 0; c < width; ++c) dst[c] *= inv;
    }
    return;
  }
  const auto size = static_cast<std::size_t>(end - begin) * static_cast<std::size_t>(width);
  double local[16 * 50];
  std::unique_ptr<double[]> overflow;
  if (size > 16 * 50) overflow.reset(new double[size]);
  double *rows = overflow ? overflow.get() : local;
  int count = 0;
  for (int p = begin; p < end; ++p) {
    double *dst = rows + static_cast<std::ptrdiff_t>(count) * width;
    std::fill_n(dst, width, 0.0);
    if (orderL == 12) {
      qlmAddBond12(dr[3 * p], dr[3 * p + 1], dr[3 * p + 2], dst, count);
    } else {
      seams::steinhardt::qlmAddBond(orderL, dr[3 * p], dr[3 * p + 1], dr[3 * p + 2],
                                    dst, 0, nComp, count);
    }
  }
  math.mean(qlm + static_cast<std::ptrdiff_t>(iatom) * width, width, count,
            [&](int k) { return rows + static_cast<std::ptrdiff_t>(k) * width; });
}

// Degrees four and six share the Cartesian evaluation for every reduction.
void qlmOneAtomBatch(int iatom, int orderL, const double *dr, const int *offsets,
                     double *qlm, seams::product::Reduction sum) {
  const int nComp = 2 * orderL + 1;
  const int row = iatom * nComp;
  for (int m = 0; m < nComp; m++) {
    qlm[2 * (row + m)] = 0.0;
    qlm[2 * (row + m) + 1] = 0.0;
  }
  const int j0 = offsets[iatom];
  const int j1 = offsets[iatom + 1];
  double xs[8];
  double ys[8];
  double zs[8];
  // l <= 6, so one batch holds at most 8 * 13 components.
  double re[8 * 13];
  double im[8 * 13];
  int filled = 0;
  seams::harmonics::BondSum bonds(qlm + 2 * row, 2 * nComp, j1 - j0, sum);
  const auto flush = [&]() {
    if (filled == 0) {
      return;
    }
    seams::ylm::ylmBatch(orderL, xs, ys, zs, filled, re, im);
    for (int b = 0; b < filled; b++) {
      const double *yr = re + static_cast<std::size_t>(b) * static_cast<std::size_t>(nComp);
      const double *yi = im + static_cast<std::size_t>(b) * static_cast<std::size_t>(nComp);
      bonds.add(yr, yi);
    }
    filled = 0;
  };
  for (int p = j0; p < j1; p++) {
    const double dx = dr[3 * p];
    const double dy = dr[3 * p + 1];
    const double dz = dr[3 * p + 2];
    if (seams::vec3::squared(dx, dy, dz) == 0.0) {
      continue;
    }
    xs[filled] = dx;
    ys[filled] = dy;
    zs[filled] = dz;
    ++filled;
    if (filled == 8) {
      flush();
    }
  }
  flush();
  bonds.finish();
}

void runPass1(const NeighbourCSR &g, int orderL, int begin, int end,
              std::vector<double> &qlm, const std::vector<char> *which = nullptr) {
  const seams::harmonics::Arithmetic math;
#ifdef SEAMS_HAS_SPHERICART
  if (!which && seams::sphericart_ylm::available() &&
      runPass1Sphericart(g, orderL, begin, end, qlm, math)) {
    return;
  }
#endif
  if (!which && orderL == 12 && math.sum == seams::product::Reduction::Left) {
    runPass1Host12(g, begin, end, qlm);
    return;
  }
  seams::RegionErrors errors;
#ifdef SEAMS_HAS_OPENMP
  const bool useThreads = teamRuns();
#pragma omp parallel for schedule(static) if (useThreads)
#endif
  for (int i = begin; i < end; i++) {
    errors.run([&] {
      if (which != nullptr &&
          (static_cast<int>(which->size()) <= i || (*which)[static_cast<std::size_t>(i)] == 0)) {
        return;
      }
      if (orderL == 4 || orderL == 6) {
        qlmOneAtomBatch(i, orderL, g.dr.data(), g.offsets.data(), qlm.data(), math.sum);
      } else if (math.sum != seams::product::Reduction::Left || orderL == 12) {
        qlmOneAtomReduced(i, orderL, g.dr.data(), g.offsets.data(), qlm.data(), math);
      } else {
        seams::steinhardt::qlmOneAtomDr(i, orderL, g.dr.data(), g.offsets.data(),
                                        g.cols.data(), qlm.data());
      }
    });
  }
  errors.rethrow();
}

void runPass1Mask(const NeighbourCSR &g, int orderL, std::vector<double> &qlm,
                  const std::vector<char> *which) {
  runPass1(g, orderL, 0, g.nop, qlm, which);
}

// Degree twelve needs 25 complex components. The device kernel holds 17.
void runPass2Host(const NeighbourCSR &g, int orderL, int begin, int end,
                  const std::vector<double> &qlm, std::vector<double> &ql,
                  std::vector<double> &qlBar, const std::vector<char> *which) {
  const int nComp = 2 * orderL + 1;
  constexpr double pi = 3.14159265358979323846;
  const double prefactor = 4.0 * pi / (2.0 * orderL + 1.0);
#ifdef SEAMS_HAS_OPENMP
  const bool useThreads = teamRuns();
#pragma omp parallel for schedule(static) if (useThreads)
#endif
  for (int i = begin; i < end; i++) {
    if (which && (static_cast<int>(which->size()) <= i ||
                  !(*which)[static_cast<std::size_t>(i)])) continue;
    const int row = i * nComp;
    double sumLocal = 0.0;
    for (int m = 0; m < nComp; m++) {
      const double re = qlm[static_cast<size_t>(2 * (row + m))];
      const double im = qlm[static_cast<size_t>(2 * (row + m) + 1)];
      sumLocal += rgsafemath::geometry::squared2(re, im);
    }
    ql[static_cast<size_t>(i)] = rgsafemath::sqrt_inline(prefactor * sumLocal);
    const int j0 = g.offsets[static_cast<size_t>(i)];
    const int j1 = g.offsets[static_cast<size_t>(i) + 1];
    if (j0 == j1) {
      qlBar[static_cast<size_t>(i)] = ql[static_cast<size_t>(i)];
      continue;
    }
    // l<=12 so nComp<=25; stack, not a heap vector per atom
    double barRe[25] = {};
    double barIm[25] = {};
    for (int m = 0; m < nComp; m++) {
      barRe[m] = qlm[static_cast<size_t>(2 * (row + m))];
      barIm[m] = qlm[static_cast<size_t>(2 * (row + m) + 1)];
    }
    int nContrib = 1;
    for (int p = j0; p < j1; p++) {
      const int jatom = g.cols[static_cast<size_t>(p)];
      const int jRow = jatom * nComp;
      for (int m = 0; m < nComp; m++) {
        barRe[m] += qlm[static_cast<size_t>(2 * (jRow + m))];
        barIm[m] += qlm[static_cast<size_t>(2 * (jRow + m) + 1)];
      }
      nContrib++;
    }
    const double inv = 1.0 / static_cast<double>(nContrib);
    double sumBar = 0.0;
    for (int m = 0; m < nComp; m++) {
      const double re = barRe[m] * inv;
      const double im = barIm[m] * inv;
      sumBar += rgsafemath::geometry::squared2(re, im);
    }
    qlBar[static_cast<size_t>(i)] = rgsafemath::sqrt_inline(prefactor * sumBar);
  }
}

void runPass2(const NeighbourCSR &g, int orderL, int begin, int end,
              const std::vector<double> &qlm, std::vector<double> &ql,
              std::vector<double> &qlBar, const std::vector<char> *which = nullptr) {
  const seams::harmonics::Arithmetic math;
  if (math.plain() && orderL == 12) {
    runPass2Host(g, orderL, begin, end, qlm, ql, qlBar, which);
    return;
  }
  const int width = 2 * (2 * orderL + 1);
  constexpr double pi = 3.14159265358979323846;
  const double prefactor = 4.0 * pi / (2.0 * orderL + 1.0);
  seams::RegionErrors errors;
#ifdef SEAMS_HAS_OPENMP
  const bool useThreads = teamRuns();
#pragma omp parallel for schedule(static) if (useThreads)
#endif
  for (int i = begin; i < end; i++) {
    errors.run([&] {
      if (which != nullptr &&
          (static_cast<int>(which->size()) <= i || (*which)[static_cast<std::size_t>(i)] == 0)) {
        return;
      }
      if (math.plain()) {
        seams::steinhardt::qlOneAtom(i, orderL, qlm.data(), g.offsets.data(),
                                     g.cols.data(), ql.data(), qlBar.data());
        return;
      }
      const auto *row = qlm.data() + static_cast<std::ptrdiff_t>(i) * width;
      ql[static_cast<std::size_t>(i)] = rgsafemath::sqrt_inline(prefactor * math.power(row, width));
      const int j0 = g.offsets[static_cast<size_t>(i)];
      const int j1 = g.offsets[static_cast<size_t>(i) + 1];
      if (j0 == j1) {
        qlBar[static_cast<size_t>(i)] = ql[static_cast<size_t>(i)];
        return;
      }
      double bar[50];
      math.neighbourMean(bar, width, qlm.data(), i, g.cols.data(), j0, j1);
      qlBar[static_cast<std::size_t>(i)] =
          rgsafemath::sqrt_inline(prefactor * math.power(bar, width));
    });
  }
  errors.rethrow();
}

void runPass2Mask(const NeighbourCSR &g, int orderL, const std::vector<double> &qlm,
                  std::vector<double> &ql, std::vector<double> &qlBar,
                  const std::vector<char> *which) {
  runPass2(g, orderL, 0, g.nop, qlm, ql, qlBar, which);
}

#ifdef SEAMS_HAS_OFFLOAD
bool wantOffload() {
  if (!seams::harmonics::Arithmetic{}.plain()) return false;
  const char *env = std::getenv("SEAMS_OFFLOAD");
  if (env != nullptr && env[0] == '0') {
    return false;
  }
  return omp_get_num_devices() > 0;
}

// One device allocation per process. map() on every call was a
// managed malloc (~20 ms) around a ~0.1 ms Ylm kernel.
struct DeviceScratch {
  int device = -1;
  int nCap = 0;
  int nnzCap = 0;
  int qlmCap = 0;
  double *dr = nullptr;
  int *offsets = nullptr;
  int *cols = nullptr;
  double *qlm = nullptr;

  void release() {
    if (device < 0) {
      return;
    }
    if (dr != nullptr) {
      omp_target_free(dr, device);
    }
    if (offsets != nullptr) {
      omp_target_free(offsets, device);
    }
    if (cols != nullptr) {
      omp_target_free(cols, device);
    }
    if (qlm != nullptr) {
      omp_target_free(qlm, device);
    }
    dr = nullptr;
    offsets = nullptr;
    cols = nullptr;
    qlm = nullptr;
    nCap = 0;
    nnzCap = 0;
    qlmCap = 0;
    device = -1;
  }

  bool ensure(int n, int nnz, int qlmN) {
    const int dev = omp_get_default_device();
    if (device == dev && nCap >= n + 1 && nnzCap >= nnz && qlmCap >= qlmN &&
        dr != nullptr && offsets != nullptr && cols != nullptr &&
        qlm != nullptr) {
      return true;
    }
    release();
    device = dev;
    const int nnzUse = std::max(nnz, 1);
    const int qlmUse = std::max(qlmN, 1);
    dr = static_cast<double *>(
        omp_target_alloc(sizeof(double) * 3 * static_cast<size_t>(nnzUse), dev));
    offsets = static_cast<int *>(
        omp_target_alloc(sizeof(int) * static_cast<size_t>(n + 1), dev));
    cols = static_cast<int *>(
        omp_target_alloc(sizeof(int) * static_cast<size_t>(nnzUse), dev));
    qlm = static_cast<double *>(
        omp_target_alloc(sizeof(double) * static_cast<size_t>(qlmUse), dev));
    if (dr == nullptr || offsets == nullptr || cols == nullptr ||
        qlm == nullptr) {
      release();
      return false;
    }
    nCap = n + 1;
    nnzCap = nnzUse;
    qlmCap = qlmUse;
    return true;
  }
};

DeviceScratch gOffloadScratch;

void runOffloadMapped(const NeighbourCSR &g, int orderL, std::vector<double> &qlm,
                      std::vector<double> &ql, std::vector<double> &qlBar) {
  const int n = g.nop;
  const int nnz = static_cast<int>(g.cols.size());
  const double *dr = g.dr.data();
  const int *offsets = g.offsets.data();
  const int *cols = g.cols.data();
  double *qlmP = qlm.data();
  const int drN = 3 * nnz;
  const int offN = n + 1;
  const int qlmN = static_cast<int>(qlm.size());
#pragma omp target data map(to : dr[0 : drN], offsets[0 : offN],                      \
                                cols[0 : nnz], orderL)                                \
    map(from : qlmP[0 : qlmN])
  {
#pragma omp target teams distribute parallel for
    for (int i = 0; i < n; i++) {
      seams::steinhardt::qlmOneAtomDr(i, orderL, dr, offsets, cols, qlmP);
    }
  }
  runPass2(g, orderL, 0, n, qlm, ql, qlBar);
}

void runOffload(const NeighbourCSR &g, int orderL, std::vector<double> &qlm,
                std::vector<double> &ql, std::vector<double> &qlBar) {
  const int n = g.nop;
  const int nnz = static_cast<int>(g.cols.size());
  const int qlmN = static_cast<int>(qlm.size());
  if (n <= 0 || nnz <= 0 || qlmN <= 0 ||
      !gOffloadScratch.ensure(n, nnz, qlmN)) {
    runOffloadMapped(g, orderL, qlm, ql, qlBar);
    return;
  }
  const int hostDev = omp_get_initial_device();
  const int dev = gOffloadScratch.device;
  if (omp_target_memcpy(gOffloadScratch.dr, g.dr.data(),
                        sizeof(double) * 3 * static_cast<size_t>(nnz), 0, 0, dev,
                        hostDev) != 0 ||
      omp_target_memcpy(gOffloadScratch.offsets, g.offsets.data(),
                        sizeof(int) * static_cast<size_t>(n + 1), 0, 0, dev,
                        hostDev) != 0 ||
      omp_target_memcpy(gOffloadScratch.cols, g.cols.data(),
                        sizeof(int) * static_cast<size_t>(nnz), 0, 0, dev,
                        hostDev) != 0) {
    runOffloadMapped(g, orderL, qlm, ql, qlBar);
    return;
  }
  double *dDr = gOffloadScratch.dr;
  int *dOff = gOffloadScratch.offsets;
  int *dCols = gOffloadScratch.cols;
  double *dQlm = gOffloadScratch.qlm;
#pragma omp target teams distribute parallel for is_device_ptr(dDr, dOff, dCols, \
                                                               dQlm)
  for (int i = 0; i < n; i++) {
    seams::steinhardt::qlmOneAtomDr(i, orderL, dDr, dOff, dCols, dQlm);
  }
  if (omp_target_memcpy(qlm.data(), dQlm,
                        sizeof(double) * static_cast<size_t>(qlmN), 0, 0,
                        hostDev, dev) != 0) {
    runOffloadMapped(g, orderL, qlm, ql, qlBar);
    return;
  }
  runPass2(g, orderL, 0, n, qlm, ql, qlBar);
}
#endif

#ifdef SEAMS_HAS_MPI
void allgathervDoubles(std::vector<double> &buf, int nAtoms, int perAtom,
                       int rank, int nranks) {
  const std::size_t me = seams::toIndex(rank);
  std::vector<int> counts(seams::toIndex(nranks));
  std::vector<int> displs(seams::toIndex(nranks));
  int disp = 0;
  for (std::size_t r = 0; r < counts.size(); r++) {
    int b = 0;
    int e = 0;
    atomRange(nAtoms, static_cast<int>(r), nranks, b, e);
    counts[r] = (e - b) * perAtom;
    displs[r] = disp;
    disp += counts[r];
  }
  std::vector<double> send(buf.begin() + displs[me],
                           buf.begin() + displs[me] + counts[me]);
  MPI_Allgatherv(send.data(), counts[me], MPI_DOUBLE, buf.data(),
                 counts.data(), displs.data(), MPI_DOUBLE, MPI_COMM_WORLD);
}

bool atomSplit = true;
#endif

} // namespace

namespace chill {

void setSteinhardtAtomSplit([[maybe_unused]] bool split) {
#ifdef SEAMS_HAS_MPI
  atomSplit = split;
#endif
}

SteinhardtQl steinhardtQl(const molSys::PointCloud<molSys::Point<double>, double> &yCloud,
                          const std::vector<std::vector<int>> &nList, int orderL) {
  const seams::CallerOnly alone(seams::solo::orderRows(nList));
  // OpenMP only. adoptThreads would pause the team and start a Rayon
  // pool this harmonic never uses.
  const seams::PinSession placed;
  seams::prepareCompute();
  [[maybe_unused]] const seams::TeamWidth team(yCloud.nop);
  SteinhardtQl result;
  result.ql.assign(static_cast<std::size_t>(yCloud.nop), 0.0);
  result.qlBar.assign(static_cast<std::size_t>(yCloud.nop), 0.0);

  if (orderL != 3 && orderL != 4 && orderL != 6 && orderL != 8 &&
      orderL != 12) {
    return result;
  }
  if (yCloud.nop <= 0) {
    return result;
  }

  const NeighbourCSR graph = flatten(yCloud, nList);
  const int nComp = 2 * orderL + 1;
  std::vector<double> qlm(static_cast<size_t>(graph.nop) * static_cast<std::size_t>(nComp) * 2, 0.0);

#ifdef SEAMS_HAS_OFFLOAD
  // Device Ylm has no l=12; force the host path (sphericart or Legendre).
  if (orderL != 12 && wantOffload()) {
    runOffload(graph, orderL, qlm, result.ql, result.qlBar);
    return result;
  }
#endif

  int rank = 0;
  int nranks = 1;
#ifdef SEAMS_HAS_MPI
  // A frame-split driver turns the split off: its ranks hold different
  // frames, and under FUNNELED its frame workers may not call the
  // communicator
  int initialized = 0;
  if (atomSplit) {
    MPI_Initialized(&initialized);
  }
  if (initialized) {
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    MPI_Comm_size(MPI_COMM_WORLD, &nranks);
  }
#endif

  int begin = 0;
  int end = graph.nop;
  atomRange(graph.nop, rank, nranks, begin, end);
  runPass1(graph, orderL, begin, end, qlm);

#ifdef SEAMS_HAS_MPI
  if (initialized && nranks > 1) {
    // Lechner-Dellago qlBar averages q_lm over neighbours that may live
    // on another rank, so the first pass is gathered before the second.
    allgathervDoubles(qlm, graph.nop, 2 * nComp, rank, nranks);
  }
#endif
  runPass2(graph, orderL, begin, end, qlm, result.ql, result.qlBar);
#ifdef SEAMS_HAS_MPI
  if (initialized && nranks > 1) {
    allgathervDoubles(result.ql, graph.nop, 1, rank, nranks);
    allgathervDoubles(result.qlBar, graph.nop, 1, rank, nranks);
  }
#endif

  return result;
}

namespace {

void localQlOnly(const NeighbourCSR &g, int orderL, const std::vector<double> &qlm,
                 std::vector<double> &ql) {
  const int nComp = 2 * orderL + 1;
  constexpr double pi = 3.14159265358979323846;
  const double prefactor = 4.0 * pi / (2.0 * orderL + 1.0);
  const seams::harmonics::Arithmetic math;
  seams::RegionErrors errors;
#ifdef SEAMS_HAS_OPENMP
  const bool useThreads = teamRuns();
#pragma omp parallel for schedule(static) if (useThreads)
#endif
  for (int i = 0; i < g.nop; ++i) {
    errors.run([&] {
      const auto *row = qlm.data() + static_cast<std::ptrdiff_t>(i) * 2 * nComp;
      ql[static_cast<std::size_t>(i)] =
          rgsafemath::sqrt_inline(prefactor * math.complexPower(row, 2 * nComp));
    });
  }
  errors.rethrow();
}

// Power of one q_lm row. A mirrored row stores m = -l..0; each m > 0
// has the same modulus as its partner, and the partners are added in
// the same order as a full -l..l row.
double rowPower(const double *row, int nComplex, bool mirror) {
  if (!mirror) {
    return rgsafemath::dot_plain(row, row, 2 * static_cast<std::size_t>(nComplex));
  }
  double mag[8];
  for (int s = 0; s < nComplex; ++s) {
    mag[s] = rgsafemath::geometry::squared2(row[2 * s], row[2 * s + 1]);
  }
  double sum = 0.0;
  for (int s = 0; s < nComplex; ++s) {
    sum += mag[s];
  }
  for (int s = nComplex - 2; s >= 0; --s) {
    sum += mag[s];
  }
  return sum;
}

bool rowLists(const int *nom, int k, int row, int target) {
  const int *base = nom + static_cast<std::size_t>(row) * static_cast<std::size_t>(k);
  for (int t = 0; t < k; ++t) {
    if (base[t] == target) {
      return true;
    }
  }
  return false;
}

} // namespace

namespace {

struct FullCutoff {
  const std::vector<int> &offsets;
  const std::vector<int> &cols;
};

// The caller may already have the cutoff rows for the whole frame.
// Only two consecutive degrees of a paired call share the wrapped xyz.
SteinhardtQl cutoffSolid(
    const molSys::PointCloud<molSys::Point<double>, double> &yCloud, double cutoff,
    int orderL, int typeI, bool average, bool invariants,
    std::vector<double> *q6out = nullptr, bool rebuild = true,
    const FullCutoff *listed = nullptr) {
  const seams::CallerOnly alone(seams::solo::orderCutoff(
      {yCloud, {&typeI, 1}}, cutoff, orderL, !average && !invariants));
  const seams::PinSession placed;
  const int n = yCloud.nop;
  const auto tIn = std::chrono::steady_clock::now();
  SteinhardtQl result;
  result.ql.assign(static_cast<std::size_t>(n), 0.0);
  result.qlBar.assign(static_cast<std::size_t>(n), 0.0);
  const int nComp = 2 * orderL + 1;
  const seams::harmonics::Arithmetic math;
  // Preserve the full component order for compensated products and w_l.
  const bool mirror = math.plain() && !invariants && (orderL == 4 || orderL == 6);
  const int nKeep = mirror ? orderL + 1 : nComp;
  const int width = 2 * nKeep;
  struct Scratch {
    std::vector<int> offsets, cols;
    std::vector<double> xyz, qlm;
    gen::FracBox cell;
    int geomN = -1;
    int geomType = 0;
    double geomCut = 0;
  };
  // One per calling thread, so calls on different frames can overlap. The
  // reference is what OpenMP regions below see, so the team shares the
  // caller's buffers rather than each worker getting its own.
  thread_local Scratch scratchStore;
  Scratch &scratch = scratchStore;
  if (scratch.xyz.size() != static_cast<std::size_t>(n) * 3) {
    scratch.xyz.resize(static_cast<std::size_t>(n) * 3);
  }
  // A PDB with no CRYST1 line has no box. Indexing it is a fault, and a
  // cutoff on a missing cell is an empty q_l.
  if (yCloud.box.size() < 3 || !(yCloud.box[0] > 0.0 && yCloud.box[1] > 0.0 &&
                                 yCloud.box[2] > 0.0)) {
    if (q6out != nullptr) {
      q6out->clear();
    }
    return {};
  }
  const double ox = yCloud.boxLow.size() > 0 ? yCloud.boxLow[0] : 0.0;
  const double oy = yCloud.boxLow.size() > 1 ? yCloud.boxLow[1] : 0.0;
  const double oz = yCloud.boxLow.size() > 2 ? yCloud.boxLow[2] : 0.0;
  const double Lx = yCloud.box[0];
  const double Ly = yCloud.box[1];
  const double Lz = yCloud.box[2];
  const double hx = 0.5 * Lx;
  const double hy = 0.5 * Ly;
  const double hz = 0.5 * Lz;
  const bool tilt = yCloud.box.size() >= 6;
  const gen::FracBox frac = gen::makeFracBox(yCloud);
  double maxAbs = 0.0;
  for (int i = 0; i < n; ++i) {
    const auto &p = yCloud.pts[static_cast<std::size_t>(i)];
    maxAbs = std::max(maxAbs, std::max(std::fabs(p.x), std::max(std::fabs(p.y), std::fabs(p.z))));
  }
  // Folding x/L*L in binary64 moves a coordinate by about an ulp of the
  // edge. Past that, the bond vector is taken from the original points.
  const bool trustFold = gen::plainWrapCertifies(frac, maxAbs);
  std::atomic<int> mixed{0};
  seams::team::forRange(static_cast<std::size_t>(n), 16384,
                        [&](std::size_t begin, std::size_t end, int) {
                          int any = 0;
                          for (std::size_t i = begin; i < end; ++i) {
                            any |= static_cast<int>(yCloud.pts[i].type != typeI);
                          }
                          if (any != 0) {
                            mixed.store(1, std::memory_order_relaxed);
                          }
                        });
  const bool uniform = mixed.load(std::memory_order_relaxed) == 0;
  std::vector<int> subset;
  const std::vector<int> *which = nullptr;
  if (!uniform) {
    subset.reserve(static_cast<std::size_t>(n));
    for (int i = 0; i < n; i++) {
      if (yCloud.pts[static_cast<std::size_t>(i)].type == typeI) {
        subset.push_back(i);
      }
    }
    which = &subset;
  }
  // A list that throws leaves through this scope too, and the caller keeps
  // its width.
  [[maybe_unused]] const seams::TeamWidth team(n);
  const bool timing = std::getenv("SEAMS_QL_TIME") != nullptr;
  const auto t0 = std::chrono::steady_clock::now();
  const bool sameGeom = !rebuild && scratch.geomN == n && scratch.geomType == typeI &&
                        scratch.geomCut == cutoff && scratch.cell == frac &&
                        scratch.offsets.size() == static_cast<std::size_t>(n) + 1;
  const bool borrow = uniform && listed;
  const bool have = sameGeom || borrow ||
                    nneigh::orthoFullCsr(yCloud, which, cutoff, scratch.offsets, scratch.cols);
  const auto &offsets = borrow ? listed->offsets : scratch.offsets;
  const auto &cols = borrow ? listed->cols : scratch.cols;
  const auto tCsr = std::chrono::steady_clock::now();
#ifdef SEAMS_HAS_OPENMP
  const bool parallel = seams::teamFor(n) > 1;
#endif
  if (!sameGeom) {
    scratch.geomN = -1;
  seams::team::forRange(static_cast<std::size_t>(n), 4096,
                        [&](std::size_t from, std::size_t to, int) {
  for (int i = static_cast<int>(from); i < static_cast<int>(to); i++) {
    const auto &p = yCloud.pts[static_cast<std::size_t>(i)];
    if (!trustFold) {
      scratch.xyz[static_cast<std::size_t>(3 * i)] = p.x;
      scratch.xyz[static_cast<std::size_t>(3 * i) + 1] = p.y;
      scratch.xyz[static_cast<std::size_t>(3 * i) + 2] = p.z;
    } else if (tilt) {
      // Reduced coordinates. Solve the upper-triangular system before wrapping
      // so integer image shifts in y and z cancel the tilt coupling terms.
      auto [sx, sy, sz] = seams::vec3::fractionsOf(frac, p.x, p.y, p.z);
      sz -= rgsafemath::floor_inline(sz);
      if (!(sz < 1.0)) sz = 0.0;
      sy -= rgsafemath::floor_inline(sy);
      if (!(sy < 1.0)) sy = 0.0;
      sx -= rgsafemath::floor_inline(sx);
      if (!(sx < 1.0)) sx = 0.0;
      scratch.xyz[static_cast<std::size_t>(3 * i)] = sx * frac.lx;
      scratch.xyz[static_cast<std::size_t>(3 * i) + 1] = sy * frac.ly;
      scratch.xyz[static_cast<std::size_t>(3 * i) + 2] = sz * frac.lz;
    } else {
      auto wrap = [](double v, double origin, double L) {
        double t = (v - origin) / L;
        t -= rgsafemath::floor_inline(t);
        if (!(t < 1.0)) {
          t = 0.0;
        }
        return t * L;
      };
      scratch.xyz[static_cast<std::size_t>(3 * i)] = wrap(p.x, ox, Lx);
      scratch.xyz[static_cast<std::size_t>(3 * i) + 1] = wrap(p.y, oy, Ly);
      scratch.xyz[static_cast<std::size_t>(3 * i) + 2] = wrap(p.z, oz, Lz);
    }
  }
                        });
    if (have && !borrow) {
      scratch.geomN = n;
      scratch.geomType = typeI;
      scratch.geomCut = cutoff;
      scratch.cell = frac;
    }
  }
  if (!have) {
    if (q6out != nullptr) {
      q6out->clear();
    }
    return {};
  }
  constexpr double pi = 3.14159265358979323846;
  const double prefactor = 4.0 * pi / (2.0 * orderL + 1.0);
  const double axy = tilt ? frac.xy / frac.ly : 0.0;
  const double axz = tilt ? frac.xz / frac.lz : 0.0;
  const double ayz = tilt ? frac.yz / frac.lz : 0.0;
  const bool checkSmith = tilt && !(cutoff + 1e-12 < frac.halfMin);
  const auto tiltDelta = [&](double xi, double yi, double zi, int j,
                             double &dx, double &dy, double &dz) {
    const std::array<double, 3> raw = {
        xi - scratch.xyz[static_cast<std::size_t>(3 * j)],
        yi - scratch.xyz[static_cast<std::size_t>(3 * j) + 1],
        zi - scratch.xyz[static_cast<std::size_t>(3 * j) + 2]};
    if (!trustFold) {
      const auto wrapped = gen::mic::fractionalWrap(
          frac.lx, frac.ly, frac.lz, frac.xy, frac.xz, frac.yz, raw);
      const double r2 = seams::vec3::squared(wrapped);
      if (checkSmith && !gen::smithInside(frac, r2)) {
        const auto euc = gen::refineEuclidean(
            frac.lx, frac.ly, frac.lz, frac.xy, frac.xz, frac.yz, raw, wrapped);
        dx = euc[0];
        dy = euc[1];
        dz = euc[2];
      } else {
        dx = wrapped[0];
        dy = wrapped[1];
        dz = wrapped[2];
      }
      return;
    }
    double dX = raw[0];
    double dY = raw[1];
    double dZ = raw[2];
    dX -= rgsafemath::rounded_inline(frac.lx * rgsafemath::round_inline(dX / frac.lx));
    dY -= rgsafemath::rounded_inline(frac.ly * rgsafemath::round_inline(dY / frac.ly));
    dZ -= rgsafemath::rounded_inline(frac.lz * rgsafemath::round_inline(dZ / frac.lz));
    const rgsafemath::geometry::LowerCell shear{1.0, 1.0, 1.0, axy, axz, ayz};
    const auto apart = shear.cartesian(dX, dY, dZ);
    dx = apart.x;
    dy = apart.y;
    dz = apart.z;
    if (checkSmith) {
      const double r2 = seams::vec3::squared(dx, dy, dz);
      if (!gen::smithInside(frac, r2)) {
        // w is the fractional image. Searching from it is the minimum
        // image of the true displacement, because the fold was certified.
        const std::array<double, 3> w = {dx, dy, dz};
        const auto euc = gen::refineCertified(frac, w);
        dx = euc[0];
        dy = euc[1];
        dz = euc[2];
      }
    }
  };
  // Local q4 and q6. Eight atoms share one solid-harmonic sum. The
  // neighbour shell is whatever the cutoff list stored, not a fixed
  // four, and the q_lm row is not written.
  const bool local = math.plain() && !average && !invariants && uniform &&
                     (orderL == 4 || orderL == 6);
  if (local) {
    if (q6out != nullptr) {
      q6out->resize(static_cast<std::size_t>(n));
    }
    const int nTiles = (n + 7) / 8;
    seams::team::forRange(static_cast<std::size_t>(nTiles), 64,
                          [&](std::size_t first, std::size_t last, int) {
    for (int tile = static_cast<int>(first); tile < static_cast<int>(last); ++tile) {
      const int begin = tile * 8;
      const int alive = std::min(8, n - begin);
      int nUsed[8] = {};
      int upper = 0;
      for (int a = 0; a < alive; ++a) {
        const int i = begin + a;
        const int span = offsets[static_cast<std::size_t>(i) + 1] -
                         offsets[static_cast<std::size_t>(i)];
        if (span > upper) {
          upper = span;
        }
      }
      thread_local std::vector<double> dxs, dys, dzs;
      if (static_cast<int>(dxs.size()) < upper * 8) {
        dxs.assign(static_cast<std::size_t>(upper * 8), 0.0);
        dys.assign(static_cast<std::size_t>(upper * 8), 0.0);
        dzs.assign(static_cast<std::size_t>(upper * 8), 0.0);
      }
      int maxB = 0;
      for (int a = 0; a < alive; ++a) {
        const int i = begin + a;
        const int left = offsets[static_cast<std::size_t>(i)];
        const int right = offsets[static_cast<std::size_t>(i) + 1];
        const double xi = scratch.xyz[static_cast<std::size_t>(3 * i)];
        const double yi = scratch.xyz[static_cast<std::size_t>(3 * i) + 1];
        const double zi = scratch.xyz[static_cast<std::size_t>(3 * i) + 2];
        int filled = 0;
        for (int p = left; p < right; ++p) {
          const int j = cols[static_cast<std::size_t>(p)];
          double dx, dy, dz;
          if (tilt) {
            tiltDelta(xi, yi, zi, j, dx, dy, dz);
          } else {
            dx = xi - scratch.xyz[static_cast<std::size_t>(3 * j)];
            dy = yi - scratch.xyz[static_cast<std::size_t>(3 * j) + 1];
            dz = zi - scratch.xyz[static_cast<std::size_t>(3 * j) + 2];
            if (dx > hx) dx -= Lx;
            else if (dx < -hx) dx += Lx;
            if (dy > hy) dy -= Ly;
            else if (dy < -hy) dy += Ly;
            if (dz > hz) dz -= Lz;
            else if (dz < -hz) dz += Lz;
          }
          if (!(seams::vec3::squared(dx, dy, dz) > 0.0)) {
            continue;
          }
          dxs[static_cast<std::size_t>(filled * 8 + a)] = dx;
          dys[static_cast<std::size_t>(filled * 8 + a)] = dy;
          dzs[static_cast<std::size_t>(filled * 8 + a)] = dz;
          ++filled;
        }
        nUsed[a] = filled;
        if (filled > maxB) {
          maxB = filled;
        }
      }
      for (int a = 0; a < alive; ++a) {
        for (int bond = nUsed[a]; bond < maxB; ++bond) {
          dxs[static_cast<std::size_t>(bond * 8 + a)] = 0.0;
          dys[static_cast<std::size_t>(bond * 8 + a)] = 0.0;
          dzs[static_cast<std::size_t>(bond * 8 + a)] = 0.0;
        }
      }
      for (int a = alive; a < 8; ++a) {
        nUsed[a] = 0;
      }
      double tileQl[8] = {};
      double tileQ6[8] = {};
      // q4 and q6 share this shell. A second call would rebuild the cutoff.
      const bool also6 = q6out != nullptr && orderL == 4;
      const double pre6 = 4.0 * pi / 13.0;
      if (maxB > 0) {
        seams::ylm::ylmLocalQl(orderL, dxs.data(), dys.data(), dzs.data(), maxB, nUsed,
                               prefactor, tileQl);
        if (also6) {
          seams::ylm::ylmLocalQl(6, dxs.data(), dys.data(), dzs.data(), maxB, nUsed, pre6,
                                 tileQ6);
        }
      }
      for (int a = 0; a < alive; ++a) {
        result.ql[static_cast<std::size_t>(begin + a)] = tileQl[a];
        if (also6) {
          (*q6out)[static_cast<std::size_t>(begin + a)] = tileQ6[a];
        }
      }
    }
                          });
  } else {
    // Only the general kernel materializes the harmonic rows. Each
    // tile fills its rows, including zeros for an excluded species.
    const auto need = static_cast<std::size_t>(n) * static_cast<std::size_t>(width);
    if (scratch.qlm.size() < need) {
      scratch.qlm.resize(need);
    }
    const int nTiles = (n + 7) / 8;
    seams::RegionErrors errors;
#ifdef SEAMS_HAS_OPENMP
#pragma omp parallel for schedule(static) if (parallel)
#endif
  for (int tile = 0; tile < nTiles; ++tile) {
    errors.run([&] {
      const int begin = tile * 8;
      const int end = std::min(begin + 8, n);
      // Four bonds on eight atoms: the harmonics stay in SoA and one
      // blocked transpose writes each atom row. A per-bond lane
      // transpose was the cost this replaces.
      bool rows = math.plain() && end - begin == 8 && (orderL == 4 || orderL == 6);
      alignas(64) double dxs[32];
      alignas(64) double dys[32];
      alignas(64) double dzs[32];
      for (int a = 0; rows && a < 8; ++a) {
        const int i = begin + a;
        if (!uniform && yCloud.pts[static_cast<std::size_t>(i)].type != typeI) {
          rows = false;
          break;
        }
        const int left = offsets[static_cast<std::size_t>(i)];
        const int right = offsets[static_cast<std::size_t>(i) + 1];
        if (right - left != 4) {
          rows = false;
          break;
        }
        const double xi = scratch.xyz[static_cast<std::size_t>(3 * i)];
        const double yi = scratch.xyz[static_cast<std::size_t>(3 * i) + 1];
        const double zi = scratch.xyz[static_cast<std::size_t>(3 * i) + 2];
        for (int p = 0; p < 4; ++p) {
          const int j = cols[static_cast<std::size_t>(left + p)];
          double dx, dy, dz;
          if (tilt) {
            tiltDelta(xi, yi, zi, j, dx, dy, dz);
          } else {
            dx = xi - scratch.xyz[static_cast<std::size_t>(3 * j)];
            dy = yi - scratch.xyz[static_cast<std::size_t>(3 * j) + 1];
            dz = zi - scratch.xyz[static_cast<std::size_t>(3 * j) + 2];
            if (dx > hx) dx -= Lx;
            else if (dx < -hx) dx += Lx;
            if (dy > hy) dy -= Ly;
            else if (dy < -hy) dy += Ly;
            if (dz > hz) dz -= Lz;
            else if (dz < -hz) dz += Lz;
          }
          if (!(seams::vec3::squared(dx, dy, dz) > 0.0)) {
            rows = false;
            break;
          }
          dxs[p * 8 + a] = dx;
          dys[p * 8 + a] = dy;
          dzs[p * 8 + a] = dz;
        }
      }
      if (rows) {
        double *row = scratch.qlm.data() +
                      static_cast<std::size_t>(begin) * static_cast<std::size_t>(width);
        rows = seams::ylm::ylmSumRows4(orderL, dxs, dys, dzs, row, width, nKeep);
        if (rows) {
          constexpr double inv = 0.25;
          for (int a = 0; a < 8; ++a) {
            double *dst = row + static_cast<std::size_t>(a) * static_cast<std::size_t>(width);
            for (int m = 0; m < nKeep; ++m) {
              dst[2 * m] *= inv;
              dst[2 * m + 1] *= inv;
            }
            result.ql[static_cast<std::size_t>(begin + a)] =
                rgsafemath::sqrt_inline(prefactor * rowPower(dst, nKeep, mirror));
          }
        }
      }
      if (rows) {
        return;
      }
      for (int i = begin; i < end; ++i) {
      double *dst = scratch.qlm.data() + static_cast<std::size_t>(i) * static_cast<std::size_t>(width);
      std::fill_n(dst, width, 0.0);
      const bool live = uniform || yCloud.pts[static_cast<std::size_t>(i)].type == typeI;
      if (!live) {
        continue;
      }
      const int a = offsets[static_cast<std::size_t>(i)];
      const int b = offsets[static_cast<std::size_t>(i) + 1];
      const double xi = scratch.xyz[static_cast<std::size_t>(3 * i)];
      const double yi = scratch.xyz[static_cast<std::size_t>(3 * i) + 1];
      const double zi = scratch.xyz[static_cast<std::size_t>(3 * i) + 2];
      double xs[8], ys[8], zs[8], re[8 * 13], im[8 * 13];
      int filled = 0;
      seams::harmonics::BondSum bonds(dst, width, b - a, math.sum);
      const auto flush = [&]() {
        if (filled == 0) {
          return;
        }
        seams::ylm::ylmBatch(orderL, xs, ys, zs, filled, re, im);
        for (int bond = 0; bond < filled; bond++) {
          const double *yr = re + static_cast<std::size_t>(bond) * static_cast<std::size_t>(nComp);
          const double *yi = im + static_cast<std::size_t>(bond) * static_cast<std::size_t>(nComp);
          bonds.add(yr, yi);
        }
        filled = 0;
      };
      for (int p = a; p < b; p++) {
        const int j = cols[static_cast<std::size_t>(p)];
        double dx, dy, dz;
        if (tilt) {
          tiltDelta(xi, yi, zi, j, dx, dy, dz);
        } else {
          dx = xi - scratch.xyz[static_cast<std::size_t>(3 * j)];
          dy = yi - scratch.xyz[static_cast<std::size_t>(3 * j) + 1];
          dz = zi - scratch.xyz[static_cast<std::size_t>(3 * j) + 2];
          if (dx > hx) dx -= Lx;
          else if (dx < -hx) dx += Lx;
          if (dy > hy) dy -= Ly;
          else if (dy < -hy) dy += Ly;
          if (dz > hz) dz -= Lz;
          else if (dz < -hz) dz += Lz;
        }
        if (!(seams::vec3::squared(dx, dy, dz) > 0.0)) {
          continue;
        }
        xs[filled] = dx;
        ys[filled] = dy;
        zs[filled] = dz;
        if (++filled == 8) {
          flush();
        }
      }
      flush();
      bonds.finish();
      const double power = math.plain() ? rowPower(dst, nKeep, mirror) : math.power(dst, width);
      result.ql[static_cast<std::size_t>(i)] = rgsafemath::sqrt_inline(prefactor * power);
      }
    });
  }
  errors.rethrow();
  }
  if (invariants && (orderL == 4 || orderL == 6)) {
    result.wl.assign(static_cast<std::size_t>(n), 0.0);
#ifdef SEAMS_HAS_OPENMP
#pragma omp parallel for schedule(static) if (parallel)
#endif
    for (int i = 0; i < n; i++) {
      const double *row = scratch.qlm.data() +
                          static_cast<std::size_t>(i) * static_cast<std::size_t>(width);
      result.wl[static_cast<std::size_t>(i)] = seams::wigner::hatW(orderL, row);
    }
  }
  const auto tYlm = std::chrono::steady_clock::now();
  if (average) {
    seams::RegionErrors averageErrors;
#ifdef SEAMS_HAS_OPENMP
#pragma omp parallel for schedule(static) if (parallel)
#endif
    for (int i = 0; i < n; i++) {
      averageErrors.run([&] {
        const int a = offsets[static_cast<std::size_t>(i)];
        const int b = offsets[static_cast<std::size_t>(i) + 1];
        double acc[26];
        math.neighbourMean(acc, width, scratch.qlm.data(), i, cols.data(), a, b);
        const double power = math.plain() ? rowPower(acc, nKeep, mirror) : math.power(acc, width);
        result.qlBar[static_cast<std::size_t>(i)] = rgsafemath::sqrt_inline(prefactor * power);
      });
    }
    averageErrors.rethrow();
  }
  const auto tEnd = std::chrono::steady_clock::now();
  {
    auto &stages = lastQlCutoffStages();
    stages.list = std::chrono::duration<double>(tCsr - t0).count();
    stages.ql = std::chrono::duration<double>(tEnd - tCsr).count();
    stages.set = true;
  }
  if (timing) {
    const auto ms = [](auto a, auto b) {
      return std::chrono::duration<double, std::milli>(b - a).count();
    };
    std::cerr << "ql-csr l=" << orderL << " n=" << n << " L=" << Lx
              << " pairs=" << cols.size() << " team=" << seams::teamFor(n)
              << " pre_ms=" << ms(tIn, t0) << " csr_ms=" << ms(t0, tCsr)
              << " ylm_ms=" << ms(tCsr, tYlm)
              << " bar_ms=" << ms(tYlm, tEnd) << "\n";
  }
  return result;
}

bool pairedOrders(const molSys::PointCloud<molSys::Point<double>, double> &cloud,
                  double cutoff, int typeI, bool bar4, bool bar6,
                  SteinhardtQl &q4, SteinhardtQl &q6) {
  // The plain local kernel writes both orders in one tile. The
  // general kernel shares the geometry while keeping each order's
  // harmonic rows, reduction and averaging policy independent.
  SteinhardtQl a6;
  auto *local6 = !bar4 && !bar6 ? &a6.ql : nullptr;
  SteinhardtQl a4 = cutoffSolid(cloud, cutoff, 4, typeI, bar4, false, local6);
  if (a4.ql.empty()) {
    return false;
  }
  if (a6.ql.empty()) {
    a6 = cutoffSolid(cloud, cutoff, 6, typeI, bar6, false, nullptr, false);
    if (a6.ql.empty()) {
      return false;
    }
  }
  q4 = std::move(a4);
  q6 = std::move(a6);
  return true;
}

} // namespace

bool localCutoffQ4Q6(
    const molSys::PointCloud<molSys::Point<double>, double> &yCloud, double cutoff,
    int typeI, std::vector<double> &q4, std::vector<double> &q6) {
  SteinhardtQl a4, a6;
  if (!pairedOrders(yCloud, cutoff, typeI, false, false, a4, a6)) {
    return false;
  }
  q4 = std::move(a4.ql);
  q6 = std::move(a6.ql);
  return true;
}

bool steinhardtQ4Q6Cutoff(
    const molSys::PointCloud<molSys::Point<double>, double> &yCloud, double cutoff,
    int typeI, bool average, SteinhardtQl &q4, SteinhardtQl &q6) {
  if (!pairedOrders(yCloud, cutoff, typeI, average, average, q4, q6)) {
    return false;
  }
  // The public C++ result includes zero-filled unrequested columns.
  q6.qlBar.resize(q6.ql.size());
  return true;
}

void q4q6Columns(const molSys::PointCloud<molSys::Point<double>, double> &cloud,
                 double cutoff, int typeI, bool bar4, bool bar6,
                 SteinhardtQl &q4, SteinhardtQl &q6) {
  if (!pairedOrders(cloud, cutoff, typeI, bar4, bar6, q4, q6)) {
    q4 = steinhardtQlCutoff(cloud, cutoff, 4, typeI, bar4);
    q6 = steinhardtQlCutoff(cloud, cutoff, 6, typeI, bar6);
  }
}

QlCutoffStages &lastQlCutoffStages() {
  thread_local QlCutoffStages stages;
  return stages;
}

namespace {

SteinhardtQl cutoffOrder(
    const molSys::PointCloud<molSys::Point<double>, double> &yCloud, double cutoff,
    int orderL, int typeI, bool average, bool invariants, const FullCutoff *listed) {
  lastQlCutoffStages() = {};
  const seams::CallerOnly alone(seams::solo::orderCutoff(
      {yCloud, {&typeI, 1}}, cutoff, orderL, !average && !invariants));
  // One session for the whole call: the regions after the neighbour
  // search run at the width it chose.
  const seams::PinSession placed;
  if ((orderL == 3 || orderL == 4 || orderL == 6) &&
      (yCloud.box.size() == 3 || yCloud.box.size() >= 6) && yCloud.nop > 0 &&
      cutoff > 0.0) {
    SteinhardtQl fast =
        cutoffSolid(yCloud, cutoff, orderL, typeI, average, invariants, nullptr, true, listed);
    if (!fast.ql.empty()) {
      return fast;
    }
  }
  SteinhardtQl result;
  result.ql.assign(static_cast<std::size_t>(std::max(yCloud.nop, 0)), 0.0);
  result.qlBar.assign(result.ql.size(), 0.0);
  if (orderL != 3 && orderL != 4 && orderL != 6 && orderL != 8 && orderL != 12) {
    return result;
  }
  if (yCloud.nop <= 0 || !(cutoff > 0.0)) {
    return result;
  }

  std::vector<int> subset;
  subset.reserve(static_cast<std::size_t>(yCloud.nop));
  for (int i = 0; i < yCloud.nop; ++i) {
    if (yCloud.pts[static_cast<std::size_t>(i)].type == typeI) {
      subset.push_back(i);
    }
  }
  std::vector<int> offsets;
  std::vector<int> cols;
  const bool have = nneigh::orthoFullCsr(yCloud, &subset, cutoff, offsets, cols);
  if (!have) {
    const auto rows = nneigh::neighListO(cutoff, yCloud, typeI);
    result = steinhardtQl(yCloud, rows, orderL);
    if (!average) {
      std::fill(result.qlBar.begin(), result.qlBar.end(), 0.0);
    }
    return result;
  }

  NeighbourCSR g;
  g.nop = yCloud.nop;
  g.offsets = std::move(offsets);
  g.cols = std::move(cols);
  g.dr.assign(g.cols.size() * 3, 0.0);
  const gen::FracBox frame = gen::makeFracBox(yCloud);
  seams::RegionErrors errors;
#ifdef SEAMS_HAS_OPENMP
  const bool useThreads = teamRuns();
#pragma omp parallel for schedule(static) if (useThreads)
#endif
  for (int i = 0; i < g.nop; ++i) {
    errors.run([&] {
      const int a = g.offsets[static_cast<std::size_t>(i)];
      const int b = g.offsets[static_cast<std::size_t>(i) + 1];
      for (int k = a; k < b; ++k) {
        const int j = g.cols[static_cast<std::size_t>(k)];
        const auto &pj = yCloud.pts[static_cast<std::size_t>(j)];
        const auto d = gen::relDistFromPoint(frame, yCloud, i, pj.x, pj.y, pj.z);
        g.dr[static_cast<std::size_t>(3 * k)] = d[0];
        g.dr[static_cast<std::size_t>(3 * k + 1)] = d[1];
        g.dr[static_cast<std::size_t>(3 * k + 2)] = d[2];
      }
    });
  }
  errors.rethrow();

  const int nComp = 2 * orderL + 1;
  std::vector<double> qlm(static_cast<std::size_t>(g.nop) * static_cast<std::size_t>(nComp) * 2,
                          0.0);
#ifdef SEAMS_HAS_OFFLOAD
  if (average && orderL != 12 && wantOffload()) {
    runOffload(g, orderL, qlm, result.ql, result.qlBar);
    return result;
  }
#endif
  runPass1(g, orderL, 0, g.nop, qlm);
  if (!average) {
    localQlOnly(g, orderL, qlm, result.ql);
    return result;
  }
  runPass2(g, orderL, 0, g.nop, qlm, result.ql, result.qlBar);
  return result;
}

} // namespace

SteinhardtQl steinhardtQlCutoff(
    const molSys::PointCloud<molSys::Point<double>, double> &yCloud, double cutoff,
    int orderL, int typeI, bool average, bool invariants) {
  return cutoffOrder(yCloud, cutoff, orderL, typeI, average, invariants, nullptr);
}

SteinhardtQl q6FromFullCsr(
    const molSys::PointCloud<molSys::Point<double>, double> &cloud, double cutoff,
    int typeI, const std::vector<int> &offsets, const std::vector<int> &cols) {
  const FullCutoff rows{offsets, cols};
  return cutoffOrder(cloud, cutoff, 6, typeI, true, false, &rows);
}

SteinhardtQl steinhardtQlMutual(
    const molSys::PointCloud<molSys::Point<double>, double> &yCloud, int k,
    double candidateCutoff, int typeI, int orderL) {
  const seams::CallerOnly alone(seams::solo::orderNearest({yCloud, {&typeI, 1}}, k));
  const seams::PinSession placed;
  const int n = yCloud.nop;
  if (n <= 0 || k <= 0 || k > 32 ||
      (orderL != 3 && orderL != 4 && orderL != 6)) {
    const auto rows =
        nneigh::kNearestNeighbourList(yCloud, std::max(k, 0), candidateCutoff, typeI, true);
    return steinhardtQl(yCloud, rows, orderL);
  }

  const bool timing = std::getenv("SEAMS_QL_TIME") != nullptr;
  const auto t0 = std::chrono::steady_clock::now();
  // Repeated frames of one size reuse the buffers. The benchmark calls
  // this once per sample; allocating the q_lm row every time was visible.
  struct Scratch {
    std::vector<double> xyz;
    std::vector<int> nom;
    std::vector<int> nkeep;
    std::vector<int> neigh;
    std::vector<double> qlm;
    int n = -1;
    int k = -1;
    int orderL = -1;
  };
  // One per calling thread, so calls on different frames can overlap. The
  // reference is what OpenMP regions below see, so the team shares the
  // caller's buffers rather than each worker getting its own.
  thread_local Scratch scratchStore;
  Scratch &scratch = scratchStore;
  if (scratch.n != n || scratch.k != k || scratch.orderL != orderL) {
    scratch.nkeep.assign(static_cast<std::size_t>(n), 0);
    scratch.neigh.assign(static_cast<std::size_t>(n) * static_cast<std::size_t>(k), -1);
    scratch.qlm.assign(static_cast<std::size_t>(n) * static_cast<std::size_t>(2 * (2 * orderL + 1)),
                       0.0);
    scratch.n = n;
    scratch.k = k;
    scratch.orderL = orderL;
  }
  nneigh::kNearestPacked(yCloud, k, candidateCutoff, typeI, scratch.xyz, scratch.nom);
  std::vector<double> &xyz = scratch.xyz;
  std::vector<int> &nom = scratch.nom;
  std::vector<int> &nkeep = scratch.nkeep;
  std::vector<int> &neigh = scratch.neigh;
  std::vector<double> &qlm = scratch.qlm;
  const auto tNom = std::chrono::steady_clock::now();

  const int nComp = 2 * orderL + 1;
  const int width = 2 * nComp;
  const seams::harmonics::Arithmetic math;
  constexpr double pi = 3.14159265358979323846;
  const double prefactor = 4.0 * pi / (2.0 * orderL + 1.0);
  SteinhardtQl result;
  result.ql.assign(static_cast<std::size_t>(n), 0.0);
  result.qlBar.assign(static_cast<std::size_t>(n), 0.0);
  const gen::FracBox frame = gen::makeFracBox(yCloud);
  const bool ortho = frame.ok && !frame.triclinic;
  seams::RegionErrors errors;
#ifdef SEAMS_HAS_OPENMP
  const bool useThreads = teamRuns();
#pragma omp parallel for schedule(static) if (useThreads)
#endif
  for (int i = 0; i < n; i++) {
    errors.run([&] {
      int seen[32];
      int count = 0;
      const int *row = nom.data() + static_cast<std::size_t>(i) * static_cast<std::size_t>(k);
      const double xi = xyz[static_cast<std::size_t>(3 * i)];
      const double yi = xyz[static_cast<std::size_t>(3 * i) + 1];
      const double zi = xyz[static_cast<std::size_t>(3 * i) + 2];
      double dxs[32];
      double dys[32];
      double dzs[32];
      for (int t = 0; t < k; t++) {
        const int j = row[t];
        if (j < 0 || j >= n || j == i || !rowLists(nom.data(), k, j, i)) {
          continue;
        }
        bool dup = false;
        for (int s = 0; s < count; s++) {
          if (seen[s] == j) {
            dup = true;
            break;
          }
        }
        if (dup) {
          continue;
        }
        const double xj = xyz[static_cast<std::size_t>(3 * j)];
        const double yj = xyz[static_cast<std::size_t>(3 * j) + 1];
        const double zj = xyz[static_cast<std::size_t>(3 * j) + 2];
        double dx, dy, dz;
        if (ortho) {
          dx = rgsafemath::nearest_period_inline(xi - xj, frame.lx);
          dy = rgsafemath::nearest_period_inline(yi - yj, frame.ly);
          dz = rgsafemath::nearest_period_inline(zi - zj, frame.lz);
        } else {
          const auto image = gen::exactDelta(frame, xi, yi, zi, xj, yj, zj);
          dx = image[0];
          dy = image[1];
          dz = image[2];
        }
        if (!(seams::vec3::squared(dx, dy, dz) > 0.0)) {
          continue;
        }
        seen[count] = j;
        dxs[count] = dx;
        dys[count] = dy;
        dzs[count] = dz;
        ++count;
      }
      nkeep[static_cast<std::size_t>(i)] = count;
      int *dstN = neigh.data() + static_cast<std::size_t>(i) * static_cast<std::size_t>(k);
      for (int s = 0; s < count; s++) {
        dstN[s] = seen[s];
      }
      double *dst = qlm.data() + static_cast<std::size_t>(i) * static_cast<std::size_t>(width);
      // The row is reused across calls. A leftover harmonic would be added
      // to this frame.
      std::fill_n(dst, width, 0.0);
      if (count == 0) {
        return;
      }
      double re[32 * 13];
      double im[32 * 13];
      seams::ylm::ylmBatch(orderL, dxs, dys, dzs, count, re, im);
      seams::harmonics::BondSum bonds(dst, width, count, math.sum);
      for (int b = 0; b < count; b++) {
        const double *yr = re + static_cast<std::size_t>(b) * static_cast<std::size_t>(nComp);
        const double *imag = im + static_cast<std::size_t>(b) * static_cast<std::size_t>(nComp);
        bonds.add(yr, imag);
      }
      bonds.finish();
      result.ql[static_cast<std::size_t>(i)] =
          rgsafemath::sqrt_inline(prefactor * math.complexPower(dst, width));
    });
  }
  errors.rethrow();
  const auto tY = std::chrono::steady_clock::now();
#ifdef SEAMS_HAS_OPENMP
#pragma omp parallel for schedule(static) if (useThreads)
#endif
  for (int i = 0; i < n; i++) {
    const int count = nkeep[static_cast<std::size_t>(i)];
    if (count == 0) {
      result.qlBar[static_cast<std::size_t>(i)] = result.ql[static_cast<std::size_t>(i)];
      continue;
    }
    errors.run([&] {
      const int *nb = neigh.data() + static_cast<std::size_t>(i) * static_cast<std::size_t>(k);
      double bar[26];
      math.neighbourMean(bar, width, qlm.data(), i, nb, 0, count);
      result.qlBar[static_cast<std::size_t>(i)] =
          rgsafemath::sqrt_inline(prefactor * math.complexPower(bar, width));
    });
  }
  errors.rethrow();
  if (timing) {
    const auto ms = [](auto a, auto b) {
      return std::chrono::duration<double, std::milli>(b - a).count();
    };
    const auto tEnd = std::chrono::steady_clock::now();
    std::cerr << "ql-stages l=" << orderL << " n=" << n << " nom_ms=" << ms(t0, tNom)
              << " ylm_ms=" << ms(tNom, tY) << " bar_ms=" << ms(tY, tEnd) << "\n";
  }
  return result;
}

void writeSteinhardtQlm(const molSys::PointCloud<molSys::Point<double>, double> &yCloud,
                        const std::vector<std::vector<int>> &nList, int orderL,
                        std::vector<double> &qlm, const std::vector<char> *which) {
  const int width = steinhardtQlmWidth(orderL);
  qlm.assign(static_cast<std::size_t>(std::max(yCloud.nop, 0)) * static_cast<std::size_t>(width),
             0.0);
  if (yCloud.nop <= 0 || (orderL != 3 && orderL != 4 && orderL != 6 && orderL != 8 &&
                          orderL != 12)) {
    return;
  }
  const seams::CallerOnly alone(seams::solo::orderRows(nList));
  const NeighbourCSR graph = flatten(yCloud, nList);
  if (orderL == 12) {
    runPass1(graph, orderL, 0, graph.nop, qlm);
    if (which != nullptr) {
      for (int i = 0; i < graph.nop; i++) {
        if (static_cast<int>(which->size()) <= i || (*which)[static_cast<std::size_t>(i)] == 0) {
          std::fill_n(qlm.begin() + static_cast<std::ptrdiff_t>(i * width), width, 0.0);
        }
      }
    }
    return;
  }
  runPass1Mask(graph, orderL, qlm, which);
}

void readSteinhardtQl(const molSys::PointCloud<molSys::Point<double>, double> &yCloud,
                      const std::vector<std::vector<int>> &nList, int orderL,
                      const std::vector<double> &qlm, std::vector<double> &ql,
                      std::vector<double> &qlBar, const std::vector<char> *which) {
  if (static_cast<int>(ql.size()) != yCloud.nop ||
      static_cast<int>(qlBar.size()) != yCloud.nop) {
    ql.assign(static_cast<std::size_t>(std::max(yCloud.nop, 0)), 0.0);
    qlBar.assign(ql.size(), 0.0);
  }
  if (yCloud.nop <= 0 || (orderL != 3 && orderL != 4 && orderL != 6 &&
                          orderL != 8 && orderL != 12)) {
    return;
  }
  const seams::CallerOnly alone(seams::solo::orderRows(nList));
  const NeighbourCSR graph = flatten(yCloud, nList);
  runPass2Mask(graph, orderL, qlm, ql, qlBar, which);
}

#ifdef SEAMS_HAS_MPI
AnalysisPhases gQ6Phases;

namespace {

const std::vector<std::vector<int>> &qRows(
    const molSys::PointCloud<molSys::Point<double>, double> &cloud, double cutoff,
    const std::vector<char> &owned) {
  bool single = true;
  for (const char flag : owned) {
    if (!flag) {
      single = false;
      break;
    }
  }
  thread_local std::vector<std::vector<int>> window;
  if (nneigh::blockWindowRows(cloud, cutoff, single ? nullptr : &owned, window)) {
    return window;
  }
  if (single || cloud.nop < 40000) {
    if (!nneigh::refillNeighListO(cutoff, cloud, 1, window)) {
      window = nneigh::neighListO(cutoff, cloud, 1);
    }
  } else {
    window = nneigh::reusedShellList(cutoff, cloud, &owned);
  }
  return window;
}

struct Q6During {
  double cutoff = 3.5;
  int orderL = 6;
  std::vector<char> interior;
  std::vector<double> qlm;
  std::vector<std::vector<int>> rows;
  NeighbourCSR graph;
  bool ran = false;
};

Q6During gQ6;

void duringQ6Halo(void *) {
  const auto t0 = std::chrono::steady_clock::now();
  auto &work = seams::domain::gatheredWork();
  bool single = true;
  for (const char flag : work.share.owned) {
    if (!flag) {
      single = false;
      break;
    }
  }
  if (!nneigh::blockWindowRows(work.cloud, gQ6.cutoff, single ? nullptr : &work.share.owned,
                               gQ6.rows)) {
    gQ6.rows = qRows(work.cloud, gQ6.cutoff, work.share.owned);
  }
  gQ6Phases.rebuildMs =
      std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
  const auto pass0 = std::chrono::steady_clock::now();
  const seams::CallerOnly alone(seams::solo::orderRows(gQ6.rows));
  gQ6.graph = flatten(work.cloud, gQ6.rows);
  const int width = steinhardtQlmWidth(gQ6.orderL);
  gQ6.qlm.assign(static_cast<std::size_t>(gQ6.graph.nop) * static_cast<std::size_t>(width), 0.0);
  runPass1Mask(gQ6.graph, gQ6.orderL, gQ6.qlm, &work.share.owned);
  gQ6Phases.computeMs =
      std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - pass0).count();
  gQ6.ran = true;
}

} // namespace

SteinhardtQl distributedSteinhardt(
    const molSys::PointCloud<molSys::Point<double>, double> &full, double cutoff, int orderL,
    MPI_Comm comm) {
  setSteinhardtAtomSplit(false);
  SteinhardtQl result;
  result.ql.assign(static_cast<std::size_t>(std::max(full.nop, 0)), 0.0);
  result.qlBar.assign(result.ql.size(), 0.0);
  int nRanks = 1;
  MPI_Comm_size(comm, &nRanks);
  if (nRanks <= 1) {
    const auto t0 = std::chrono::steady_clock::now();
    thread_local std::vector<std::vector<int>> held;
    if (!nneigh::refillNeighListO(cutoff, full, 1, held)) {
      held = nneigh::neighListO(cutoff, full, 1);
    }
    const auto &rows = held;
    const auto t1 = std::chrono::steady_clock::now();
    auto out = steinhardtQl(full, rows, orderL);
    const auto t2 = std::chrono::steady_clock::now();
    gQ6Phases.rebuildMs = std::chrono::duration<double, std::milli>(t1 - t0).count();
    gQ6Phases.computeMs = std::chrono::duration<double, std::milli>(t2 - t1).count();
    gQ6Phases.exchangeMs = 0;
    gQ6Phases.reduceMs = 0;
    return out;
  }
  gQ6Phases = {};
  gQ6.cutoff = cutoff;
  gQ6.orderL = orderL;
  gQ6.ran = false;
  seams::domain::setHaloHook(duringQ6Halo, nullptr);
  auto &work = seams::domain::gatherWork(full, cutoff, comm, seams::domain::kWorkQ6);
  const int width = steinhardtQlmWidth(orderL);
  const std::vector<std::vector<int>> &rows =
      gQ6.ran ? gQ6.rows : qRows(work.cloud, cutoff, work.share.owned);
  const seams::CallerOnly alone(seams::solo::orderRows(rows));
  if (!gQ6.ran) {
    const auto t0 = std::chrono::steady_clock::now();
    gQ6.graph = flatten(work.cloud, rows);
    gQ6Phases.rebuildMs =
        std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
  }
  const NeighbourCSR &graph = gQ6.graph;
  std::vector<double> qlm;
  if (gQ6.ran && static_cast<int>(gQ6.qlm.size()) == graph.nop * width) {
    qlm = std::move(gQ6.qlm);
  } else {
    const auto pass0 = std::chrono::steady_clock::now();
    qlm.assign(static_cast<std::size_t>(graph.nop) * static_cast<std::size_t>(width), 0.0);
    runPass1Mask(graph, orderL, qlm, &work.share.owned);
    gQ6Phases.computeMs =
        std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - pass0).count();
  }
  const auto exchange0 = std::chrono::steady_clock::now();
  seams::domain::postBoundaryValues(qlm.data(), width, comm);
  std::vector<char> interior(static_cast<std::size_t>(work.cloud.nop), 0);
  std::vector<char> boundary(interior.size(), 0);
#ifdef SEAMS_HAS_OPENMP
#pragma omp parallel for schedule(static) if (omp_get_max_threads() > 1)
#endif
  for (int i = 0; i < work.cloud.nop; i++) {
    if (!work.share.owned[static_cast<std::size_t>(i)]) {
      continue;
    }
    bool inside = true;
    const int begin = graph.offsets[static_cast<std::size_t>(i)];
    const int end = graph.offsets[static_cast<std::size_t>(i) + 1];
    for (int t = begin; t < end; t++) {
      const int j = graph.cols[static_cast<std::size_t>(t)];
      if (j < 0 || j >= work.cloud.nop || !work.share.owned[static_cast<std::size_t>(j)]) {
        inside = false;
        break;
      }
    }
    (inside ? interior : boundary)[static_cast<std::size_t>(i)] = 1;
  }
  std::vector<double> ql(static_cast<std::size_t>(graph.nop), 0.0);
  std::vector<double> qlBar(ql.size(), 0.0);
  const auto pass0 = std::chrono::steady_clock::now();
  runPass2Mask(graph, orderL, qlm, ql, qlBar, &interior);
  seams::domain::waitBoundaryValues();
  gQ6Phases.exchangeMs = seams::domain::takeValueCommMs();
  runPass2Mask(graph, orderL, qlm, ql, qlBar, &boundary);
  gQ6Phases.computeMs +=
      std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - pass0)
          .count();
  std::vector<double> effort(rows.size(), 0.0);
  for (std::size_t k = 0; k < rows.size() && k < work.share.owned.size(); k++) {
    if (work.share.owned[k]) {
      effort[k] = static_cast<double>(rows[k].size());
    }
  }
  // A sum over all ranks, so a rank without rows takes part too
  seams::domain::captureLocalWork(seams::domain::kWorkQ6, effort.data(),
                                  static_cast<int>(effort.size()), comm);
  const auto red0 = std::chrono::steady_clock::now();
  for (std::size_t k = 0; k < work.share.local.size(); k++) {
    if (!work.share.owned[k]) {
      continue;
    }
    const int frame = work.share.local[k];
    result.ql[static_cast<std::size_t>(frame)] = ql[k];
    result.qlBar[static_cast<std::size_t>(frame)] = qlBar[k];
  }
  gQ6Phases.reduceMs =
      std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - red0).count();
  return result;
}

AnalysisPhases lastSteinhardtPhases() { return gQ6Phases; }
#endif

} // namespace chill
