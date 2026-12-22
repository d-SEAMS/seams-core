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

#include <chill_offload.hpp>

#include <bop.hpp>
#include <generic.hpp>

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstdlib>
#include <utility>
#include <vector>

#ifdef SEAMS_HAS_OFFLOAD
#include <omp.h>
#endif

namespace {

constexpr int kL = 3;
constexpr int kM = 7;
constexpr int kNb = 4;
// Harmonics summed over a shell whose bonds cancel are rounding noise at or
// below this norm. correlationOf in bop.cpp has the same floor.
constexpr double kCancelledShell = 1e-12;

bool envOffload() {
  const char *v = std::getenv("SEAMS_OFFLOAD");
  return v != nullptr && v[0] != '\0' && !(v[0] == '0' && v[1] == '\0');
}

#ifdef SEAMS_HAS_OFFLOAD
#pragma omp declare target
#endif
void y3(double dx, double dy, double dz, double *re, double *im) {
  const double r = std::sqrt(dx * dx + dy * dy + dz * dz);
  if (!(r > 0.0)) {
    for (int m = 0; m < kM; ++m) {
      re[m] = 0.0;
      im[m] = 0.0;
    }
    return;
  }
  const double phi = std::atan2(dx, dy);
  // An arccosine of dz / r loses the tilt of a bond close to the z axis.
  const double s = std::sqrt(dx * dx + dy * dy) / r;
  const double c = dz / r;
  const double s2 = s * s;
  const double s3 = s2 * s;
  const double c2 = c * c;
  const double c3 = c2 * c;
  constexpr double pi = 3.14159265358979323846;
  const double n0 = 0.25 * std::sqrt(7.0 / pi);
  const double n1 = 0.125 * std::sqrt(21.0 / pi);
  const double n2 = 0.25 * std::sqrt(105.0 / (2.0 * pi));
  const double n3 = 0.125 * std::sqrt(35.0 / pi);
  const double amp0 = n0 * (5.0 * c3 - 3.0 * c);
  const double amp1 = n1 * s * (5.0 * c2 - 1.0);
  const double amp2 = n2 * s2 * c;
  const double amp3 = n3 * s3;
  const double cp = std::cos(phi);
  const double sp = std::sin(phi);
  const double c2p = cp * cp - sp * sp;
  const double s2p = 2.0 * cp * sp;
  const double c3p = cp * c2p - sp * s2p;
  const double s3p = sp * c2p + cp * s2p;
  // m = -3 .. +3 at slots 0..6. harmonicPair: Y_{-m} = amp * conj(phase^m),
  // Y_{+m} = ((m even) ? amp : -amp) * phase^m
  re[3] = amp0;
  im[3] = 0.0;
  re[2] = amp1 * cp;
  im[2] = -amp1 * sp;
  re[4] = -amp1 * cp;
  im[4] = -amp1 * sp;
  re[1] = amp2 * c2p;
  im[1] = -amp2 * s2p;
  re[5] = amp2 * c2p;
  im[5] = amp2 * s2p;
  re[0] = amp3 * c3p;
  im[0] = -amp3 * s3p;
  re[6] = -amp3 * c3p;
  im[6] = -amp3 * s3p;
}
#ifdef SEAMS_HAS_OFFLOAD
#pragma omp end declare target
#endif

int classifyAtom(int nstag, int neclip, int shell, const int *neigh,
                 const int *nstagN) {
  // The four bond counts were taken on the four nearest. The shell
  // count is every neighbour the caller put in the row.
  if (shell != 4) {
    return static_cast<int>(molSys::atom_state_type::water);
  }
  if (neclip == 0 && nstag == 4) {
    return static_cast<int>(molSys::atom_state_type::cubic);
  }
  if (neclip == 1 && nstag == 3) {
    return static_cast<int>(molSys::atom_state_type::hexagonal);
  }
  bool inter = false;
  if (nstag == 2) {
    for (int t = 0; t < 4; t++) {
      const int j = neigh[t];
      // A shell of four has already filled every slot with a cloud index.
      if (nstagN[j] > 2) {
        inter = true;
      }
    }
  }
  // One eclipsed bond and three staggered already returned as
  // hexagonal. The two counts come from one pass over four bonds, so
  // three staggered bonds that remain have no eclipsed bond.
  if (nstag == 3) {
    for (int t = 0; t < 4; t++) {
      const int j = neigh[t];
      if (nstagN[j] > 1) {
        inter = true;
      }
    }
  }
  if (inter) {
    return static_cast<int>(molSys::atom_state_type::interfacial);
  }
  // Four eclipsed bonds fill every slot, so none of them is staggered.
  if (neclip == 4) {
    return static_cast<int>(molSys::atom_state_type::clathrate);
  }
  if (neclip == 3) {
    return static_cast<int>(molSys::atom_state_type::interClathrate);
  }
  return static_cast<int>(molSys::atom_state_type::water);
}

} // namespace

bool chill::preferOffload() { return envOffload(); }

chill::ChillPlusResult chill::hostChillPlus(
    molSys::PointCloud<molSys::Point<double>, double> &yCloud,
    const std::vector<std::vector<int>> &nList) {
  chill::getCorrelPlus(yCloud, nList, false);
  chill::getIceTypePlusNoPrint(yCloud, nList, false);
  ChillPlusResult out;
  out.usedDevice = false;
  out.iceType.resize(static_cast<std::size_t>(yCloud.nop));
  for (int i = 0; i < yCloud.nop; i++) {
    out.iceType[static_cast<std::size_t>(i)] =
        static_cast<int>(yCloud.pts[static_cast<std::size_t>(i)].iceType);
  }
  return out;
}

chill::ChillPlusResult chill::specializedChillPlus(
    molSys::PointCloud<molSys::Point<double>, double> &yCloud,
    const std::vector<std::vector<int>> &nList) {
  ChillPlusResult out;
  const int n = yCloud.nop;
  out.iceType.assign(static_cast<std::size_t>(n),
                     static_cast<int>(molSys::atom_state_type::unclassified));
  if (n <= 0) {
    return out;
  }
  std::vector<int> neigh(static_cast<std::size_t>(n * kNb), -1);
  std::vector<int> nb(static_cast<std::size_t>(n), 0);
  std::vector<int> shell(static_cast<std::size_t>(n), 0);
  std::vector<double> bondDr(static_cast<std::size_t>(n * kNb * 3), 0.0);
  const gen::FracBox frame = gen::makeFracBox(yCloud);
  for (int i = 0; i < n; i++) {
    struct Cand {
      double d2;
      int j;
      double dx, dy, dz;
      bool operator<(const Cand &o) const {
        return d2 < o.d2 || (d2 == o.d2 && j < o.j);
      }
    };
    std::vector<Cand> cand;
    if (static_cast<std::size_t>(i) < nList.size()) {
      const auto &row = nList[static_cast<std::size_t>(i)];
      for (std::size_t t = 1; t < row.size(); t++) {
        const auto it = yCloud.idIndexMap.find(row[t]);
        if (it == yCloud.idIndexMap.end() || it->second == i) {
          continue;
        }
        const auto &pj = yCloud.pts[static_cast<std::size_t>(it->second)];
        const auto d = gen::relDistFromPoint(frame, yCloud, i, pj.x, pj.y, pj.z);
        const double d2 = d[0] * d[0] + d[1] * d[1] + d[2] * d[2];
        if (!(d2 > 0.0)) {
          continue;
        }
        cand.push_back({d2, it->second, d[0], d[1], d[2]});
      }
    }
    const std::size_t keep = std::min(static_cast<std::size_t>(kNb), cand.size());
    std::partial_sort(cand.begin(), cand.begin() + static_cast<std::ptrdiff_t>(keep),
                      cand.end());
    for (std::size_t t = 0; t < keep; t++) {
      const std::size_t slot = static_cast<std::size_t>(i * kNb) + t;
      neigh[slot] = cand[t].j;
      bondDr[slot * 3] = cand[t].dx;
      bondDr[slot * 3 + 1] = cand[t].dy;
      bondDr[slot * 3 + 2] = cand[t].dz;
    }
    nb[static_cast<std::size_t>(i)] = static_cast<int>(keep);
    shell[static_cast<std::size_t>(i)] = static_cast<int>(cand.size());
  }

  std::vector<double> qre(static_cast<std::size_t>(n * kM), 0.0);
  std::vector<double> qim(static_cast<std::size_t>(n * kM), 0.0);
  std::vector<int> nstag(static_cast<std::size_t>(n), 0);
  std::vector<int> neclip(static_cast<std::size_t>(n), 0);

  bool onDevice = false;
#ifdef SEAMS_HAS_OFFLOAD
  if (envOffload() && omp_get_num_devices() > 0) {
    onDevice = true;
  }
#endif
  out.usedDevice = onDevice;

  double *bondDrp = bondDr.data();
  int *neighp = neigh.data();
  int *nbp = nb.data();
  double *qrep = qre.data();
  double *qimp = qim.data();
  int *nstagp = nstag.data();
  int *neclipp = neclip.data();

#ifdef SEAMS_HAS_OFFLOAD
#pragma omp target teams distribute parallel for if (onDevice) \
    map(to : bondDrp[0 : n * kNb * 3], neighp[0 : n * kNb], nbp[0 : n]) \
    map(from : qrep[0 : n * kM], qimp[0 : n * kM])
#endif
#ifndef SEAMS_HAS_OFFLOAD
#ifdef SEAMS_HAS_OPENMP
#pragma omp parallel for
#endif
#endif
  for (int i = 0; i < n; i++) {
    double accRe[kM] = {};
    double accIm[kM] = {};
    const int nbi = nbp[i];
    for (int t = 0; t < nbi; t++) {
      const int j = neighp[i * kNb + t];
      if (j < 0 || j >= n) {
        continue;
      }
      const int base = (i * kNb + t) * 3;
      const double dx = bondDrp[base];
      const double dy = bondDrp[base + 1];
      const double dz = bondDrp[base + 2];
      double re[kM], im[kM];
      y3(dx, dy, dz, re, im);
      for (int m = 0; m < kM; m++) {
        accRe[m] += re[m];
        accIm[m] += im[m];
      }
    }
    const double inv = (nbi > 0) ? 1.0 / static_cast<double>(nbi) : 0.0;
    for (int m = 0; m < kM; m++) {
      qrep[i * kM + m] = accRe[m] * inv;
      qimp[i * kM + m] = accIm[m] * inv;
    }
  }

#ifdef SEAMS_HAS_OFFLOAD
#pragma omp target teams distribute parallel for if (onDevice) \
    map(to : qrep[0 : n * kM], qimp[0 : n * kM], neighp[0 : n * kNb], nbp[0 : n]) \
    map(from : nstagp[0 : n], neclipp[0 : n])
#endif
#ifndef SEAMS_HAS_OFFLOAD
#ifdef SEAMS_HAS_OPENMP
#pragma omp parallel for
#endif
#endif
  for (int i = 0; i < n; i++) {
    int ns = 0;
    int ne = 0;
    const int nbi = nbp[i];
    for (int t = 0; t < nbi; t++) {
      const int j = neighp[i * kNb + t];
      if (j < 0 || j >= n) {
        continue;
      }
      double dotR = 0.0, iN = 0.0, jN = 0.0;
      for (int m = 0; m < kM; m++) {
        const double qiR = qrep[i * kM + m];
        const double qiI = qimp[i * kM + m];
        const double qjR = qrep[j * kM + m];
        const double qjI = qimp[j * kM + m];
        dotR += qiR * qjR + qiI * qjI;
        iN += qiR * qiR + qiI * qiI;
        jN += qjR * qjR + qjI * qjI;
      }
      // The norms here are those of means over the bonds of a shell.
      const double ni = static_cast<double>(nbi);
      const double nj = static_cast<double>(nbp[j]);
      const bool noise =
          !(ni * ni * iN > kCancelledShell && nj * nj * jN > kCancelledShell);
      const double cij = noise ? 0.0 : dotR / std::sqrt(iN * jN);
      if (cij <= -0.8) {
        ++ns;
      } else if (cij >= -0.35 && cij <= 0.25) {
        ++ne;
      }
    }
    nstagp[i] = ns;
    neclipp[i] = ne;
  }

  for (int i = 0; i < n; i++) {
    out.iceType[static_cast<std::size_t>(i)] = classifyAtom(
        nstag[static_cast<std::size_t>(i)], neclip[static_cast<std::size_t>(i)],
        shell[static_cast<std::size_t>(i)],
        neigh.data() + static_cast<std::size_t>(i * kNb), nstag.data());
    yCloud.pts[static_cast<std::size_t>(i)].iceType =
        static_cast<molSys::atom_state_type>(
            out.iceType[static_cast<std::size_t>(i)]);
  }
  return out;
}

chill::ChillPlusResult chill::chillPlus(
    molSys::PointCloud<molSys::Point<double>, double> &yCloud,
    const std::vector<std::vector<int>> &nList) {
  if (preferOffload()) {
    return specializedChillPlus(yCloud, nList);
  }
  return hostChillPlus(yCloud, nList);
}
