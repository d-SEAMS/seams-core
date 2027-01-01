//-----------------------------------------------------------------------------------
// d-SEAMS - Deferred Structural Elucidation Analysis for Molecular Simulations
//
// Copyright (c) d-SEAMS developers
// SPDX-License-Identifier: MIT
//-----------------------------------------------------------------------------------

// Fixed-size shells. The ice label is the scale-free residual of the
// seventeen-atom shell after the optimal rotation and scale. The second
// shell is the atoms bonded to the tetrahedron. The rotation is the
// quaternion form of Kabsch used by polyhedral template matching
// (Kabsch 1976; Theobald 2005; Larsen, Schmidt, Schiotz 2016). The
// continuous shape measure is the scaled residual of Alvarez et al. 2005
// after that alignment (Pinsky and Avnir 1998).

#include <cpu_features.hpp>
#include <eigen_products.hpp>
#include <frame_fit.hpp>
#include <generic.hpp>
#include <ideal_shell.hpp>
#include <local_symmetry.hpp>
#include <ozaki.hpp>
#include <region_errors.hpp>
#include <rgsafemath.hpp>
#include <rgsafemath_geometry.hpp>
#include <shell_hot.hpp>
#include <team_run.hpp>
#include <vec3.hpp>

#include <Eigen/Dense>

#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstdio>
#include <cstddef>
#include <utility>
#include <vector>

#ifdef SEAMS_HAS_OPENMP
#include <omp.h>
#endif

namespace {

constexpr int kMaxN = 32;
constexpr double kBondLo = 2.35;
constexpr double kBondHi = 3.25;
constexpr double kShell = 5.6;
constexpr double kGrid = 2.8;
constexpr double kEclipsed = 0.90;

namespace geo = rgsafemath::geometry;

using seams::fit::dist2;

// Both centroids are independent of the pairing. Center each cloud once
// and keep the residuals of the best correspondence in these coordinates.
struct ShellFit {
  const int n;
  const seams::fit::Centers center;
  double fixed[kMaxN][3], mobile[kMaxN][3];
  int permutation[kMaxN];
  double rotation[3][3];
  double rmsd = 1e300;
  double worst = 0.0;

  ShellFit(const double templ[][3], const double env[][3], int count)
      : n(count), center(templ, env, n) {
    for (int i = 0; i < n; ++i) {
      for (int k = 0; k < 3; ++k) {
        fixed[i][k] = templ[i][k] - center.fixed[k];
        mobile[i][k] = env[i][k] - center.mobile[k];
      }
    }
  }

  void consider(const int *order) {
    double h[3][3] = {};
    for (int i = 0; i < n; ++i) {
      geo::add_outer3(h, mobile[order[i]], fixed[i]);
    }
    double turn[3][3];
    seams::fit::Spectrum(h).orthogonal(turn);
    // Measure the distances directly. Subtracting the powers would lose
    // the small residual of an almost exact fit.
    rgsafemath::Sum2 residual;
    double largest = 0.0;
    for (int i = 0; i < n; ++i) {
      double moved[3];
      geo::apply3(turn, mobile[order[i]], moved);
      const double d = dist2(fixed[i], moved);
      residual.add(d);
      largest = std::max(largest, d);
    }
    const double measured = rgsafemath::sqrt_inline(residual.value() / n);
    if (measured < rmsd) {
      rmsd = measured;
      worst = largest;
      std::copy_n(order, n, permutation);
      for (int i = 0; i < 3; ++i) {
        std::copy_n(turn[i], 3, rotation[i]);
      }
    }
  }
};

int hubOf(const double p[][3], int n) {
  int hub = 0;
  double best = 1e300;
  for (int i = 0; i < n; i++) {
    double sum = 0.0;
    for (int j = 0; j < n; j++) {
      sum += rgsafemath::sqrt_inline(dist2(p[i], p[j]));
    }
    if (sum < best) {
      best = sum;
      hub = i;
    }
  }
  return hub;
}

void nearest4(const double p[][3], int n, int hub, int out[4]) {
  int idx[kMaxN];
  double d[kMaxN];
  int m = 0;
  for (int j = 0; j < n; j++) {
    if (j == hub) {
      continue;
    }
    idx[m] = j;
    d[m] = dist2(p[hub], p[j]);
    m++;
  }
  for (int a = 0; a < 4 && a < m; a++) {
    int best = a;
    for (int b = a + 1; b < m; b++) {
      if (d[b] < d[best]) {
        best = b;
      }
    }
    std::swap(d[a], d[best]);
    std::swap(idx[a], idx[best]);
    out[a] = idx[a];
  }
}

int eclipsedCountPts(const double p[][3], int n, int hub, const int first[4],
                     double cosine, double *stored) {
  int count = 0;
  for (int a = 0; a < 4; a++) {
    const int ia = first[a];
    double u[3] = {p[ia][0] - p[hub][0], p[ia][1] - p[hub][1], p[ia][2] - p[hub][2]};
    const double un = seams::vec3::norm(u);
    if (!(un > 1e-8)) {
      continue;
    }
    u[0] /= un;
    u[1] /= un;
    u[2] /= un;
    double w[3][3];
    int nw = 0;
    for (int b = 0; b < 4; b++) {
      if (b == a) {
        continue;
      }
      const int ib = first[b];
      double v[3] = {p[ib][0] - p[hub][0], p[ib][1] - p[hub][1], p[ib][2] - p[hub][2]};
      rgsafemath::geometry::reject3(v, u, v);
      const double vn = seams::vec3::norm(v);
      if (vn < 1e-8) {
        continue;
      }
      w[nw][0] = v[0] / vn;
      w[nw][1] = v[1] / vn;
      w[nw][2] = v[2] / vn;
      nw++;
    }
    double outer[6][3];
    int no = 0;
    for (int j = 0; j < n && no < 6; j++) {
      if (j == hub || j == ia) {
        continue;
      }
      const double bond = dist2(p[ia], p[j]);
      if (bond < kBondLo * kBondLo || bond > kBondHi * kBondHi) {
        continue;
      }
      double v[3] = {p[j][0] - p[ia][0], p[j][1] - p[ia][1], p[j][2] - p[ia][2]};
      rgsafemath::geometry::reject3(v, u, v);
      const double vn = seams::vec3::norm(v);
      if (vn < 1e-8) {
        continue;
      }
      outer[no][0] = v[0] / vn;
      outer[no][1] = v[1] / vn;
      outer[no][2] = v[2] / vn;
      no++;
    }
    double mx = -1.0;
    for (int i = 0; i < nw; i++) {
      for (int j = 0; j < no; j++) {
        const double c = seams::vec3::dot(w[i], outer[j]);
        if (c > mx) {
          mx = c;
        }
      }
    }
    if (stored != nullptr) {
      stored[a] = mx;
    }
    if (mx > cosine) {
      count++;
    }
  }
  return count;
}

symm::Kind iceKindFromEclipsed(int nEcl) {
  if (nEcl == 0) {
    return symm::Kind::iceIc;
  }
  if (nEcl == 1) {
    return symm::Kind::iceIh;
  }
  return symm::Kind::iceIsd;
}

bool loadPoints(const Eigen::MatrixXd &m, double p[][3], int &n) {
  if (m.cols() != 3 || m.rows() < 1 || m.rows() > kMaxN || !m.allFinite()) {
    return false;
  }
  // Keep the origin out of the centroid and residual arithmetic.
  n = static_cast<int>(m.rows());
  for (int i = 0; i < n; ++i) {
    for (int k = 0; k < 3; ++k) {
      p[i][k] = m(i, k) - m(0, k);
    }
  }
  return true;
}

void loadEigen(const Eigen::MatrixXd &m, double p[][3]) {
  const int n = static_cast<int>(m.rows());
  for (int i = 0; i < n; i++) {
    p[i][0] = m(i, 0);
    p[i][1] = m(i, 1);
    p[i][2] = m(i, 2);
  }
}

bool matchRing(ShellFit &fit) {
  const int n = fit.n;
  // Use the pair with the largest area to set the polygon normal.
  double normal[3] = {};
  double bestArea = -1.0;
  for (int i = 0; i < n; i++) {
    for (int j = i + 1; j < n; j++) {
      double cross[3];
      geo::cross3(fit.mobile[i], fit.mobile[j], cross);
      const double area = geo::dot3(cross, cross);
      if (area > bestArea) {
        bestArea = area;
        std::copy_n(cross, 3, normal);
      }
    }
  }
  const double nn = rgsafemath::sqrt_inline(bestArea);
  if (!(nn > 1e-12)) {
    return false;
  }
  normal[0] /= nn;
  normal[1] /= nn;
  normal[2] /= nn;
  double axis[3] = {1, 0, 0};
  if (std::abs(normal[0]) > 0.9) {
    axis[0] = 0;
    axis[1] = 1;
  }
  double e1[3], e2[3];
  geo::cross3(axis, normal, e1);
  const double e1n = rgsafemath::sqrt_inline(geo::dot3(e1, e1));
  for (double &v : e1) {
    v /= e1n;
  }
  geo::cross3(normal, e1, e2);
  struct Ang {
    double a;
    int i;
  } order[kMaxN];
  double along[kMaxN];
  double across[kMaxN];
  double angles[kMaxN];
  for (int i = 0; i < n; i++) {
    along[i] = seams::vec3::dot(fit.mobile[i], e1);
    across[i] = seams::vec3::dot(fit.mobile[i], e2);
  }
  rgsafemath::atan2_certified_slice(across, along, angles, static_cast<std::size_t>(n));
  for (int i = 0; i < n; i++) {
    order[i] = {angles[i], i};
  }
  std::sort(order, order + n, [](const Ang &p, const Ang &q) { return p.a < q.a; });
  for (int dir = 0; dir < 2; dir++) {
    for (int shift = 0; shift < n; shift++) {
      int trial[kMaxN];
      for (int step = 0; step < n; step++) {
        const int slot = dir == 0 ? (shift + step) % n : (shift + n - step) % n;
        trial[step] = order[slot].i;
      }
      fit.consider(trial);
      // A ring has one cyclic class. The first overlay inside the noise is enough.
      if (fit.rmsd < 0.06) {
        return true;
      }
    }
  }
  return fit.rmsd < 1.0;
}

// The hub and its four nearest neighbours occupy rows 0 to 4 in every
// ice template. The remaining rows are the twelve outer neighbours.
void innerShell(const double env[][3], int n, int core[5]) {
  core[0] = hubOf(env, n);
  nearest4(env, n, core[0], core + 1);
}

void matchIce(const double env[][3], const double templ[][3], const int core[5], ShellFit &fit) {
  double inner[5][3];
  unsigned outer = (1u << fit.n) - 1;
  for (int i = 0; i < 5; ++i) {
    std::copy_n(env[core[i]], 3, inner[i]);
    outer &= ~(1u << core[i]);
  }
  const seams::fit::Centers center(templ, inner, 5);
  double h[3][3] = {};
  for (auto &row : inner) {
    for (int k = 0; k < 3; ++k) {
      row[k] -= center.mobile[k];
    }
  }
  // The ideal tetrahedron is centred on zero.
  for (int i = 1; i <= 4; ++i) {
    geo::add_outer3(h, inner[i], templ[i]);
  }
  double base[3][3];
  seams::fit::Spectrum(h).orthogonal(base);

  int order[4] = {1, 2, 3, 4};
  do {
    int trial[kMaxN] = {core[0]};
    for (int i = 0; i < 4; ++i) {
      trial[i + 1] = core[order[i]];
    }
    // Each order is a signed permutation of the axes of the first fit.
    // In the template, vertices 1 and k+2 share just one sign, positive
    // along axis k. Find their common axis and sign in the new order.
    double turn[3][3];
    for (int k = 0; k < 3; ++k) {
      const double *a = templ[order[0]], *b = templ[order[k + 1]];
      const int axis = a[0] == b[0] ? 0 : a[1] == b[1] ? 1 : 2;
      const double sign = a[axis] > 0.0 ? 1.0 : -1.0;
      for (int j = 0; j < 3; ++j) {
        turn[k][j] = sign * base[axis][j];
      }
    }
    unsigned available = outer;
    for (int i = 5; i < fit.n; ++i) {
      double target[3];
      geo::apply_transposed3(turn, templ[i], target);
      for (int k = 0; k < 3; ++k) {
        target[k] += center.mobile[k];
      }
      double best = 1e300;
      int chosen = -1;
      for (unsigned left = available; left; left &= left - 1) {
        const int j = std::countr_zero(left);
        const double d = dist2(target, env[j]);
        if (d < best) {
          best = d;
          chosen = j;
        }
      }
      if (chosen < 0) {
        break;
      }
      trial[i] = chosen;
      available &= ~(1u << chosen);
    }
    if (available == 0) {
      fit.consider(trial);
    }
  } while (std::next_permutation(order, order + 4));
}

void adjacency(const double p[][3], int n, std::array<int, 3> adj[], int &degFail) {
  degFail = 0;
  for (int i = 0; i < n; i++) {
    int m = 0;
    int nbr[8];
    double nd[8];
    for (int j = 0; j < n; j++) {
      if (i == j) {
        continue;
      }
      const double d = dist2(p[i], p[j]);
      if (d > kBondHi * kBondHi) {
        continue;
      }
      if (m < 8) {
        nbr[m] = j;
        nd[m] = d;
        m++;
      }
    }
    for (int a = 0; a < 3 && a < m; a++) {
      int best = a;
      for (int b = a + 1; b < m; b++) {
        if (nd[b] < nd[best]) {
          best = b;
        }
      }
      std::swap(nd[a], nd[best]);
      std::swap(nbr[a], nbr[best]);
    }
    if (m < 3) {
      degFail++;
      adj[i] = {-1, -1, -1};
      continue;
    }
    adj[i] = {nbr[0], nbr[1], nbr[2]};
  }
}

bool cageRecurse(const std::array<int, 3> adjE[], const std::array<int, 3> adjT[], int n,
                 int mapE[], int mapT[], int depth);

bool cageAssign(const std::array<int, 3> adjE[], const std::array<int, 3> adjT[], int n, int e,
                int t, int mapE[], int mapT[], int depth) {
  if (mapE[e] == t) {
    return cageRecurse(adjE, adjT, n, mapE, mapT, depth);
  }
  if (mapE[e] != -1 || mapT[t] != -1) {
    return false;
  }
  mapE[e] = t;
  mapT[t] = e;
  const bool ok = cageRecurse(adjE, adjT, n, mapE, mapT, depth + 1);
  if (!ok) {
    mapE[e] = -1;
    mapT[t] = -1;
  }
  return ok;
}

bool cageRecurse(const std::array<int, 3> adjE[], const std::array<int, 3> adjT[], int n,
                 int mapE[], int mapT[], int depth) {
  if (depth == n) {
    return true;
  }
  int e = -1;
  int freeN = 4;
  for (int i = 0; i < n; i++) {
    if (mapE[i] == -1) {
      continue;
    }
    int open = 0;
    for (int k = 0; k < 3; k++) {
      if (adjE[i][static_cast<std::size_t>(k)] >= 0 &&
          mapE[adjE[i][static_cast<std::size_t>(k)]] == -1) {
        open++;
      }
    }
    if (open > 0 && open < freeN) {
      freeN = open;
      e = i;
    }
  }
  if (e < 0) {
    for (int i = 0; i < n; i++) {
      if (mapE[i] == -1) {
        e = i;
        break;
      }
    }
    if (e < 0) {
      return true;
    }
    for (int t = 0; t < n; t++) {
      if (mapT[t] != -1) {
        continue;
      }
      if (cageAssign(adjE, adjT, n, e, t, mapE, mapT, depth)) {
        return true;
      }
    }
    return false;
  }
  const int t = mapE[e];
  int openE[3];
  int nOpenE = 0;
  for (int k = 0; k < 3; k++) {
    if (adjE[e][static_cast<std::size_t>(k)] >= 0 &&
        mapE[adjE[e][static_cast<std::size_t>(k)]] == -1) {
      openE[nOpenE++] = adjE[e][static_cast<std::size_t>(k)];
    }
  }
  int openT[3];
  int nOpenT = 0;
  for (int k = 0; k < 3; k++) {
    if (adjT[t][static_cast<std::size_t>(k)] >= 0 &&
        mapT[adjT[t][static_cast<std::size_t>(k)]] == -1) {
      openT[nOpenT++] = adjT[t][static_cast<std::size_t>(k)];
    }
  }
  if (nOpenE != nOpenT) {
    return false;
  }
  int order[3] = {0, 1, 2};
  do {
    bool ok = true;
    for (int i = 0; i < nOpenE; i++) {
      if (!cageAssign(adjE, adjT, n, openE[i], openT[order[i]], mapE, mapT, depth)) {
        ok = false;
        break;
      }
    }
    if (ok && cageRecurse(adjE, adjT, n, mapE, mapT, depth)) {
      return true;
    }
    for (int i = 0; i < nOpenE; i++) {
      const int ee = openE[i];
      const int tt = mapE[ee];
      if (tt >= 0 && mapT[tt] == ee) {
        // undo only the ones this call mapped, if the recurse failed after partial assign
      }
    }
  } while (std::next_permutation(order, order + nOpenE));
  return false;
}

bool matchCage(const double env[][3], const double templ[][3], ShellFit &fit) {
  const int n = fit.n;
  std::array<int, 3> adjE[kMaxN];
  std::array<int, 3> adjT[kMaxN];
  int failE = 0;
  int failT = 0;
  adjacency(env, n, adjE, failE);
  adjacency(templ, n, adjT, failT);
  if (failE > 0 || failT > 0) {
    return false;
  }
  for (int e0 = 0; e0 < n; e0++) {
    int neigh[3] = {adjE[e0][0], adjE[e0][1], adjE[e0][2]};
    int order[3] = {0, 1, 2};
    const int tNeigh[3] = {adjT[0][0], adjT[0][1], adjT[0][2]};
    do {
      int mapE[kMaxN];
      int mapT[kMaxN];
      for (int i = 0; i < n; i++) {
        mapE[i] = -1;
        mapT[i] = -1;
      }
      mapE[e0] = 0;
      mapT[0] = e0;
      bool seeded = true;
      for (int k = 0; k < 3; k++) {
        const int ee = neigh[order[k]];
        const int tt = tNeigh[k];
        if (mapE[ee] != -1 || mapT[tt] != -1) {
          seeded = false;
          break;
        }
        mapE[ee] = tt;
        mapT[tt] = ee;
      }
      if (!seeded) {
        continue;
      }
      if (!cageRecurse(adjE, adjT, n, mapE, mapT, 4)) {
        continue;
      }
      if (std::all_of(mapT, mapT + n, [](int value) { return value >= 0; })) {
        fit.consider(mapT);
        // One graph isomorphism is the cage. Further starts repeat it.
        if (fit.rmsd < 0.08) {
          return true;
        }
      }
    } while (std::next_permutation(order, order + 3));
  }
  return fit.rmsd < 0.5;
}

struct Grid {
  int nx = 1;
  int ny = 1;
  int nz = 1;
  double ax[3]{};
  double ay[3]{};
  double az[3]{};
  double inv[3][3]{};
  std::vector<int> head;
  std::vector<int> next;
  std::vector<double> px;
  std::vector<double> py;
  std::vector<double> pz;
};

} // namespace

namespace symm {

Overlay matchKernel(const Eigen::MatrixXd &environment) {
  Overlay out;
  double env[kMaxN][3];
  int n = 0;
  if (!loadPoints(environment, env, n)) {
    return out;
  }
  const Kind kinds[] = {Kind::iceIh, Kind::iceIc, Kind::iceIsd, Kind::cage512,
                        Kind::cage51262, Kind::cage51264, Kind::ring5, Kind::ring6};
  Kind chosen = Kind::iceIc;
  bool found = false;
  for (Kind kind : kinds) {
    if (idealShell(kind).rows() != n) {
      continue;
    }
    found = true;
    chosen = kind;
    break;
  }
  if (!found) {
    return out;
  }
  // Ice shells share one atom count. The eclipsed count selects which.
  int core[5] = {};
  if (n == 17) {
    innerShell(env, n, core);
    const int nEcl = eclipsedCountPts(env, n, core[0], core + 1, kEclipsed, nullptr);
    if (nEcl < 0 || nEcl > 2) {
      return out;
    }
    chosen = iceKindFromEclipsed(nEcl);
  }
  double templ[kMaxN][3];
  loadEigen(idealShell(chosen), templ);
  ShellFit fit(templ, env, n);
  bool ok = false;
  if (n == 5 || n == 6) {
    ok = matchRing(fit);
  } else if (n == 17) {
    matchIce(env, templ, core, fit);
    ok = fit.rmsd < 1.0;
  } else if (n == 20 || n == 24 || n == 28) {
    ok = matchCage(env, templ, fit);
  }
  if (!ok) {
    return out;
  }
  out.status = 0;
  out.kind = chosen;
  out.name = name(chosen);
  out.backend = "kernel";
  out.rmsd = fit.rmsd;
  out.hausdorff = rgsafemath::sqrt_inline(fit.worst);
  out.permutation.assign(fit.permutation, fit.permutation + n);
  for (int i = 0; i < 3; ++i) {
    for (int j = 0; j < 3; ++j) {
      out.rotation(i, j) = fit.rotation[i][j];
    }
    out.translation[i] = fit.center.fixed[i] - geo::dot3(fit.rotation[i], fit.center.mobile);
  }
  out.translation -= seams::eigen3::times(out.rotation, environment.row(0).transpose());
  return out;
}

int bondCosines(const Eigen::MatrixXd &environment, double out[4]) {
  double env[kMaxN][3];
  int n = 0;
  if (!loadPoints(environment, env, n)) {
    return -1;
  }
  const int hub = hubOf(env, n);
  int first[4];
  nearest4(env, n, hub, first);
  for (int k = 0; k < 4; k++) {
    out[k] = -2.0;
  }
  const int nBond = eclipsedCountPts(env, n, hub, first, 2.0, out);
  (void)nBond;
  int nFound = 0;
  for (int k = 0; k < 4; k++) {
    if (out[k] > -1.5) {
      nFound++;
    }
  }
  std::sort(out, out + 4, [](double a, double b) { return a > b; });
  return nFound;
}

double iceTemplateRmsd(const Eigen::MatrixXd &environment, Kind kind) {
  if (kind != Kind::iceIh && kind != Kind::iceIc && kind != Kind::iceIsd) {
    return -1.0;
  }
  double env[kMaxN][3];
  int n = 0;
  if (!loadPoints(environment, env, n) || n != 17) {
    return -1.0;
  }
  double templ[kMaxN][3];
  loadEigen(idealShell(kind), templ);
  int core[5];
  innerShell(env, n, core);
  ShellFit fit(templ, env, n);
  matchIce(env, templ, core, fit);
  return fit.rmsd < 10.0 ? fit.rmsd : -1.0;
}

double shapeMeasure(const Eigen::MatrixXd &environment) {
  const Overlay hit = matchKernel(environment);
  if (hit.status != 0) {
    return 100.0;
  }
  const Eigen::MatrixXd &ref = idealShell(hit.kind);
  const int n = static_cast<int>(ref.rows());
  const auto sum = seams::product::reduction();
  const auto product = seams::product::mode();
  using Shell = Eigen::Matrix<double, Eigen::Dynamic, 3, Eigen::ColMajor, kMaxN, 3>;
  Shell fixed = ref;
  Shell mobile(n, 3);
  // Work relative to a site in the shell to keep a common translation
  // out of the centroid sums. The permutation pairs rows of the two shells.
  const auto origin = environment.row(hit.permutation.front());
  for (int i = 0; i < n; ++i) {
    mobile.row(i) = environment.row(hit.permutation[static_cast<std::size_t>(i)]) - origin;
  }
  for (int k = 0; k < 3; ++k) {
    fixed.col(k).array() -= seams::product::reduce(fixed.col(k).data(), n, sum) / n;
    mobile.col(k).array() -= seams::product::reduce(mobile.col(k).data(), n, sum) / n;
  }
  Shell rotated(n, 3);
  for (int i = 0; i < n; ++i) {
    rotated.row(i) = seams::eigen3::times(hit.rotation, mobile.row(i)).transpose();
  }
  const auto dot = [n, product](const Shell &a, const Shell &b) {
    return seams::product::realDotValue(a.data(), b.data(), 3 * n, product);
  };
  const double gp = dot(fixed, fixed);
  const double gq = dot(rotated, rotated);
  if (!(gp > 0.0) || !(gq > 0.0)) {
    return 100.0;
  }
  const double scale = dot(fixed, rotated) / gq;
  // Subtract the fitted coordinates before squaring. Differences of
  // whole-shell powers erase small departures from an ideal template.
  const rgsafemath::SplitParts factor = rgsafemath::split_inline(scale);
  for (int i = 0; i < 3 * n; ++i) {
    double &value = rotated.data()[i];
    const auto [hi, lo] =
        rgsafemath::two_prod_split_inline(scale, factor, value, rgsafemath::split_inline(value));
    value = (fixed.data()[i] - hi) - lo;
  }
  return 100.0 * dot(rotated, rotated) / gp;
}

// Even permutations of four bonds: the rotation group of the tetrahedron.
const int kEven4[12][4] = {
    {0, 1, 2, 3}, {0, 2, 3, 1}, {0, 3, 1, 2}, {1, 0, 3, 2}, {1, 2, 0, 3}, {1, 3, 2, 0},
    {2, 0, 1, 3}, {2, 1, 3, 0}, {2, 3, 0, 1}, {3, 0, 2, 1}, {3, 1, 0, 2}, {3, 2, 1, 0},
};

void loadOneShell(symm::Kind kind, double first[4][3], double second[12][3], int parent[12]) {
  double p[kMaxN][3];
  loadEigen(idealShell(kind), p);
  int hub[4];
  nearest4(p, 17, 0, hub);
  bool used[17] = {};
  used[0] = true;
  for (int k = 0; k < 4; k++) {
    used[hub[k]] = true;
    for (int c = 0; c < 3; c++) {
      first[k][c] = p[hub[k]][c] - p[0][c];
    }
  }
  int ns = 0;
  for (int i = 1; i < 17 && ns < 12; i++) {
    if (used[i]) {
      continue;
    }
    for (int c = 0; c < 3; c++) {
      second[ns][c] = p[i][c] - p[0][c];
    }
    int owner = 0;
    double od = 1e300;
    for (int k = 0; k < 4; k++) {
      const double dx = second[ns][0] - first[k][0];
      const double dy = second[ns][1] - first[k][1];
      const double dz = second[ns][2] - first[k][2];
      const double d2 = seams::vec3::squared(dx, dy, dz);
      if (d2 < od) {
        od = d2;
        owner = k;
      }
    }
    parent[ns] = owner;
    ns++;
  }
}

void bondFrame(const double axis[3], const double ref[3], double e1[3], double e2[3]) {
  double an = seams::vec3::norm(axis);
  double u[3] = {axis[0] / an, axis[1] / an, axis[2] / an};
  rgsafemath::geometry::reject3(ref, u, e1);
  const double e1n = seams::vec3::norm(e1);
  if (e1n > 1e-8) {
    e1[0] /= e1n;
    e1[1] /= e1n;
    e1[2] /= e1n;
  }
  rgsafemath::geometry::cross3(u, e1, e2);
}

void prepareCanon(CanonShell &out) {
  const symm::Kind kinds[3] = {symm::Kind::iceIh, symm::Kind::iceIc, symm::Kind::iceIsd};
  for (int k = 0; k < 3; k++) {
    loadOneShell(kinds[k], out.first[k], out.second[k], out.parent[k]);
    double raw[kMaxN][3];
    loadEigen(idealShell(kinds[k]), raw);
    for (int i = 0; i < 17; i++) {
      for (int c = 0; c < 3; c++) {
        out.pts[k][i][c] = raw[i][c];
      }
    }
    for (int a = 0; a < 4; a++) {
      out.nArm[k][a] = 0;
    }
    for (int s = 0; s < 12; s++) {
      const int a = out.parent[k][s];
      if (out.nArm[k][a] < 3) {
        out.arm[k][a][out.nArm[k][a]++] = s;
      }
    }
    for (int a = 0; a < 4; a++) {
      double e1[3];
      double e2[3];
      bondFrame(out.first[k][a], out.first[k][(a + 1) % 4], e1, e2);
      const int nA = out.nArm[k][a];
      double along[3];
      double across[3];
      double angle[3];
      for (int i = 0; i < nA; i++) {
        const int s = out.arm[k][a][i];
        const double v[3] = {out.second[k][s][0] - out.first[k][a][0],
                             out.second[k][s][1] - out.first[k][a][1],
                             out.second[k][s][2] - out.first[k][a][2]};
        along[i] = seams::vec3::dot(v, e1);
        across[i] = seams::vec3::dot(v, e2);
      }
      rgsafemath::atan2_certified_slice(across, along, angle, static_cast<std::size_t>(nA));
      for (int i = 0; i < nA; i++) {
        for (int j = i + 1; j < nA; j++) {
          if (angle[j] < angle[i]) {
            std::swap(angle[i], angle[j]);
            std::swap(out.arm[k][a][i], out.arm[k][a][j]);
          }
        }
      }
    }
  }
}

// The canon shell does not depend on the frame. Each calling thread keeps
// its own copy. The first use on that thread fills it; a second thread does
// not write the first thread's tables.
CanonShell &canonShell() {
  thread_local CanonShell canon = [] {
    CanonShell out{};
    prepareCanon(out);
    return out;
  }();
  return canon;
}

double shellGate(double shellRmsd) {
  return std::isfinite(shellRmsd) && shellRmsd > 0.0 ? shellRmsd : kShellRmsd;
}

bool avx2Kernels() {
#if defined(SEAMS_SHELL_AVX2)
  const seams::cpu::Features &cpu = seams::cpu::features();
  return cpu.avx2 && cpu.fma && cpu.popcnt && seams::cpu::simdKernelsAllowed();
#else
  return false;
#endif
}

void classifyPrepared(const double *x, const double *y, const double *z, int n,
                      const double lat[3][3], const CanonShell &canon, double gate, int *kind,
                      double thermalQ, double bondRatio, bool openFace) {
#if defined(SEAMS_SHELL_AVX2)
  if (avx2Kernels()) {
    avx2::classifyPrepared(x, y, z, n, lat, canon, gate, kind, thermalQ, bondRatio, openFace);
    return;
  }
#endif
  generic::classifyPrepared(x, y, z, n, lat, canon, gate, kind, thermalQ, bondRatio, openFace);
}

int diamondCna(const double *sx, const double *sy, const double *sz, int ambiguous, int *n421,
               int *n422, int *nGood) {
#if defined(SEAMS_SHELL_AVX2)
  if (avx2Kernels()) {
    return avx2::diamondCna(sx, sy, sz, ambiguous, n421, n422, nGood);
  }
#endif
  return generic::diamondCna(sx, sy, sz, ambiguous, n421, n422, nGood);
}

// The per-atom search lives in shell_classify.cpp, which does not include
// Eigen. This wrapper only copies the coordinates.
void classifyIce(const Eigen::MatrixXd &cartesian, const Eigen::Matrix3d &vectors,
                 std::vector<int> &kind, double shellRmsd, double thermalQ, double bondRatio,
                 bool openFace) {
  const int n = static_cast<int>(cartesian.rows());
  kind.assign(static_cast<size_t>(std::max(n, 0)), -1);
  if (n <= 0 || cartesian.cols() != 3) {
    return;
  }
  const double lat[3][3] = {{vectors(0, 0), vectors(0, 1), vectors(0, 2)},
                            {vectors(1, 0), vectors(1, 1), vectors(1, 2)},
                            {vectors(2, 0), vectors(2, 1), vectors(2, 2)}};
  classifyPrepared(cartesian.col(0).data(), cartesian.col(1).data(), cartesian.col(2).data(), n, lat,
                   canonShell(), shellGate(shellRmsd), kind.data(), thermalQ, bondRatio, openFace);
}

void classifyIceCloud(const molSys::PointCloud<molSys::Point<double>, double> &yCloud,
                      std::vector<int> &kind, bool openFace) {
  classifyIceCloud(yCloud, kind, kShellRmsd, openFace);
}

void classifyIceCloud(const molSys::PointCloud<molSys::Point<double>, double> &yCloud,
                      std::vector<int> &kind, double shellRmsd, bool openFace) {
  const int n = yCloud.nop;
  kind.assign(static_cast<std::size_t>(std::max(n, 0)), -1);
  const gen::FracBox cell = gen::makeFracBox(yCloud);
  if (n <= 0 || !cell.ok) {
    return;
  }
  std::vector<double> x(static_cast<std::size_t>(n));
  std::vector<double> y(x.size());
  std::vector<double> z(x.size());
  seams::team::forRange(x.size(), 8192, [&](std::size_t from, std::size_t to, int) {
    for (std::size_t i = from; i < to; ++i) {
      const auto &point = yCloud.pts[i];
      x[i] = point.x;
      y[i] = point.y;
      z[i] = point.z;
    }
  });
  const double lat[3][3] = {
      {cell.lx, 0.0, 0.0}, {cell.xy, cell.ly, 0.0}, {cell.xz, cell.yz, cell.lz}};
  classifyIceArrays(x.data(), y.data(), z.data(), n, lat, kind.data(), shellRmsd, kThermalQ,
                    kThermalBondRatio, openFace);
}

void classifyIceArrays(const double *x, const double *y, const double *z, int n, const double lat[3][3],
                       int *kind, double shellRmsd, double thermalQ, double bondRatio,
                       bool openFace) {
  if (n <= 0 || x == nullptr || y == nullptr || z == nullptr || kind == nullptr) {
    return;
  }
  classifyPrepared(x, y, z, n, lat, canonShell(), shellGate(shellRmsd), kind, thermalQ, bondRatio,
                   openFace);
}

void matchAll(const std::vector<Eigen::MatrixXd> &environments, std::vector<Overlay> &out) {
  const int n = static_cast<int>(environments.size());
  out.resize(static_cast<size_t>(std::max(n, 0)));
  seams::RegionErrors errors;
#ifdef SEAMS_HAS_OPENMP
  int threads = 1;
  if (!omp_in_parallel()) {
    threads = omp_get_max_threads();
  }
#pragma omp parallel for schedule(static) if (n >= 32 && threads > 1)
#endif
  for (int i = 0; i < n; i++) {
    errors.run([&] { out[static_cast<size_t>(i)] = matchKernel(environments[static_cast<size_t>(i)]); });
  }
  errors.rethrow();
}

} // namespace symm
