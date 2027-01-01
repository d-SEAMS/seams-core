//-----------------------------------------------------------------------------------
// d-SEAMS - Deferred Structural Elucidation Analysis for Molecular Simulations
// SPDX-License-Identifier: MIT
//-----------------------------------------------------------------------------------

#include <structure_desc.hpp>
#include <ozaki.hpp>

#include <absOrientation.hpp>
#include <bop.hpp>
#include <delta_row.hpp>
#include <frame_fit.hpp>
#include <generic.hpp>
#include <ira_sofi.hpp>
#include <neighbours.hpp>
#include <real_harmonics.hpp>
#include <region_errors.hpp>
#include <shell_bonds.hpp>
#include <voronoi_qlm.hpp>

#include <citations_registry.hpp>
#include <rgsafemath.hpp>
#include <rgsafemath_lanes.hpp>
#include <vec3.hpp>

#include <Eigen/Dense>

#include <algorithm>
#include <array>
#include <bit>
#include <atomic>
#include <cmath>
#include <complex>
#include <cstdlib>
#include <cstring>
#include <limits>
#include <numbers>
#include <optional>
#include <span>
#include <stdexcept>
#include <utility>

#ifdef SEAMS_HAS_OPENMP
#include <omp.h>
#endif

#define RGSAFEMATH_LANES_EACH "weighted_rows_lanes.hpp"
#include <rgsafemath_lanes_each.hpp>

namespace {

void addWeightedRows(std::size_t count, std::size_t sums, std::size_t length,
                     const double *weights, const double *rows, double *out) {
  RGSAFEMATH_LANES_PICK(chill, addWeightedRows(count, sums, length, weights, rows, out))
}

using Cloud = molSys::PointCloud<molSys::Point<double>, double>;

// A list row starts with its centre. CSR columns omit it.
std::span<const int> partnersOf(std::span<const int> row) {
  return row.empty() ? row : row.subspan(1);
}

void collectPartners(const Cloud &cloud, std::span<const int> row, bool byId,
                     std::vector<int> &partner) {
  partner.clear();
  for (int j : row) {
    if (byId) {
      const auto it = cloud.idIndexMap.find(j);
      if (it == cloud.idIndexMap.end()) {
        continue;
      }
      j = it->second;
    }
    if (j >= 0 && j < cloud.nop) {
      partner.push_back(j);
    }
  }
}

struct ShellRows {
  std::span<const std::vector<int>> ids;
  std::span<const int> offsets, columns;

  std::span<const int> operator[](std::size_t i) const {
    if (offsets.empty()) {
      return i < ids.size() ? partnersOf(ids[i]) : std::span<const int>{};
    }
    if (i + 1 >= offsets.size()) {
      return {};
    }
    const int a = offsets[i], b = offsets[i + 1];
    if (a < 0 || b <= a || static_cast<std::size_t>(b) > columns.size()) {
      return {};
    }
    return columns.subspan(static_cast<std::size_t>(a), static_cast<std::size_t>(b - a));
  }
};

// The neighbours of one atom with the nearest first.
struct Shell {
  std::vector<int> partner;
  std::vector<double> xyz;   // site rows x, y and z
  std::vector<double> delta; // displacement rows x, y and z
  std::vector<double> square;
  std::vector<int> order;
  std::size_t kept = 0;

  void gather(const Cloud &yCloud, int iatom, const gen::DeltaRow &images, std::size_t most) {
    const std::size_t n = partner.size();
    xyz.resize(3 * n);
    delta.resize(3 * n);
    square.resize(n);
    for (std::size_t j = 0; j < n; ++j) {
      const auto &p = yCloud.pts[static_cast<std::size_t>(partner[j])];
      xyz[j] = p.x;
      xyz[n + j] = p.y;
      xyz[2 * n + j] = p.z;
    }
    const auto &p = yCloud.pts[static_cast<std::size_t>(iatom)];
    images(p.x, p.y, p.z, xyz.data(), xyz.data() + n, xyz.data() + 2 * n, n, delta.data(),
           delta.data() + n, delta.data() + 2 * n, square.data());
    order.clear();
    for (std::size_t j = 0; j < n; ++j) {
      if (square[j] > 0.0) {
        order.push_back(static_cast<int>(j));
      }
    }
    kept = std::min(most, order.size());
  }

  void sort() {
    std::partial_sort(order.begin(), order.begin() + static_cast<std::ptrdiff_t>(kept), order.end(),
                      [&](int a, int b) {
                        const double p = square[static_cast<std::size_t>(a)];
                        const double q = square[static_cast<std::size_t>(b)];
                        return p < q || (p == q && a < b);
                      });
  }

  [[nodiscard]] Eigen::MatrixXd nearest(int k) const {
    const std::size_t n = partner.size();
    Eigen::MatrixXd m(k, 3);
    for (int r = 0; r < k; ++r) {
      const auto j = static_cast<std::size_t>(order[static_cast<std::size_t>(r)]);
      m(r, 0) = delta[j];
      m(r, 1) = delta[n + j];
      m(r, 2) = delta[2 * n + j];
    }
    return m;
  }
};

bool sortRows(Eigen::MatrixXd &p) {
  // At most twelve rows. Insert in z, y, x order without allocating
  // an index array or a second matrix for each trial.
  for (int i = 1; i < p.rows(); ++i) {
    const Eigen::RowVector3d v = p.row(i);
    const auto before = [&](int j) {
      if (std::abs(v[2] - p(j, 2)) > 1e-9) {
        return v[2] < p(j, 2);
      }
      if (std::abs(v[1] - p(j, 1)) > 1e-9) {
        return v[1] < p(j, 1);
      }
      return v[0] < p(j, 0);
    };
    int j = i;
    while (j > 0 && before(j - 1)) {
      p.row(j) = p.row(j - 1);
      --j;
    }
    p.row(j) = v;
  }
  for (int i = 1; i < p.rows(); ++i) {
    if (std::abs(p(i, 2) - p(i - 1, 2)) <= 1e-9) {
      return true;
    }
  }
  return false;
}

Eigen::MatrixXd fcc12() {
  Eigen::MatrixXd m(12, 3);
  const double s = 1.0 / rgsafemath::sqrt_inline(2.0);
  int r = 0;
  for (int a = -1; a <= 1; a += 2) {
    for (int b = -1; b <= 1; b += 2) {
      m.row(r++) << a * s, b * s, 0.0;
      m.row(r++) << a * s, 0.0, b * s;
      m.row(r++) << 0.0, a * s, b * s;
    }
  }
  return m;
}

Eigen::MatrixXd hcp12() {
  Eigen::MatrixXd m(12, 3);
  const double a = 1.0;
  const double c = rgsafemath::sqrt_inline(8.0 / 3.0);
  int r = 0;
  for (int k = 0; k < 6; k++) {
    const auto [st, ct] = rgsafemath::sincospi_certified(k / 3.0);
    m.row(r++) << a * ct, a * st, 0.0;
  }
  for (int sign : { -1, 1 }) {
    for (int k = 0; k < 3; k++) {
      const auto [st, ct] = rgsafemath::sincospi_certified((4.0 * k + 1.0) / 6.0);
      m.row(r++) << (a / rgsafemath::sqrt_inline(3.0)) * ct,
          (a / rgsafemath::sqrt_inline(3.0)) * st, sign * 0.5 * c;
    }
  }
  return m;
}

Eigen::MatrixXd bcc8() {
  Eigen::MatrixXd m(8, 3);
  int r = 0;
  for (int x : { -1, 1 }) {
    for (int y : { -1, 1 }) {
      for (int z : { -1, 1 }) {
        m.row(r++) << x, y, z;
      }
    }
  }
  return m;
}

Eigen::MatrixXd sc6() {
  Eigen::MatrixXd m(6, 3);
  m << 1, 0, 0, -1, 0, 0, 0, 1, 0, 0, -1, 0, 0, 0, 1, 0, 0, -1;
  return m;
}

constexpr double kTemplateGate = 0.35;

// The four regular shells have one nearest-neighbour spacing. The
// next spacing is sqrt(2) times as large.
double gap2(const Eigen::MatrixXd &p, int i, int j) {
  return seams::vec3::squared(p(i, 0) - p(j, 0), p(i, 1) - p(j, 1), p(i, 2) - p(j, 2));
}

double cutoff2(const Eigen::MatrixXd &p) {
  double nearest = gap2(p, 0, 1);
  for (int i = 2; i < p.rows(); ++i) {
    nearest = std::min(nearest, gap2(p, 0, i));
  }
  return nearest * (seams::cna::kScale * seams::cna::kScale);
}

constexpr int kCrystalSites = 12;
using Bonds = std::array<unsigned, kCrystalSites>;

// Sites on the Cartesian grid {-a, 0, a}^3 have a unique base-three
// address. Equal masks prove an exact fit at any common scale, without
// rounding a rotation through a quaternion. Zero requests a full fit.
unsigned gridSites(const Eigen::MatrixXd &p) {
  const double step = p.row(0).cwiseAbs().maxCoeff();
  unsigned seen = 0;
  for (int i = 0; i < p.rows(); ++i) {
    unsigned site = 0;
    for (int k = 0; k < 3; ++k) {
      const double x = p(i, k);
      if (x != 0.0 && std::abs(x) != step) {
        return 0;
      }
      site = 3 * site + (x < 0.0 ? 0u : x == 0.0 ? 1u : 2u);
    }
    seen |= 1u << site;
  }
  return std::popcount(seen) == p.rows() ? seen : 0;
}

// The fit uses a single length scale. Only the bond graph projects
// the points onto the sphere, so radial displacements enter the RMSD.
struct CrystalShell {
  Eigen::MatrixXd points;
  unsigned grid;
  double direction[kCrystalSites][3];

  explicit CrystalShell(Eigen::MatrixXd p) : points(std::move(p)), grid(gridSites(points)) {
    rgsafemath::Sum2 total;
    for (int i = 0; i < points.rows(); ++i) {
      const double r = rgsafemath::geometry::norm3(points(i, 0), points(i, 1), points(i, 2));
      if (!(r > 0.0) || !std::isfinite(r)) {
        points.resize(0, 3);
        return;
      }
      total.add(r);
      for (int k = 0; k < 3; ++k) {
        direction[i][k] = points(i, k) / r;
      }
    }
    points /= total.value() / static_cast<double>(points.rows());
  }

  bool connect(double cut2, Bonds &rows, int degree) const {
    const double threshold = 1.0 - 0.5 * cut2;
    unsigned changed = 0;
    int change = 0;
    for (int i = 0; i < points.rows(); ++i) {
      auto &row = rows[static_cast<std::size_t>(i)];
      for (int j = i + 1; j < points.rows(); ++j) {
        if (seams::vec3::dot(direction[i], direction[j]) > threshold) {
          row |= 1u << j;
          rows[static_cast<std::size_t>(j)] |= 1u << i;
        }
      }
      const int delta = std::popcount(row) - degree;
      if (degree != 0 && delta != 0) {
        if (std::abs(delta) != 1 || (change != 0 && delta != change)) {
          return false;
        }
        change = delta;
        changed |= 1u << i;
      }
    }
    if (changed == 0) {
      return true;
    }
    // A single bond crossing the cutoff changes two degrees alike.
    // Only their mutual edge can repair both. Check the full graph
    // and the fitted coordinates before accepting the correspondence.
    if (std::popcount(changed) != 2) {
      return false;
    }
    const auto a = static_cast<unsigned>(std::countr_zero(changed));
    const auto b = static_cast<unsigned>(std::countr_zero(changed & (changed - 1)));
    if (((rows[a] >> b) & 1u) != static_cast<unsigned>(change > 0)) {
      return false;
    }
    rows[a] ^= 1u << b;
    rows[b] ^= 1u << a;
    return true;
  }
};

struct Template {
  chill::CrystalKind kind;
  const char *name;
  int k;
  CrystalShell ref;
  Eigen::MatrixXd sorted;
  double cut2;
  int degree;
  seams::shell::BondOrder order;

  Template(chill::CrystalKind id, const char *label, Eigen::MatrixXd shell)
      : kind(id), name(label), k(static_cast<int>(shell.rows())), ref(std::move(shell)),
        sorted(ref.points), cut2(cutoff2(ref.points)), degree(0), order(prepare()) {
    sortRows(sorted);
  }

  seams::shell::BondOrder prepare() {
    Bonds rows{};
    ref.connect(cut2, rows, 0);
    degree = std::popcount(rows[0]);
    return {rows.data(), k};
  }
};

const std::array<Template, 4> &crystalTemplates() {
  using chill::CrystalKind;
  static const std::array<Template, 4> all{
      Template{CrystalKind::fcc, "fcc", fcc12()}, Template{CrystalKind::hcp, "hcp", hcp12()},
      Template{CrystalKind::bcc, "bcc", bcc8()}, Template{CrystalKind::sc, "sc", sc6()}};
  return all;
}

double overlayRmsd(const Template &tmpl, const CrystalShell &trialShell) {
  if (trialShell.points.rows() == 0) {
    return std::numeric_limits<double>::infinity();
  }
  if (trialShell.grid != 0 && trialShell.grid == tmpl.ref.grid) {
    return 0.0;
  }
  const auto &tgt = trialShell.points;
  const auto &reference = tmpl.ref.points;
  double best = 1e300;
  if (ira::available()) {
    ira::Match hit;
    if (ira::match(reference, tgt, hit) == 0) {
      best = hit.rmsd;
    }
  }
  std::vector<double> quat, errors;
  const auto fit = [&](const Eigen::MatrixXd &fixed, const Eigen::MatrixXd &trial) {
    double rmsd = 0.0;
    double scale = 1.0;
    if (absor::hornAbsOrientation(fixed, trial, quat, rmsd, errors, scale) == 0) {
      best = std::min(best, rmsd);
    }
  };
  Eigen::MatrixXd paired(tmpl.k, 3);
  Bonds rows{};
  if (trialShell.connect(tmpl.cut2, rows, tmpl.degree)) {
    const bool matched = tmpl.order.match(rows.data(), [&](const int *map) {
      double h[3][3] = {};
      for (int i = 0; i < tmpl.k; ++i) {
        paired.row(i) = tgt.row(map[i]);
        const double p[3] = {reference(i, 0), reference(i, 1), reference(i, 2)};
        const double q[3] = {paired(i, 0), paired(i, 1), paired(i, 2)};
        rgsafemath::geometry::add_outer3(h, p, q);
      }
      // Each template is symmetric in z. Either handedness of the
      // graph correspondence therefore admits a proper rotation.
      if (seams::fit::Spectrum(h).reflected()) {
        paired.col(2) *= -1.0;
      }
      fit(reference, paired);
      return true;
    });
    if (matched && best <= kTemplateGate) {
      return best;
    }
  }
  // Distortion can break a bond. Keep the sorted correspondences
  // at the six in-plane rotations for these shells.
  static const auto angles = [] {
    std::array<std::pair<double, double>, 6> table;
    for (int k = 0; k < 6; ++k) {
      table[static_cast<std::size_t>(k)] = rgsafemath::sincospi_certified(k / 3.0);
    }
    return table;
  }();
  for (const auto &[st, ct] : angles) {
    for (int i = 0; i < tmpl.k; ++i) {
      const double x = tgt(i, 0), y = tgt(i, 1);
      paired(i, 0) = rgsafemath::geometry::cross2(ct, st, y, x);
      paired(i, 1) = rgsafemath::geometry::inner2(st, ct, x, y);
      paired(i, 2) = tgt(i, 2);
    }
    const bool ties = sortRows(paired);
    fit(tmpl.sorted, paired);
    // With distinct z coordinates every turn gives the same order
    // and the fitted rotation already covers every turn about z.
    if (!ties) {
      break;
    }
  }
  return best;
}

enum class SoapLayout { FullById, PackedByIndex };

std::size_t soapWidth(int nMax, int lMax, SoapLayout layout) {
  if (nMax < 1 || lMax < 0) return 0;
  const auto n = static_cast<std::size_t>(nMax);
  const auto l = static_cast<std::size_t>(lMax) + 1;
  const auto limit = std::vector<double>().max_size();
  if (l > static_cast<std::size_t>(std::numeric_limits<int>::max()) / l ||
      n > limit / l / n) {
    throw std::length_error("SOAP dimensions exceed the index range");
  }
  const auto pairs = layout == SoapLayout::FullById ? n * n : n * (n + 1) / 2;
  return pairs * l;
}

// The Hermitian product of two rows of one degree of AngleRows over every order
// from -l to l, in that order. Orders m and -m hold the same term.
double orderedProduct(const double *a, const double *b, std::size_t l) {
  double sum = 0.0;
  for (std::size_t m = l; m > 0; --m) {
    sum += rgsafemath::dot_fixed<2>(a + 2 * m - 1, b + 2 * m - 1);
  }
  sum += rgsafemath::dot_fixed<1>(a, b);
  for (std::size_t m = 1; m <= l; ++m) {
    sum += rgsafemath::dot_fixed<2>(a + 2 * m - 1, b + 2 * m - 1);
  }
  return sum;
}

double orderedProduct(const double *a, const double *b, std::size_t l, seams::product::Mode mode) {
  const auto orders = [l](const double *half) {
    std::vector<std::complex<double>> out(2 * l + 1);
    out[l] = half[0];
    for (std::size_t m = 1; m <= l; ++m) {
      const std::complex<double> value(half[2 * m - 1], half[2 * m]);
      out[l + m] = value;
      out[l - m] = m % 2 == 0 ? std::conj(value) : -std::conj(value);
    }
    return out;
  };
  return seams::product::hermitianRealValue(orders(a).data(), orders(b).data(),
                                            static_cast<int>(2 * l + 1), mode);
}

struct SoapScratch {
  std::vector<double> coeff, angular, weights, terms, lane, block;
  std::vector<int> partner;
};

// Settings that every particle of a frame shares.
struct SoapPlan {
  SoapPlan(const Cloud &cloud, int nMaxIn, int lMaxIn, double cutoffIn, double sigmaIn,
           SoapLayout layoutIn, chill::SoapRoute route)
      : nMax(nMaxIn), lMax(lMaxIn), cutoff(cutoffIn), sigma(sigmaIn), layout(layoutIn),
        frame(gen::makeFracBox(cloud)), displacements(frame, gen::coordinateSpan(cloud)) {
    if ((route == chill::SoapRoute::process ? chill::soapRoute() : route) ==
        chill::SoapRoute::angle) {
      angles.emplace(std::max(lMax, 0));
    } else {
      components.emplace(std::max(lMax, 0));
    }
  }

  int nMax, lMax;
  double cutoff, sigma;
  SoapLayout layout;
  gen::FracBox frame;
  gen::DeltaRow displacements;
  std::optional<seams::harmonics::AngleRows> angles;
  std::optional<seams::harmonics::RealRows> components;

  double centre(std::size_t n) const { return (static_cast<double>(n) + 0.5) * cutoff / nMax; }
};

// The harmonics and radial weights of the neighbours inside the cutoff, one row
// for each, from the components of their displacements.
void soapComponents(const SoapPlan &plan, const Cloud &cloud, int iatom, SoapScratch &scratch) {
  const auto listed = scratch.partner.size();
  const auto radial = static_cast<std::size_t>(plan.nMax);
  const auto stride = static_cast<std::size_t>((plan.lMax + 1) * (plan.lMax + 1));
  scratch.lane.resize(7 * listed);
  double *const x = scratch.lane.data();
  double *const y = x + listed;
  double *const z = y + listed;
  double *const dx = z + listed;
  double *const dy = dx + listed;
  double *const dz = dy + listed;
  double *const r = dz + listed;
  for (std::size_t j = 0; j < listed; ++j) {
    const auto &p = cloud.pts[static_cast<std::size_t>(scratch.partner[j])];
    x[j] = p.x;
    y[j] = p.y;
    z[j] = p.z;
  }
  const auto &centre = cloud.pts[static_cast<std::size_t>(iatom)];
  plan.displacements(centre.x, centre.y, centre.z, x, y, z, listed, dx, dy, dz, r);
  std::size_t count = 0;
  for (std::size_t j = 0; j < listed; ++j) {
    const double length = rgsafemath::sqrt_inline(r[j]);
    if (length > 0.0 && length < plan.cutoff) {
      x[count] = dx[j] / length;
      y[count] = dy[j] / length;
      z[count] = dz[j] / length;
      r[count++] = length;
    }
  }
  scratch.angular.resize(count * stride);
  (*plan.components)(x, y, z, count, scratch.block, scratch.angular.data());
  scratch.terms.resize(count * radial);
  scratch.weights.resize(count * radial);
  for (std::size_t n = 0; n < radial; ++n) {
    const double middle = plan.centre(n);
    for (std::size_t j = 0; j < count; ++j) {
      const double t = (r[j] - middle) / plan.sigma;
      scratch.terms[j * radial + n] = -t * t;
    }
  }
  rgsafemath::exp_certified_slice(scratch.terms.data(), scratch.weights.data(), count * radial);
}

// The same rows from the angles of each displacement. This route keeps std::exp
// and the angles, which fix its bits.
void soapAngles(const SoapPlan &plan, const Cloud &cloud, int iatom, SoapScratch &scratch) {
  const auto radial = static_cast<std::size_t>(plan.nMax);
  const auto stride = static_cast<std::size_t>((plan.lMax + 1) * (plan.lMax + 1));
  scratch.angular.clear();
  scratch.weights.clear();
  for (const int index : scratch.partner) {
    const auto &pj = cloud.pts[static_cast<std::size_t>(index)];
    const auto d = gen::relDistFromPoint(plan.frame, cloud, iatom, pj.x, pj.y, pj.z);
    const double r = rgsafemath::norm2_plain_unguarded3(d.data());
    if (r <= 0.0 || r >= plan.cutoff) {
      continue;
    }
    const auto from = scratch.angular.size();
    scratch.angular.resize(from + stride);
    (*plan.angles)({d[0], d[1], d[2]}, scratch.angular.data() + from);
    for (std::size_t n = 0; n < radial; ++n) {
      const double t = (r - plan.centre(n)) / plan.sigma;
      scratch.weights.push_back(std::exp(-t * t));
    }
  }
}

void soapOne(const SoapPlan &plan, const Cloud &yCloud, int iatom,
             const std::vector<std::vector<int>> &nList, SoapScratch &scratch, double *spec) {
  const int nMax = plan.nMax;
  const int lMax = plan.lMax;
  const auto layout = plan.layout;
  if (iatom < 0 || iatom >= static_cast<int>(nList.size()) || nMax < 1 || lMax < 0 ||
      plan.cutoff <= 0.0) {
    return;
  }
  const auto stride = static_cast<std::size_t>((lMax + 1) * (lMax + 1));
  const auto radial = static_cast<std::size_t>(nMax);
  const auto productMode = seams::product::mode();
  const auto sum = seams::product::reduction();
  // Plain FP64 follows the term-by-term expansion. For every other policy
  // the reduction consumes rounded coefficients, independent of FMA support.
  const bool direct = productMode == seams::product::Mode::Fp64 &&
                      sum == seams::product::Reduction::Left;
  const auto row = partnersOf(nList[static_cast<std::size_t>(iatom)]);
  collectPartners(yCloud, row, layout == SoapLayout::FullById, scratch.partner);
  if (plan.angles) {
    soapAngles(plan, yCloud, iatom, scratch);
  } else {
    soapComponents(plan, yCloud, iatom, scratch);
  }
  // Two factors per neighbour, without their outer product.
  auto &coeff = scratch.coeff;
  auto &terms = scratch.terms;
  const auto &angular = scratch.angular;
  const auto &weights = scratch.weights;
  coeff.assign(radial * stride, 0.0);
  const auto count = angular.size() / stride;
  if (count > static_cast<std::size_t>(std::numeric_limits<int>::max())) {
    throw std::length_error("SOAP neighbour count exceeds the reduction range");
  }
  if (direct && plan.angles) {
    // A fused product would change the bits of this route.
    addWeightedRows(count, radial, stride, weights.data(), angular.data(), coeff.data());
  } else if (direct) {
    rgsafemath::gemm_plain(false, true, stride, radial, count, 1.0, angular.data(), stride,
                           weights.data(), radial, 0.0, coeff.data(), stride);
  } else if (count > 0) {
    terms.resize(count);
    for (std::size_t n = 0; n < radial; ++n) {
      for (std::size_t k = 0; k < stride; ++k) {
        for (std::size_t j = 0; j < count; ++j) {
          terms[j] = weights[j * radial + n] * angular[j * stride + k];
        }
        coeff[n * stride + k] = seams::product::reduce(terms.data(), static_cast<int>(count), sum);
      }
    }
  }

  std::size_t slot = 0;
  const auto levels = static_cast<std::size_t>(lMax) + 1;
  for (std::size_t n = 0; n < radial; ++n) {
    for (std::size_t np = n; np < radial; ++np) {
      for (std::size_t l = 0; l < levels; ++l) {
        const double *a = coeff.data() + n * stride + l * l;
        const double *b = coeff.data() + np * stride + l * l;
        const double value =
            plan.components
                ? seams::product::realDotValue(a, b, static_cast<int>(2 * l + 1), productMode)
            : productMode == seams::product::Mode::Fp64 ? orderedProduct(a, b, l)
                                                        : orderedProduct(a, b, l, productMode);
        if (layout == SoapLayout::PackedByIndex) {
          spec[slot++] = value;
        } else {
          spec[(n * radial + np) * levels + l] = value;
          spec[(np * radial + n) * levels + l] = value;
        }
      }
    }
  }
}

template <class Row>
void soapMany(const Cloud &cloud, const std::vector<std::vector<int>> &rows, const SoapPlan &plan,
              Row row) {
  seams::cite::please_cite(seams::cite::CiteKey::Rgsafemath);
  seams::RegionErrors errors;
#ifdef SEAMS_HAS_OPENMP
#pragma omp parallel if (cloud.nop >= 64)
#endif
  {
    SoapScratch scratch;
#ifdef SEAMS_HAS_OPENMP
#pragma omp for schedule(static)
#endif
    for (int i = 0; i < cloud.nop; ++i) {
      errors.run([&] { soapOne(plan, cloud, i, rows, scratch, row(static_cast<std::size_t>(i))); });
    }
  }
  errors.rethrow();
}

std::atomic<int> processRoute{0};

chill::SoapRoute routeFromEnvironment() {
  const char *name = std::getenv("SEAMS_SOAP");
  return name != nullptr && std::strcmp(name, "angle") == 0 ? chill::SoapRoute::angle
                                                            : chill::SoapRoute::component;
}

std::vector<chill::TemplateHit> classifyRows(const Cloud &yCloud, const ShellRows &rows,
                                             int kNeigh) {
  using chill::CrystalKind;
  using chill::TemplateHit;
  std::vector<TemplateHit> out(static_cast<std::size_t>(yCloud.nop));
  const auto &templates = crystalTemplates();
  int fewest = std::numeric_limits<int>::max();
  int most = 0;
  for (const auto &tmpl : templates) {
    if (kNeigh <= 0 || kNeigh >= tmpl.k) {
      fewest = std::min(fewest, tmpl.k);
      most = std::max(most, tmpl.k);
    }
  }
  if (most == 0) {
    return out;
  }
  // Skip the leading short rows before creating a team. In a sparse
  // graph this can be the entire list.
  const auto minimum = static_cast<std::size_t>(fewest);
  int first = 0;
  while (first < yCloud.nop && rows[static_cast<std::size_t>(first)].size() < minimum) {
    ++first;
  }
  if (first == yCloud.nop) {
    return out;
  }
  const gen::DeltaRow images(gen::makeFracBox(yCloud), gen::coordinateSpan(yCloud));

  seams::RegionErrors errors;
#ifdef SEAMS_HAS_OPENMP
#pragma omp parallel if (yCloud.nop - first >= 64)
#endif
  {
    Shell shell;
#ifdef SEAMS_HAS_OPENMP
#pragma omp for schedule(static)
#endif
    for (int i = first; i < yCloud.nop; i++) {
      const auto index = static_cast<std::size_t>(i);
      const auto row = rows[index];
      if (row.size() < minimum) {
        continue;
      }
      errors.run([&] {
        collectPartners(yCloud, row, rows.offsets.empty(), shell.partner);
        if (shell.partner.size() < minimum) {
          return;
        }
        auto &best = out[index];
        shell.gather(yCloud, i, images, static_cast<std::size_t>(most));
        shell.sort();
        std::optional<CrystalShell> trial;
        for (const auto &tmpl : templates) {
          if (tmpl.k > most || shell.kept < static_cast<std::size_t>(tmpl.k)) {
            continue;
          }
          if (!trial || trial->points.rows() != tmpl.k) {
            trial.emplace(shell.nearest(tmpl.k));
          }
          const double rmsd = overlayRmsd(tmpl, *trial);
          if (rmsd < best.rmsd) {
            best.kind = tmpl.kind;
            best.name = tmpl.name;
            best.rmsd = rmsd;
            if (rmsd == 0.0) {
              break;
            }
          }
        }
        // A first-neighbour-unit RMSD above 0.35 is not a lattice shell
        if (best.rmsd > kTemplateGate) {
          best.kind = CrystalKind::other;
          best.name = "other";
        }
      });
    }
  }
  errors.rethrow();
  return out;
}

} // namespace

std::vector<chill::TemplateHit> chill::classifyTemplates(
    const Cloud &yCloud, const std::vector<int> &offsets, const std::vector<int> &cols,
    int kNeigh) {
  return classifyRows(yCloud, {{}, offsets, cols}, kNeigh);
}

std::vector<chill::TemplateHit> chill::classifyTemplates(
    const Cloud &yCloud, const std::vector<std::vector<int>> &nList,
    int kNeigh) {
  return classifyRows(yCloud, {nList, {}, {}}, kNeigh);
}

chill::SoapRoute chill::soapRoute() {
  int route = processRoute.load(std::memory_order_relaxed);
  if (route == static_cast<int>(SoapRoute::process)) {
    const int named = static_cast<int>(routeFromEnvironment());
    if (processRoute.compare_exchange_strong(route, named)) {
      route = named;
    }
  }
  return static_cast<SoapRoute>(route);
}

void chill::setSoapRoute(SoapRoute route) {
  processRoute.store(static_cast<int>(route), std::memory_order_relaxed);
}

const char *chill::soapRouteName(SoapRoute route) {
  switch (route) {
  case SoapRoute::process:
    return "process";
  case SoapRoute::component:
    return "component";
  case SoapRoute::angle:
    return "angle";
  }
  return "component";
}

std::vector<double> chill::soapSpectrum(
    const Cloud &yCloud, int iatom, const std::vector<std::vector<int>> &nList,
    int nMax, int lMax, double rcut) {
  return soapSpectrumBy(SoapRoute::process, yCloud, iatom, nList, nMax, lMax, rcut);
}

std::vector<double> chill::soapSpectrumBy(SoapRoute route, const Cloud &yCloud, int iatom,
                                          const std::vector<std::vector<int>> &nList, int nMax,
                                          int lMax, double rcut) {
  constexpr auto layout = SoapLayout::FullById;
  std::vector<double> spec(soapWidth(nMax, lMax, layout));
  if (!spec.empty()) {
    SoapScratch scratch;
    seams::cite::please_cite(seams::cite::CiteKey::Rgsafemath);
    soapOne(SoapPlan(yCloud, nMax, lMax, rcut, rcut / nMax, layout, route), yCloud, iatom, nList,
            scratch, spec.data());
  }
  return spec;
}

std::vector<std::vector<double>> chill::soapSpectrumAll(
    const Cloud &yCloud, const std::vector<std::vector<int>> &nList, int nMax,
    int lMax, double rcut) {
  return soapSpectrumAllBy(SoapRoute::process, yCloud, nList, nMax, lMax, rcut);
}

std::vector<std::vector<double>>
chill::soapSpectrumAllBy(SoapRoute route, const Cloud &yCloud,
                         const std::vector<std::vector<int>> &nList, int nMax, int lMax,
                         double rcut) {
  constexpr auto layout = SoapLayout::FullById;
  const auto width = soapWidth(nMax, lMax, layout);
  std::vector<std::vector<double>> out(static_cast<std::size_t>(yCloud.nop));
  if (width > 0) {
    soapMany(yCloud, nList, SoapPlan(yCloud, nMax, lMax, rcut, rcut / nMax, layout, route),
             [&](std::size_t i) {
               out[i].resize(width);
               return out[i].data();
             });
  }
  return out;
}

std::size_t chill::packedSoapWidth(int nMax, int lMax) {
  return soapWidth(nMax, lMax, SoapLayout::PackedByIndex);
}

void chill::writePackedSoap(const Cloud &cloud, int nMax, int lMax, double cutoff, double sigma,
                            double *values, SoapRoute route) {
  const auto width = packedSoapWidth(nMax, lMax);
  const auto rows = nneigh::getNewNeighbourListByIndex(cloud, cutoff);
  if (rows.size() != static_cast<std::size_t>(cloud.nop)) {
    throw std::invalid_argument("SOAP requires a periodic cell");
  }
  soapMany(cloud, rows,
           SoapPlan(cloud, nMax, lMax, cutoff, sigma, SoapLayout::PackedByIndex, route),
           [=](std::size_t i) { return values + i * width; });
}

void chill::LinearClassifier::fit(const std::vector<std::vector<double>> &X,
                                  const std::vector<int> &y) {
  nFeat = X.empty() ? 0 : static_cast<int>(X[0].size());
  nClasses = 0;
  for (int lab : y) {
    nClasses = std::max(nClasses, lab + 1);
  }
  weights.assign(static_cast<size_t>(nClasses * nFeat), 0.0);
  if (nFeat == 0 || nClasses == 0 || X.size() != y.size()) {
    return;
  }
  const std::size_t rows = X.size();
  const auto cols = static_cast<std::size_t>(nFeat);
  const auto classes = static_cast<std::size_t>(nClasses);
  std::vector<double> features(rows * cols);
  std::vector<double> transposed(cols * rows);
  std::vector<double> member(rows * classes, 0.0);
  for (std::size_t i = 0; i < rows; ++i) {
    for (std::size_t j = 0; j < cols; ++j) {
      features[j * rows + i] = transposed[i * cols + j] = X[i][j];
    }
    if (y[i] >= 0) {
      member[static_cast<std::size_t>(y[i]) * rows + i] = 1.0;
    }
  }
  std::vector<double> gram(cols * cols);
  std::vector<double> right(cols * classes);
  rgsafemath::gemm_dot2_cm(transposed.data(), features.data(), cols, rows, cols, gram.data());
  rgsafemath::gemm_dot2_cm(transposed.data(), member.data(), cols, rows, classes, right.data());
  double trace = 0.0;
  for (std::size_t j = 0; j < cols; ++j) {
    trace += gram[j * cols + j];
  }
  if (!(trace > 0.0)) {
    return;
  }
  // Without a ridge, features that depend on one another leave a singular
  // matrix. The second shift is then the smallest one that shows in its sums.
  const double shifts[] = {ridge, ridge + 0x1p-50 * trace};
  using Factor = rgsafemath::SpdFactor;
  const Factor factor(gram.data(), cols, Factor::col_major, shifts, 2);
  factor.solve(right.data(), weights.data(), classes);
}

int chill::LinearClassifier::predict(const std::vector<double> &x) const {
  if (nClasses == 0 || static_cast<int>(x.size()) != nFeat) {
    return 0;
  }
  int best = 0;
  double bestScore = -1e300;
  for (int c = 0; c < nClasses; c++) {
    const double s = rgsafemath::dot_plain(weights.data() + c * static_cast<std::ptrdiff_t>(nFeat),
                                           x.data(), static_cast<std::size_t>(nFeat));
    if (s > bestScore) {
      bestScore = s;
      best = c;
    }
  }
  return best;
}

std::vector<std::vector<double>> chill::voronoiFeatures(
    const Cloud &yCloud, double candidateCutoff) {
  std::vector<std::vector<double>> out(
      static_cast<size_t>(yCloud.nop), std::vector<double>(3, 0.0));
  if (yCloud.nop <= 0) {
    return out;
  }
  const auto cells = chill::voronoiFacetWeights(yCloud, candidateCutoff);
  const auto q4 = chill::steinhardtQlVoronoi(yCloud, cells, 4);
  const auto q6 = chill::steinhardtQlVoronoi(yCloud, cells, 6);
  const auto q8 = chill::steinhardtQlVoronoi(yCloud, cells, 8);
  for (int i = 0; i < yCloud.nop; i++) {
    const size_t row = static_cast<size_t>(i);
    out[row][0] = q4.ql[row];
    out[row][1] = q6.ql[row];
    out[row][2] = q8.ql[row];
  }
  return out;
}

std::vector<double> chill::voronoiFeature(const Cloud &yCloud, int iatom,
                                          double candidateCutoff) {
  if (iatom < 0 || iatom >= yCloud.nop) {
    return {0.0, 0.0, 0.0};
  }
  return voronoiFeatures(yCloud, candidateCutoff)[static_cast<size_t>(iatom)];
}
