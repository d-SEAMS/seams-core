//-----------------------------------------------------------------------------------
// d-SEAMS - Deferred Structural Elucidation Analysis for Molecular Simulations
// SPDX-License-Identifier: MIT
//-----------------------------------------------------------------------------------

#include <structure_desc.hpp>
#include <ozaki.hpp>

#include <absOrientation.hpp>
#include <bop.hpp>
#include <generic.hpp>
#include <neighbours.hpp>
#include <region_errors.hpp>
#include <ira_sofi.hpp>
#include <voronoi_qlm.hpp>

#include <Eigen/Dense>

#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <numbers>
#include <limits>
#include <stdexcept>
#include <utility>

#ifdef SEAMS_HAS_OPENMP
#include <omp.h>
#endif

namespace {

using Cloud = molSys::PointCloud<molSys::Point<double>, double>;
using Vec3 = std::array<double, 3>;

Eigen::MatrixXd shellOf(const Cloud &yCloud,
                        const std::vector<std::vector<int>> &nList, int iatom,
                        int kNeigh) {
  std::vector<std::pair<double, Vec3>> cand;
  if (iatom < 0 || iatom >= static_cast<int>(nList.size())) {
    return {};
  }
  for (size_t j = 1; j < nList[static_cast<std::size_t>(iatom)].size(); j++) {
    const int id = nList[static_cast<std::size_t>(iatom)][j];
    const auto it = yCloud.idIndexMap.find(id);
    if (it == yCloud.idIndexMap.end()) {
      continue;
    }
    const auto d = gen::relDist(yCloud, iatom, it->second);
    const double r2 = d[0] * d[0] + d[1] * d[1] + d[2] * d[2];
    if (r2 > 0.0) {
      cand.push_back({r2, {d[0], d[1], d[2]}});
    }
  }
  const int keep = std::min(kNeigh, static_cast<int>(cand.size()));
  if (keep == 0) {
    return {};
  }
  std::partial_sort(cand.begin(), cand.begin() + keep, cand.end(),
                    [](const auto &a, const auto &b) { return a.first < b.first; });
  Eigen::MatrixXd m(keep, 3);
  for (int k = 0; k < keep; k++) {
    m(k, 0) = cand[static_cast<size_t>(k)].second[0];
    m(k, 1) = cand[static_cast<size_t>(k)].second[1];
    m(k, 2) = cand[static_cast<size_t>(k)].second[2];
  }
  return m;
}

void scaleToUnit(Eigen::MatrixXd &m) {
  double mean = 0.0;
  for (int i = 0; i < m.rows(); i++) {
    mean += m.row(i).norm();
  }
  mean /= static_cast<double>(m.rows());
  if (mean > 0.0) {
    m /= mean;
  }
}

void sortRows(Eigen::MatrixXd &m) {
  std::vector<int> order(static_cast<size_t>(m.rows()));
  for (int i = 0; i < m.rows(); i++) {
    order[static_cast<size_t>(i)] = i;
  }
  std::sort(order.begin(), order.end(), [&](int a, int b) {
    if (std::fabs(m(a, 2) - m(b, 2)) > 1e-9) {
      return m(a, 2) < m(b, 2);
    }
    if (std::fabs(m(a, 1) - m(b, 1)) > 1e-9) {
      return m(a, 1) < m(b, 1);
    }
    return m(a, 0) < m(b, 0);
  });
  Eigen::MatrixXd out(m.rows(), 3);
  for (int i = 0; i < m.rows(); i++) {
    out.row(i) = m.row(order[static_cast<size_t>(i)]);
  }
  m.swap(out);
}

Eigen::MatrixXd fcc12() {
  Eigen::MatrixXd m(12, 3);
  const double s = 1.0 / std::sqrt(2.0);
  int r = 0;
  for (int a = -1; a <= 1; a += 2) {
    for (int b = -1; b <= 1; b += 2) {
      m.row(r++) << a * s, b * s, 0.0;
      m.row(r++) << a * s, 0.0, b * s;
      m.row(r++) << 0.0, a * s, b * s;
    }
  }
  scaleToUnit(m);
  return m;
}

Eigen::MatrixXd hcp12() {
  Eigen::MatrixXd m(12, 3);
  const double a = 1.0;
  const double c = std::sqrt(8.0 / 3.0);
  int r = 0;
  for (int k = 0; k < 6; k++) {
    const double t = k * std::numbers::pi / 3.0;
    m.row(r++) << a * std::cos(t), a * std::sin(t), 0.0;
  }
  for (int sign : { -1, 1 }) {
    for (int k = 0; k < 3; k++) {
      const double t =
          k * 2.0 * std::numbers::pi / 3.0 + std::numbers::pi / 6.0;
      m.row(r++) << (a / std::sqrt(3.0)) * std::cos(t),
          (a / std::sqrt(3.0)) * std::sin(t), sign * 0.5 * c;
    }
  }
  scaleToUnit(m);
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
  scaleToUnit(m);
  return m;
}

Eigen::MatrixXd sc6() {
  Eigen::MatrixXd m(6, 3);
  m << 1, 0, 0, -1, 0, 0, 0, 1, 0, 0, -1, 0, 0, 0, 1, 0, 0, -1;
  return m;
}

double overlayRmsd(const Eigen::MatrixXd &refIn, const Eigen::MatrixXd &tgtIn) {
  if (refIn.rows() != tgtIn.rows() || refIn.rows() == 0) {
    return 1e300;
  }
  Eigen::MatrixXd ref = refIn;
  Eigen::MatrixXd tgt = tgtIn;
  scaleToUnit(ref);
  scaleToUnit(tgt);
  double best = 1e300;
  if (ira::available()) {
    ira::Match hit;
    if (ira::match(ref, tgt, hit) == 0) {
      best = hit.rmsd;
    }
  }
  // HCP A and B sites differ by a 60-degree turn. The sorted-row
  // correspondence only hits one orientation, so try the six in-plane
  // rotations. Keep whichever of IRA and Horn is tighter.
  for (int k = 0; k < 6; k++) {
    const double t = k * std::numbers::pi / 3.0;
    const double ct = std::cos(t);
    const double st = std::sin(t);
    Eigen::MatrixXd rot = tgt;
    for (int i = 0; i < rot.rows(); i++) {
      const double x = tgt(i, 0);
      const double y = tgt(i, 1);
      rot(i, 0) = ct * x - st * y;
      rot(i, 1) = st * x + ct * y;
    }
    Eigen::MatrixXd r = ref;
    sortRows(r);
    sortRows(rot);
    std::vector<double> quat;
    std::vector<double> perAtom;
    quat.reserve(4);
    double rmsd = 0.0;
    double scale = 1.0;
    if (absor::hornAbsOrientation(r, rot, quat, rmsd, perAtom, scale) == 0) {
      best = std::min(best, rmsd);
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

void soapOne(const Cloud &yCloud, const gen::FracBox &frame, int iatom,
             const std::vector<std::vector<int>> &nList,
             int nMax, int lMax, double rcut, double sigma, SoapLayout layout,
             double *spec) {
  if (iatom < 0 || iatom >= static_cast<int>(nList.size()) || nMax < 1 ||
      lMax < 0 || rcut <= 0.0) {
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
  std::vector<std::complex<double>> coeff(radial * stride);
  std::vector<std::complex<double>> angular(stride), ylm;
  angular[0] = 0.5 / std::sqrt(std::numbers::pi);
  ylm.reserve(static_cast<std::size_t>(2 * lMax + 1));
  // Store two factors per neighbour without materialising their outer product.
  std::vector<std::complex<double>> fields;
  std::vector<double> weights;
  auto addNeighbour = [&](const Vec3 &d) {
    const double r = std::sqrt(d[0] * d[0] + d[1] * d[1] + d[2] * d[2]);
    if (r <= 0.0 || r >= rcut) {
      return;
    }
    const std::array<double, 2> angles = {std::atan2(d[0], d[1]),
                                          std::acos(std::clamp(d[2] / r, -1.0, 1.0))};
    for (int l = 1; l <= lMax; ++l) {
      sph::spheriHarmoInto(l, angles, ylm);
      std::copy(ylm.begin(), ylm.end(), angular.data() + l * l);
    }
    if (!direct) fields.insert(fields.end(), angular.begin(), angular.end());
    for (std::size_t n = 0; n < radial; ++n) {
      const double rn = (static_cast<double>(n) + 0.5) * rcut / nMax;
      const double z = (r - rn) / sigma;
      const double g = std::exp(-z * z);
      if (direct) {
        auto *dst = coeff.data() + n * stride;
        for (std::size_t k = 0; k < stride; ++k) dst[k] += g * angular[k];
      } else {
        weights.push_back(g);
      }
    }
  };
  for (size_t j = 1; j < nList[static_cast<std::size_t>(iatom)].size(); j++) {
    int index = nList[static_cast<std::size_t>(iatom)][j];
    if (layout == SoapLayout::FullById) {
      const auto it = yCloud.idIndexMap.find(index);
      if (it == yCloud.idIndexMap.end()) continue;
      index = it->second;
    }
    const auto &pj = yCloud.pts[static_cast<size_t>(index)];
    const auto d =
        gen::relDistFromPoint(frame, yCloud, iatom, pj.x, pj.y, pj.z);
    addNeighbour({d[0], d[1], d[2]});
  }

  if (!direct && !weights.empty()) {
    const auto count = weights.size() / radial;
    if (count > static_cast<std::size_t>(std::numeric_limits<int>::max())) {
      throw std::length_error("SOAP neighbour count exceeds the reduction range");
    }
    const auto length = static_cast<int>(count);
    std::vector<double> re(count), im(count);
    for (std::size_t n = 0; n < radial; ++n) {
      for (std::size_t k = 0; k < stride; ++k) {
        for (std::size_t j = 0; j < count; ++j) {
          const auto term = weights[j * radial + n] * fields[j * stride + k];
          re[j] = term.real();
          im[j] = term.imag();
        }
        coeff[n * stride + k] = {seams::product::reduce(re.data(), length, sum),
                                 seams::product::reduce(im.data(), length, sum)};
      }
    }
  }

  std::size_t slot = 0;
  const auto levels = static_cast<std::size_t>(lMax) + 1;
  for (std::size_t n = 0; n < radial; ++n) {
    for (std::size_t np = n; np < radial; ++np) {
      for (int l = 0; l <= lMax; ++l) {
        const auto base = static_cast<std::size_t>(l * l);
        const auto *a = coeff.data() + n * stride + base;
        const auto *b = coeff.data() + np * stride + base;
        const int width = 2 * l + 1;
        double value;
        if (productMode == seams::product::Mode::Fp64) {
          std::complex<double> acc = 0.0;
          for (int m = 0; m < width; ++m) acc += a[m] * std::conj(b[m]);
          value = acc.real();
        } else {
          value = seams::product::hermitianRealValue(a, b, width, productMode);
        }
        if (layout == SoapLayout::PackedByIndex) {
          spec[slot++] = value;
        } else {
          const auto degree = static_cast<std::size_t>(l);
          spec[(n * radial + np) * levels + degree] = value;
          spec[(np * radial + n) * levels + degree] = value;
        }
      }
    }
  }
}

template <class Row>
void soapMany(const Cloud &cloud, const std::vector<std::vector<int>> &rows,
              int nMax, int lMax, double cutoff, double sigma,
              SoapLayout layout, Row row) {
  const auto frame = gen::makeFracBox(cloud);
  seams::RegionErrors errors;
#ifdef SEAMS_HAS_OPENMP
#pragma omp parallel for schedule(static) if (cloud.nop >= 64)
#endif
  for (int i = 0; i < cloud.nop; ++i) {
    errors.run([&] {
      soapOne(cloud, frame, i, rows, nMax, lMax, cutoff, sigma, layout,
              row(static_cast<std::size_t>(i)));
    });
  }
  errors.rethrow();
}

} // namespace

std::vector<chill::TemplateHit> chill::classifyTemplates(
    const Cloud &yCloud, const std::vector<int> &offsets, const std::vector<int> &cols,
    int kNeigh) {
  std::vector<std::vector<int>> rows(static_cast<std::size_t>(yCloud.nop));
  for (int i = 0; i < yCloud.nop && i + 1 < static_cast<int>(offsets.size()); ++i) {
    rows[static_cast<std::size_t>(i)].push_back(yCloud.pts[static_cast<std::size_t>(i)].atomID);
    const int a = offsets[static_cast<std::size_t>(i)];
    const int b = offsets[static_cast<std::size_t>(i) + 1];
    for (int k = a; k < b; ++k) {
      const int j = cols[static_cast<std::size_t>(k)];
      if (j >= 0 && j < yCloud.nop) {
        rows[static_cast<std::size_t>(i)].push_back(
            yCloud.pts[static_cast<std::size_t>(j)].atomID);
      }
    }
  }
  return classifyTemplates(yCloud, rows, kNeigh);
}

std::vector<chill::TemplateHit> chill::classifyTemplates(
    const Cloud &yCloud, const std::vector<std::vector<int>> &nList,
    int kNeigh) {
  std::vector<TemplateHit> out(static_cast<std::size_t>(yCloud.nop));
  const struct {
    CrystalKind kind;
    const char *name;
    Eigen::MatrixXd (*make)();
    int k;
  } templates[] = {{CrystalKind::fcc, "fcc", fcc12, 12},
                   {CrystalKind::hcp, "hcp", hcp12, 12},
                   {CrystalKind::bcc, "bcc", bcc8, 8},
                   {CrystalKind::sc, "sc", sc6, 6}};
  const Eigen::MatrixXd refMats[] = {fcc12(), hcp12(), bcc8(), sc6()};

  seams::RegionErrors errors;
#ifdef SEAMS_HAS_OPENMP
#pragma omp parallel for schedule(static) if (yCloud.nop >= 64)
#endif
  for (int i = 0; i < yCloud.nop; i++) {
    errors.run([&] {
      TemplateHit best;
      for (int t = 0; t < 4; t++) {
        const auto &tmpl = templates[t];
        if (kNeigh > 0 && kNeigh < tmpl.k) {
          continue;
        }
        auto shell = shellOf(yCloud, nList, i, tmpl.k);
        if (shell.rows() < tmpl.k) {
          continue;
        }
        if (shell.rows() > tmpl.k) {
          shell.conservativeResize(tmpl.k, 3);
        }
        const double rmsd = overlayRmsd(refMats[t], shell);
        if (rmsd < best.rmsd) {
          best.kind = tmpl.kind;
          best.name = tmpl.name;
          best.rmsd = rmsd;
        }
      }
      // A first-neighbour-unit RMSD above 0.35 is not a lattice shell
      if (best.rmsd > 0.35) {
        best.kind = CrystalKind::other;
        best.name = "other";
      }
      out[static_cast<size_t>(i)] = best;
    });
  }
  errors.rethrow();
  return out;
}

std::vector<double> chill::soapSpectrum(
    const Cloud &yCloud, int iatom, const std::vector<std::vector<int>> &nList,
    int nMax, int lMax, double rcut) {
  constexpr auto layout = SoapLayout::FullById;
  std::vector<double> spec(soapWidth(nMax, lMax, layout));
  if (!spec.empty()) {
    soapOne(yCloud, gen::makeFracBox(yCloud), iatom, nList, nMax, lMax, rcut,
            rcut / nMax, layout, spec.data());
  }
  return spec;
}

std::vector<std::vector<double>> chill::soapSpectrumAll(
    const Cloud &yCloud, const std::vector<std::vector<int>> &nList, int nMax,
    int lMax, double rcut) {
  constexpr auto layout = SoapLayout::FullById;
  const auto width = soapWidth(nMax, lMax, layout);
  std::vector<std::vector<double>> out(static_cast<size_t>(yCloud.nop));
  if (width) {
    soapMany(yCloud, nList, nMax, lMax, rcut, rcut / nMax, layout,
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

void chill::writePackedSoap(const Cloud &cloud, int nMax, int lMax,
                            double cutoff, double sigma, double *values) {
  const auto width = packedSoapWidth(nMax, lMax);
  const auto rows = nneigh::getNewNeighbourListByIndex(cloud, cutoff);
  if (rows.size() != static_cast<std::size_t>(cloud.nop)) {
    throw std::invalid_argument("SOAP requires a periodic cell");
  }
  soapMany(cloud, rows, nMax, lMax, cutoff, sigma, SoapLayout::PackedByIndex,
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
  const int n = static_cast<int>(X.size());
  Eigen::MatrixXd A(n, nFeat);
  for (int i = 0; i < n; i++) {
    for (int j = 0; j < nFeat; j++) {
      A(i, j) = X[static_cast<size_t>(i)][static_cast<size_t>(j)];
    }
  }
  const Eigen::MatrixXd gram =
      A.transpose() * A +
      ridge * Eigen::MatrixXd::Identity(nFeat, nFeat);
  const Eigen::LDLT<Eigen::MatrixXd> dec(gram);
  for (int c = 0; c < nClasses; c++) {
    Eigen::VectorXd t(n);
    for (int i = 0; i < n; i++) {
      t(i) = (y[static_cast<size_t>(i)] == c) ? 1.0 : 0.0;
    }
    const Eigen::VectorXd w = dec.solve(A.transpose() * t);
    for (int j = 0; j < nFeat; j++) {
      weights[static_cast<size_t>(c * nFeat + j)] = w(j);
    }
  }
}

int chill::LinearClassifier::predict(const std::vector<double> &x) const {
  if (nClasses == 0 || static_cast<int>(x.size()) != nFeat) {
    return 0;
  }
  int best = 0;
  double bestScore = -1e300;
  for (int c = 0; c < nClasses; c++) {
    double s = 0.0;
    for (int j = 0; j < nFeat; j++) {
      s += weights[static_cast<size_t>(c * nFeat + j)] *
           x[static_cast<size_t>(j)];
    }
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
