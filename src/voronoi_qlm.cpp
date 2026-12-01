//-----------------------------------------------------------------------------------
// d-SEAMS - Deferred Structural Elucidation Analysis for Molecular Simulations
//
// Copyright (c) 2018--present d-SEAMS core team
//
// SPDX-License-Identifier: MIT
//-----------------------------------------------------------------------------------

#include <voronoi_qlm.hpp>

#include <generic.hpp>
#include <neighbours.hpp>

#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <limits>
#include <numbers>
#include <tuple>
#include <vector>

namespace {

using Vec3 = std::array<double, 3>;
using Polygon = std::vector<std::array<double, 2>>;

void removeFlatVertices(Polygon &face, double lengthTolerance) {
  for (std::size_t v = 0; face.size() > 3 && v < face.size();) {
    const auto &prev = face[(v + face.size() - 1) % face.size()];
    const auto &tip = face[v];
    const auto &next = face[(v + 1) % face.size()];
    const double ax = tip[0] - prev[0];
    const double ay = tip[1] - prev[1];
    const double bx = next[0] - tip[0];
    const double by = next[1] - tip[1];
    const double cross = std::abs(ax * by - ay * bx);
    const double length = std::abs(ax) + std::abs(ay) + std::abs(bx) + std::abs(by);
    if (ax * bx + ay * by >= -lengthTolerance * lengthTolerance &&
        cross <= lengthTolerance * length) {
      face.erase(face.begin() + static_cast<std::ptrdiff_t>(v));
      if (v != 0) {
        --v;
      }
    } else {
      ++v;
    }
  }
}

/**
 * @details One facet of a Voronoi cell, computed in the plane that carries
 *  it. The facet toward neighbour j lies on the perpendicular bisector of the
 *  displacement to j; it is the bisector's large in-plane square clipped
 *  against the half-space of every other candidate's bisector. Working facet
 *  by facet keeps the geometry two-dimensional: each clip is a
 *  Sutherland-Hodgman pass of a convex polygon against a half-plane, which
 *  avoids maintaining full polyhedron topology and its degeneracies.
 * @param[in] target Index into @a disp of the neighbour whose facet is wanted.
 * @param[in] disp Minimum-image displacements to every candidate.
 * @param[in] halfExtent Half-width of the starting square on the plane.
 * @param[in,out] maxVertexDistSq Running maximum of the squared distance
 *  from the central particle to any vertex of a surviving facet polygon;
 *  feeds the exactness certificate.
 * @param[out] vertices Cartesian vertex offsets if geometry is requested.
 * @return The facet area; zero when the candidates close the facet off.
 */
double facetArea(size_t target, const std::vector<Vec3> &disp,
                 double halfExtent, double &maxVertexDistSq,
                 Polygon &poly, Polygon &next,
                 std::vector<Vec3> *vertices) {
  if (vertices != nullptr) {
    vertices->clear();
  }
  const Vec3 &d = disp[target];
  const double r = std::sqrt(d[0] * d[0] + d[1] * d[1] + d[2] * d[2]);
  if (r <= 0.0) {
    return 0.0;
  }
  const Vec3 u = {d[0] / r, d[1] / r, d[2] / r};

  // Orthonormal basis in the bisector plane
  Vec3 e1 = (std::fabs(u[0]) < 0.9) ? Vec3{1.0, 0.0, 0.0} : Vec3{0.0, 1.0, 0.0};
  const double proj = e1[0] * u[0] + e1[1] * u[1] + e1[2] * u[2];
  for (int k = 0; k < 3; k++) {
    e1[static_cast<std::size_t>(k)] -= proj * u[static_cast<std::size_t>(k)];
  }
  const double n1 =
      std::sqrt(e1[0] * e1[0] + e1[1] * e1[1] + e1[2] * e1[2]);
  for (int k = 0; k < 3; k++) {
    e1[static_cast<std::size_t>(k)] /= n1;
  }
  const Vec3 e2 = {u[1] * e1[2] - u[2] * e1[1], u[2] * e1[0] - u[0] * e1[2],
                   u[0] * e1[1] - u[1] * e1[0]};

  // Starting polygon: a large square about the plane's foot point (r/2) u
  poly.clear();
  poly.push_back({-halfExtent, -halfExtent});
  poly.push_back({halfExtent, -halfExtent});
  poly.push_back({halfExtent, halfExtent});
  poly.push_back({-halfExtent, halfExtent});
  const double h = 0.5 * r;

  next.clear();
  for (size_t k = 0; k < disp.size(); k++) {
    if (k == target || poly.empty()) {
      continue;
    }
    const Vec3 &dk = disp[k];
    const double rk =
        std::sqrt(dk[0] * dk[0] + dk[1] * dk[1] + dk[2] * dk[2]);
    if (rk <= 0.0) {
      continue;
    }
    // In-plane constraint: (h u + a e1 + b e2) . dk <= rk^2 / 2
    const double c0 = h * (u[0] * dk[0] + u[1] * dk[1] + u[2] * dk[2]);
    const double ca = e1[0] * dk[0] + e1[1] * dk[1] + e1[2] * dk[2];
    const double cb = e2[0] * dk[0] + e2[1] * dk[1] + e2[2] * dk[2];
    const double halfNormSq = 0.5 * rk * rk;
    const double rhs = halfNormSq - c0;
    const double roundoff = 32.0 * std::numeric_limits<double>::epsilon() *
                            (halfNormSq + std::abs(c0) + halfExtent * (std::abs(ca) + std::abs(cb)));
    const auto signedSide = [&](const auto &point) {
      const double side = ca * point[0] + cb * point[1] - rhs;
      return std::abs(side) <= roundoff ? 0.0 : side;
    };

    next.clear();
    const size_t nv = poly.size();
    double fp = signedSide(poly.front());
    for (size_t v = 0; v < nv; v++) {
      const auto &p = poly[v];
      const auto &q = poly[(v + 1) % nv];
      const double fq = signedSide(q);
      if (fp <= 0.0) {
        next.push_back(p);
      }
      if ((fp < 0.0 && fq > 0.0) || (fp > 0.0 && fq < 0.0)) {
        const double t = fp / (fp - fq);
        next.push_back({p[0] + t * (q[0] - p[0]), p[1] + t * (q[1] - p[1])});
      }
      fp = fq;
    }
    poly.swap(next);
  }

  if (poly.size() < 3) {
    return 0.0;
  }
  double area = 0.0;
  for (size_t v = 0; v < poly.size(); v++) {
    const auto &p = poly[v];
    const auto &q = poly[(v + 1) % poly.size()];
    area += p[0] * q[1] - q[0] * p[1];
    // A vertex at in-plane (a, b) sits at squared distance h^2 + a^2 + b^2
    // from the central particle
    maxVertexDistSq =
        std::max(maxVertexDistSq, h * h + p[0] * p[0] + p[1] * p[1]);
  }
  if (vertices != nullptr) {
    removeFlatVertices(poly, 64.0 * std::numeric_limits<double>::epsilon() * halfExtent);
    vertices->reserve(poly.size());
    // The bond-order convention points from the neighbour to the centre.
    // Invert the offsets and reverse the winding for outward-facing polygons.
    for (auto p = poly.rbegin(); p != poly.rend(); ++p) {
      Vec3 offset{};
      for (std::size_t axis = 0; axis < 3; ++axis) {
        offset[axis] = -(h * u[axis] + (*p)[0] * e1[axis] + (*p)[1] * e2[axis]);
      }
      vertices->push_back(offset);
    }
  }
  return 0.5 * std::fabs(area);
}

std::vector<chill::VoronoiWeights> voronoiFacets(
    const molSys::PointCloud<molSys::Point<double>, double> &yCloud,
    double candidateCutoff, std::vector<chill::VoronoiCell> *geometry) {
  std::vector<chill::VoronoiWeights> result(static_cast<std::size_t>(yCloud.nop));
  if (result.empty() || !gen::makeFracBox(yCloud).ok ||
      !std::isfinite(candidateCutoff) || candidateCutoff <= 0.0) {
    return result;
  }
  const auto box = nneigh::lammpsBoxToLinkcell(yCloud.box, yCloud.boxLow);
  std::vector<double> xyz;
  xyz.reserve(3 * result.size());
  for (const auto &site : yCloud.pts) {
    xyz.insert(xyz.end(), {site.x, site.y, site.z});
  }
  std::vector<std::size_t> offsets(result.size() + 1);

  // Cells that fail the certificate widen the image search.
  constexpr int kMaxEnlarge = 6;
  double cutoff = candidateCutoff;
  for (int attempt = 0; attempt <= kMaxEnlarge; ++attempt, cutoff *= 1.5) {
    const double searchRadius = std::nextafter(cutoff, std::numeric_limits<double>::infinity());
    if (!std::isfinite(searchRadius * searchRadius)) {
      break;
    }
    auto pairs = linkcell::pairs_within(xyz.data(), result.size(), box, searchRadius);
    std::sort(pairs.begin(), pairs.end(), [](const auto &a, const auto &b) {
      return std::tie(a.i, a.j, a.shift) < std::tie(b.i, b.j, b.shift);
    });
    std::size_t row = 0;
    for (int i = 0; i < yCloud.nop; ++i) {
      while (row < pairs.size() && pairs[row].i == i) {
        ++row;
      }
      offsets[static_cast<std::size_t>(i) + 1] = row;
    }

    int pending = 0;
    const double cutoffSq = cutoff * cutoff;
#pragma omp parallel if (yCloud.nop >= 128) reduction(+ : pending)
    {
      std::vector<Vec3> disp;
      std::vector<int> who;
      std::vector<std::array<int, 3>> shifts;
      std::vector<std::vector<Vec3>> vertices;
      std::vector<double> areas;
      std::vector<std::array<double, 2>> poly;
      std::vector<std::array<double, 2>> next;
      poly.reserve(32);
      next.reserve(32);
#pragma omp for schedule(guided)
      for (int i = 0; i < yCloud.nop; ++i) {
        const auto site = static_cast<std::size_t>(i);
        auto &cell = result[site];
        if (cell.certified) {
          continue;
        }
        disp.clear();
        who.clear();
        shifts.clear();
        for (std::size_t p = offsets[site]; p < offsets[site + 1]; ++p) {
          const auto &pair = pairs[p];
          if (pair.dist2 <= 0.0) {
            continue;
          }
          Vec3 dr{};
          const auto other = static_cast<std::size_t>(pair.j);
          for (std::size_t axis = 0; axis < 3; ++axis) {
            dr[axis] = xyz[3 * site + axis] - xyz[3 * other + axis] -
                       pair.shift[0] * box.a[axis] - pair.shift[1] * box.b[axis] -
                       pair.shift[2] * box.c[axis];
          }
          disp.push_back(dr);
          who.push_back(pair.j);
          if (geometry != nullptr) {
            shifts.push_back(pair.shift);
          }
        }
        double total = 0.0;
        double maxVertexDistSq = 0.0;
        areas.resize(disp.size());
        if (geometry != nullptr) {
          vertices.resize(disp.size());
        }
        for (std::size_t t = 0; t < disp.size(); ++t) {
          auto *faceVertices = geometry == nullptr ? nullptr : &vertices[t];
          areas[t] = facetArea(t, disp, cutoff, maxVertexDistSq, poly, next, faceVertices);
          total += areas[t];
        }
        cell.neighbours.clear();
        cell.weights.clear();
        cell.displacements.clear();
        // Outside the search radius no bisector can reach these vertices.
        cell.certified = total > 0.0 && maxVertexDistSq <= 0.25 * cutoffSq;
        pending += !cell.certified;

        if (geometry != nullptr) {
          if (cell.certified) {
            auto &shape = (*geometry)[site];
            shape.certified = true;
            const double minArea = 32.0 * std::numeric_limits<double>::epsilon() * total;
            for (std::size_t t = 0; t < disp.size(); ++t) {
              if (areas[t] > minArea) {
                const auto &d = disp[t];
                shape.volume += areas[t] * std::hypot(d[0], d[1], d[2]) / 6.0;
                shape.surfaceArea += areas[t];
                shape.faces.push_back({who[t], shifts[t], areas[t], std::move(vertices[t])});
              }
            }
          }
          continue;
        }

        double kept = 0.0;
        for (std::size_t t = 0; t < disp.size(); ++t) {
          if (areas[t] > 1e-9 * total) {
            cell.neighbours.push_back(who[t]);
            cell.weights.push_back(areas[t]);
            cell.displacements.push_back(disp[t]);
            kept += areas[t];
          }
        }
        for (double &weight : cell.weights) {
          weight /= kept;
        }
      }
    }
    if (pending == 0) {
      break;
    }
  }
  return result;
}

chill::SteinhardtQl steinhardtQlFromCells(
    const molSys::PointCloud<molSys::Point<double>, double> &yCloud,
    const std::vector<chill::VoronoiWeights> &cells, int orderL) {
  chill::SteinhardtQl result;
  result.ql.assign(static_cast<std::size_t>(yCloud.nop), 0.0);
  result.qlBar.assign(static_cast<std::size_t>(yCloud.nop), 0.0);
  if (orderL != 3 && orderL != 4 && orderL != 6 && orderL != 8) {
    return result;
  }
  const int nComp = 2 * orderL + 1;
  const double prefactor = 4.0 * std::numbers::pi / (2.0 * orderL + 1.0);

  // Weighted q_lm(i) = sum_j w_ij Y_lm(u_ij), the facet weights replacing the
  // 1/N_b of the unweighted parameter
  std::vector<std::complex<double>> qlm(
      static_cast<size_t>(yCloud.nop) * static_cast<std::size_t>(nComp), {0.0, 0.0});
  for (int i = 0; i < yCloud.nop; i++) {
    const auto &cell = cells[static_cast<std::size_t>(i)];
    for (size_t k = 0; k < cell.neighbours.size(); k++) {
      const auto d = cell.displacements.empty() ? gen::relDist(yCloud, i, cell.neighbours[k])
                                               : cell.displacements[k];
      // radialCoord carries the r > 0 guard
      const std::array<double, 2> angles = sph::radialCoord(d);
      const auto ylm = sph::spheriHarmo(orderL, angles);
      for (int m = 0; m < nComp; m++) {
        qlm[static_cast<size_t>(i) * static_cast<std::size_t>(nComp) + static_cast<std::size_t>(m)] += cell.weights[k] * ylm[static_cast<std::size_t>(m)];
      }
    }
  }

  for (int i = 0; i < yCloud.nop; i++) {
    const size_t row = static_cast<size_t>(i) * static_cast<std::size_t>(nComp);
    double sumLocal = 0.0;
    for (int m = 0; m < nComp; m++) {
      sumLocal += std::norm(qlm[row + static_cast<std::size_t>(m)]);
    }
    result.ql[static_cast<std::size_t>(i)] = std::sqrt(prefactor * sumLocal);

    // Lechner-Dellago average of the weighted q_lm over the particle and its
    // facet neighbours
    std::vector<std::complex<double>> bar(qlm.begin() + static_cast<std::ptrdiff_t>(row),
                                          qlm.begin() + static_cast<std::ptrdiff_t>(row) + nComp);
    int contributing = 1;
    for (const int j : cells[static_cast<std::size_t>(i)].neighbours) {
      const size_t jRow = static_cast<size_t>(j) * static_cast<std::size_t>(nComp);
      for (int m = 0; m < nComp; m++) {
        bar[static_cast<std::size_t>(m)] += qlm[jRow + static_cast<std::size_t>(m)];
      }
      contributing++;
    }
    double sumBar = 0.0;
    for (int m = 0; m < nComp; m++) {
      bar[static_cast<std::size_t>(m)] /= static_cast<double>(contributing);
      sumBar += std::norm(bar[static_cast<std::size_t>(m)]);
    }
    result.qlBar[static_cast<std::size_t>(i)] = std::sqrt(prefactor * sumBar);
  }
  return result;
}

} // namespace

std::vector<chill::VoronoiWeights> chill::voronoiFacetWeights(
    const molSys::PointCloud<molSys::Point<double>, double> &yCloud,
    double candidateCutoff) {
  return voronoiFacets(yCloud, candidateCutoff, nullptr);
}

std::vector<chill::VoronoiCell> chill::voronoiCells(
    const molSys::PointCloud<molSys::Point<double>, double> &yCloud,
    double candidateCutoff) {
  std::vector<VoronoiCell> geometry(static_cast<std::size_t>(yCloud.nop));
  voronoiFacets(yCloud, candidateCutoff, &geometry);
  return geometry;
}

chill::SteinhardtQl chill::steinhardtQlVoronoi(
    const molSys::PointCloud<molSys::Point<double>, double> &yCloud,
    double candidateCutoff, int orderL) {
  return steinhardtQlFromCells(yCloud, chill::voronoiFacetWeights(yCloud, candidateCutoff),
                               orderL);
}

chill::SteinhardtQl chill::steinhardtQlVoronoi(
    const molSys::PointCloud<molSys::Point<double>, double> &yCloud,
    const std::vector<chill::VoronoiWeights> &cells, int orderL) {
  return steinhardtQlFromCells(yCloud, cells, orderL);
}
