//-----------------------------------------------------------------------------------
// d-SEAMS - Deferred Structural Elucidation Analysis for Molecular Simulations
//
// Copyright (c) 2018--present d-SEAMS core team
//
// SPDX-License-Identifier: MIT
//-----------------------------------------------------------------------------------

#include <site_tree.hpp>

#include <euclidean_mic.hpp>
#include <team_run.hpp>

#include <bit>
#include <stdexcept>

namespace seams::sites {

namespace {

// A box with no more sites than this is not halved.
constexpr std::size_t kLeafSites = 16;
// The spacing of the sites is taken from boxes with half to all of this many.
constexpr std::size_t kSpacingSites = 32;
static_assert(2 * kLeafSites <= kSpacingSites,
              "the sites of a last box share one spacing");
// A team shares out the boxes of a level down to the level with this many, and
// from there on whole branches.
constexpr std::size_t kBranches = 64;
// The calling thread makes the tree of fewer sites than this alone.
constexpr std::size_t kSharedSites = 2048;
// A reduced box vector has at most this many times each box vector, and a site
// is at most this many periods away.
constexpr double kMostMultiples = 1073741824.0;
// The covering radius spans at most this many periods along an axis. A search
// goes a few such radii far and counts the periods with an int.
constexpr double kMostAcross = 67108864.0;
// Sites at one place have at least this share of the spacing that the sites
// would have if they filled the box.
constexpr double kLeastSpacing = 1e-6;

// The middle of the longest run of zeros around the 64 parts of a period, as a
// share of the period, or its begin when no part is empty.
double middleOfGap(std::uint64_t filled) {
  constexpr int kParts = std::numeric_limits<std::uint64_t>::digits;
  int longest = 0;
  int end = 0;
  // A run may go on past the end of the period.
  for (int part = 0, run = 0; part < 2 * kParts; ++part) {
    run = (filled >> (part % kParts) & 1U) != 0 ? 0 : run + 1;
    if (run > longest) {
      longest = run;
      end = part + 1;
    }
  }
  const double middle = (end - 0.5 * longest) / kParts;
  return longest == 0 ? 0.0 : middle - floorInt(middle);
}

} // namespace

Lattice latticeOf(const gen::FracBox &box) {
  gen::mic::Obtuse reduced;
  try {
    reduced = gen::mic::obtuseSuperbasis(
        {box.lx, 0.0, 0.0}, {box.xy, box.ly, 0.0}, {box.xz, box.yz, box.lz});
  } catch (const gen::mic::RangeError &) {
    reduced.ok = false;
  }
  Lattice lattice;
  for (std::size_t k = 0; k < lattice.faces.size(); ++k) {
    for (std::size_t n = 0; n < 3; ++n) {
      const double times = reduced.relCoef[n][k];
      if (!reduced.ok || !(std::fabs(times) <= kMostMultiples)) {
        throw std::invalid_argument(
            "Voronoi cells need a box whose vectors can be reduced");
      }
      lattice.faces[k].times[n] = static_cast<std::int64_t>(times);
      lattice.faces[k].vector[n] = reduced.rel[n][k];
    }
  }
  // The longest one comes last, so that a search leaves out empty space in
  // whole layers of periods.
  std::array<int, 3> shortest{reduced.babaiAt[0], reduced.babaiAt[1],
                              reduced.babaiAt[2]};
  std::stable_sort(shortest.begin(), shortest.end(), [&](int a, int b) {
    return reduced.halfN2[a] < reduced.halfN2[b];
  });
  for (std::size_t k = 0; k < 3; ++k) {
    lattice.basis[k] = lattice.faces[static_cast<std::size_t>(shortest[k])];
    const Vec3 &vector = lattice.basis[k].vector;
    lattice.covering += 0.5 * std::sqrt(dot(vector, vector));
  }
  return lattice;
}

SiteTree::SiteTree(const gen::FracBox &box, const Lattice &lattice,
                   std::span<const double> xyz, std::span<const double> radii,
                   double largest)
    : axes_(lattice.basis),
      leaves_(std::bit_ceil((xyz.size() / 3 + kLeafSites - 1) / kLeafSites)),
      boxes_(2 * leaves_) {
  const std::size_t sites = xyz.size() / 3;
  turn();
  for (std::size_t k = 0; k < 3; ++k) {
    // Nothing is looked up for a site alone.
    if (sites > 1 && !(lean_[k][k] * kMostAcross >= lattice.covering)) {
      tooThin();
    }
  }
  std::array<Vec3, 3> across{};
  std::array<double, 3> volume{};
  for (std::size_t k = 0; k < 3; ++k) {
    addCross(across[k], axes_[(k + 1) % 3].vector, axes_[(k + 2) % 3].vector);
    volume[k] = dot(across[k], axes_[k].vector);
  }
  std::vector<Site> loose(sites);
  const bool shared = sites >= kSharedSites;
  const auto parts =
      static_cast<std::size_t>(shared ? team::parts(team::width()) : 1);
  const auto given = [&](std::size_t site) {
    return minus({xyz[3 * site], xyz[3 * site + 1], xyz[3 * site + 2]},
                 {box.ox, box.oy, box.oz});
  };
  // The shares of the axes at each site, and for each part of the sites a bit
  // for every 64th of an axis that holds one.
  std::vector<std::array<std::uint64_t, 3>> filled(parts);
  const auto share = [&](std::size_t number) {
    std::array<std::uint64_t, 3> bits{};
    const std::size_t end = firstOf(number + 1, parts, sites);
    for (std::size_t site = firstOf(number, parts, sites); site < end; ++site) {
      const Vec3 at = given(site);
      Site &one = loose[site];
      for (std::size_t k = 0; k < 3; ++k) {
        const double times = dot(across[k], at) / volume[k];
        if (!(std::fabs(times) <= kMostMultiples)) {
          if (!std::isfinite(at[0]) || !std::isfinite(at[1]) ||
              !std::isfinite(at[2])) {
            throw std::invalid_argument("a coordinate is not finite");
          }
          tooFar();
        }
        one.turns[k] = floorInt(times);
        one.at[k] = times - one.turns[k];
        bits[k] |= std::uint64_t{1} << std::min(floorInt(64.0 * one.at[k]), 63);
      }
    }
    filled[number] = bits;
  };
  // Where the period begins, in shares of its axes.
  Vec3 begin{};
  const auto choose = [&] {
    for (std::size_t k = 0; k < 3; ++k) {
      std::uint64_t bits = 0;
      for (const auto &part : filled) {
        bits |= part[k];
      }
      begin[k] = middleOfGap(bits);
    }
  };
  // The lowest and the highest site of each part along the turned axes.
  std::vector<std::pair<Vec3, Vec3>> ends(parts);
  const auto wrap = [&](std::size_t number) {
    constexpr double kFar = std::numeric_limits<double>::infinity();
    Vec3 low{kFar, kFar, kFar};
    Vec3 high{-kFar, -kFar, -kFar};
    const std::size_t end = firstOf(number + 1, parts, sites);
    for (std::size_t site = firstOf(number, parts, sites); site < end; ++site) {
      Site &one = loose[site];
      for (std::size_t k = 0; k < 3; ++k) {
        one.turns[k] -= one.at[k] < begin[k] ? 1 : 0;
      }
      one.at = minus(given(site), period(one.turns));
      for (std::size_t k = 0; k < 3; ++k) {
        const double along = dot(turned_[k], one.at);
        low[k] = std::min(low[k], along);
        high[k] = std::max(high[k], along);
      }
      const double radius = radii.empty() ? 0.0 : radii[site];
      one.below = (largest - radius) * (largest + radius);
      one.number = static_cast<int>(site);
    }
    ends[number] = {low, high};
  };
  const double whole = std::cbrt(box.lx) * std::cbrt(box.ly) *
                       std::cbrt(box.lz) /
                       std::cbrt(static_cast<double>(sites));
  spacing_.resize(leaves_);
  x_.resize(sites);
  y_.resize(sites);
  z_.resize(sites);
  below_.resize(sites);
  radius_.resize(sites);
  site_.resize(sites);
  place_.resize(sites);
  given_.resize(sites);
  const auto keep = [&](std::size_t number) {
    const std::size_t end = firstOf(number + 1, parts, sites);
    for (std::size_t place = firstOf(number, parts, sites); place < end;
         ++place) {
      const Site &one = loose[place];
      const auto site = static_cast<std::size_t>(one.number);
      x_[place] = one.at[0];
      y_[place] = one.at[1];
      z_[place] = one.at[2];
      below_[place] = one.below;
      radius_[place] = radii.empty() ? 0.0 : radii[site];
      site_[place] = one.number;
      place_[site] = place;
      given_[place] = inBox(one.turns);
    }
  };
  // A last box has the spacing of the smallest box about it with enough sites.
  const auto space = [&](std::size_t number) {
    const std::size_t end = firstOf(number + 1, parts, leaves_);
    for (std::size_t leaf = firstOf(number, parts, leaves_); leaf < end;
         ++leaf) {
      std::size_t holds = leaves_ + leaf;
      while (holds > 0 && 2 * sitesOf(holds) < kSpacingSites) {
        holds /= 2;
      }
      spacing_[leaf] = holds > 0 ? spacingIn(holds, whole) : whole;
    }
  };
  const std::size_t branches = std::min(leaves_, kBranches);
  const auto branch = [&](std::size_t number) {
    for (std::size_t many = 1; many * branches <= leaves_; many *= 2) {
      const std::size_t first = many * (branches + number);
      for (std::size_t held = first; held < first + many; ++held) {
        bound(loose, held);
      }
    }
  };
  // The sites are wrapped into one period, every level down to the branches is
  // bounded and halved, then each branch, and the sites go to their places.
  std::vector<std::size_t> stages{parts, 1, parts};
  for (std::size_t many = 1; many < branches; many *= 2) {
    stages.push_back(many);
  }
  stages.push_back(branches);
  stages.push_back(parts);
  const auto part = [&](std::size_t stage, std::size_t number, int) {
    if (stage == 0) {
      share(number);
    } else if (stage == 1) {
      choose();
    } else if (stage == 2) {
      wrap(number);
    } else if (stage + 1 == stages.size()) {
      keep(number);
      space(number);
    } else if (stage + 2 == stages.size()) {
      branch(number);
    } else {
      bound(loose, stages[stage] + number);
    }
  };
  if (shared) {
    team::run(stages, part);
  } else {
    for (std::size_t stage = 0; stage < stages.size(); ++stage) {
      for (std::size_t number = 0; number < stages[stage]; ++number) {
        part(stage, number, 0);
      }
    }
  }
  low_ = ends[0].first;
  Vec3 high = ends[0].second;
  for (std::size_t k = 0; k < 3; ++k) {
    for (const auto &[lowest, highest] : ends) {
      low_[k] = std::min(low_[k], lowest[k]);
      high[k] = std::max(high[k], highest[k]);
    }
    more_[k] = high[k] - low_[k] - lean_[k][k];
  }
}

void SiteTree::tooFar() {
  throw std::invalid_argument("a site is too many periods away from the box");
}

void SiteTree::tooThin() {
  throw std::invalid_argument("the box is too thin for the cells of its sites");
}

void SiteTree::gather(std::size_t leaf, double radius, Gathered &found) const {
  const Box &box = boxes_[leaves_ + leaf];
  found.spans.clear();
  found.x.clear();
  found.y.clear();
  found.z.clear();
  around(
      box.low, box.high, [&](double) { return radius * radius; },
      [&](std::size_t first, std::size_t last,
          const std::array<int, 3> &periods, const Vec3 &moved) {
        const std::size_t begin = found.x.size();
        found.spans.push_back(
            {first, begin, begin + last - first, inBox(periods)});
        for (std::size_t k = first; k < last; ++k) {
          found.x.push_back(x_[k] + moved[0]);
          found.y.push_back(y_[k] + moved[1]);
          found.z.push_back(z_[k] + moved[2]);
        }
      });
}

SiteTree::Box SiteTree::about(std::span<const Site> sites) {
  Box box{sites.front().at, sites.front().at, sites.front().below};
  for (const Site &one : sites) {
    for (std::size_t k = 0; k < 3; ++k) {
      box.low[k] = std::min(box.low[k], one.at[k]);
      box.high[k] = std::max(box.high[k], one.at[k]);
    }
    box.least = std::min(box.least, one.below);
  }
  return box;
}

std::size_t SiteTree::sitesOf(std::size_t box) const {
  const std::size_t many = std::bit_floor(box);
  const std::size_t number = box - many;
  return firstOf(number + 1, many, sites()) - firstOf(number, many, sites());
}

std::size_t SiteTree::longest(const Box &box) {
  const Vec3 edges = minus(box.high, box.low);
  return static_cast<std::size_t>(std::max_element(edges.begin(), edges.end()) -
                                  edges.begin());
}

void SiteTree::bound(std::vector<Site> &loose, std::size_t box) {
  const std::size_t sites = loose.size();
  const std::size_t many = std::bit_floor(box);
  const std::size_t number = box - many;
  const std::size_t first = firstOf(number, many, sites);
  const std::size_t last = firstOf(number + 1, many, sites);
  const std::span<Site> held(loose.data() + first, last - first);
  boxes_[box] = about(held);
  if (many == leaves_) {
    std::sort(held.begin(), held.end(),
              [](const Site &a, const Site &b) { return a.number < b.number; });
    return;
  }
  const std::size_t across = longest(boxes_[box]);
  const std::size_t middle = firstOf(2 * number + 1, 2 * many, sites);
  std::nth_element(held.begin(),
                   held.begin() + static_cast<std::ptrdiff_t>(middle - first),
                   held.end(), [across](const Site &a, const Site &b) {
                     return a.at[across] != b.at[across]
                                ? a.at[across] < b.at[across]
                                : a.number < b.number;
                   });
}

// Edge of the cube that each site of a box has, no longer than `most`. The box
// ends halfway to the sites on the other side of each plane that halves a box
// about it, though no farther than half of that edge from its own sites.
double SiteTree::spacingIn(std::size_t box, double most) const {
  const Box &own = boxes_[box];
  Vec3 under{most, most, most};
  Vec3 over = under;
  for (std::size_t part = box; part > 1; part /= 2) {
    const std::size_t axis = longest(boxes_[part / 2]);
    const double lower = boxes_[part - part % 2].high[axis];
    const double upper = boxes_[part - part % 2 + 1].low[axis];
    const double plane = 0.5 * (lower + upper);
    if (part % 2 == 0) {
      over[axis] = std::min(over[axis], plane - own.high[axis]);
    } else {
      under[axis] = std::min(under[axis], own.low[axis] - plane);
    }
  }
  double spacing = most;
  for (int step = 0; step < 6; ++step) {
    const double half = 0.5 * spacing;
    double room = 1.0 / static_cast<double>(sitesOf(box));
    for (std::size_t k = 0; k < 3; ++k) {
      room *= own.high[k] - own.low[k] + std::min(under[k], half) +
              std::min(over[k], half);
    }
    spacing = std::min(std::cbrt(room), most);
  }
  return std::max(spacing, kLeastSpacing * most);
}

// Axes in which the vectors are the rows of a lower triangle.
void SiteTree::turn() {
  for (std::size_t k = 0; k < 3; ++k) {
    Vec3 rest = axes_[k].vector;
    for (std::size_t m = 0; m < k; ++m) {
      lean_[k][m] = dot(turned_[m], rest);
      for (std::size_t n = 0; n < 3; ++n) {
        rest[n] -= lean_[k][m] * turned_[m][n];
      }
    }
    lean_[k][k] = std::sqrt(dot(rest, rest));
    for (std::size_t n = 0; n < 3; ++n) {
      turned_[k][n] = rest[n] / lean_[k][k];
    }
  }
}

} // namespace seams::sites
