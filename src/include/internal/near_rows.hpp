// SPDX-FileCopyrightText: 2018-present Rohit Goswami <rgoswami[at]ieee.org>
// SPDX-FileCopyrightText: 2018-present Amrita Goswami <amrita16thaug646[at]gmail.com>
// SPDX-License-Identifier: MIT
#pragma once

#include <generic.hpp>
#include <image_row.hpp>
#include <neighbours.hpp>
#include <rgsafemath.hpp>
#include <team_run.hpp>
#include <team_sizes.hpp>
#include <thread_team.hpp>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <exception>
#include <limits>
#include <numbers>
#include <numeric>
#include <optional>
#include <span>
#include <vector>

/*! \file near_rows.hpp
    \brief The partners near each centre, for calls that look at the nearest few of
    many.
*/

namespace nneigh {

/** \brief The partners of each centre with their squared distances, the near ones first.
 *
 *  A call that wants the nearest few partners of each centre gets those within a reach
 *  first. They come from a cutoff list, or from one pass over the row of every partner
 *  where that is cheaper. The row of every partner follows for a centre that they do not
 *  settle. gen::ImageRow measures each pair by itself, so a square has the same bits in
 *  all of these rows.
 */
class NearRows {
public:
  using Cloud = molSys::PointCloud<molSys::Point<double>, double>;

  // One row. Entry k is the atom atoms[k], partner numbers[k] of the caller's list, with
  // the numbers ascending. Each partner with a square below sure is there with the
  // square of its nearest image, and every other square in the row is at least sure. The
  // centre itself is left out, or has an infinite square. The last row of a centre
  // has every partner.
  struct Row {
    std::span<const int> atoms, numbers;
    std::span<const double> squares;
    double sure;
    bool last;

    std::size_t size() const { return squares.size(); }
  };

  // The distance within which a centre finds `count` partners and a few more, if they
  // are spread evenly over the cell.
  static double reachFor(const Cloud &cloud, std::size_t partners, int count) {
    const double wanted = 8.0 + 2.0 * count;
    return rgsafemath::cbrt_certified(0.75 * std::numbers::inv_pi * wanted *
                                      volume(gen::makeFracBox(cloud)) /
                                      static_cast<double>(std::max<std::size_t>(partners, 1)));
  }

  // About how many ns the squares of so many pairs take, with the search in them.
  static double pairTime(const gen::FracBox &box, double pairs) {
    return (box.triclinic ? 0.75 : 0.45) * pairs;
  }

  // About how many ns the cutoff list of so many atoms takes, with both ends of a pair. The
  // walk of a tilted cell reads more cells. The time is that of one thread, and longer on
  // a team by what the team gains less from the list than from rows that it shares. A small
  // list gains nothing.
  static double listTime(const Cloud &cloud, const gen::FracBox &box, std::size_t atoms,
                         double reach) {
    const double others = seams::team::width() - 1;
    const bool solo = seams::solo::cutoffCsr({cloud, {}, static_cast<int>(atoms)});
    const double less = solo ? 1.0 : (box.triclinic ? 0.07 : 0.3);
    return static_cast<double>(atoms) * (1.0 + less * others) *
           ((box.triclinic ? 1150.0 : 250.0) + 8.0 * around(box, atoms, reach));
  }

  // The lists name atoms of the cloud, and stay where they are. The caller takes about
  // `settling` ns for a centre.
  NearRows(const Cloud &cloud, const std::vector<int> &centres, const std::vector<int> &partners,
           double reach, double settling)
      : cloud_(cloud), images_(cloud), centres_(centres), partners_(partners),
        xyz_(gen::ImageRow::pack(cloud, partners)), every_(partners.size()) {
    std::iota(every_.begin(), every_.end(), 0);
    const gen::FracBox &box = images_.box();
    const double whole = pairTime(box, static_cast<double>(partners.size()));
    time_ = static_cast<double>(centres.size()) * (whole + settling);
    if (!box.ok || !std::isfinite(images_.span()) || !(reach > 0.0)) {
      return;
    }
    // A list decides on the stored places, and a row rounds the differences and squares
    // that it takes from them. Past the Smith ball an entry can be the square of
    // another image than the nearest.
    const double rounding =
        0x1p-40 + 8.0 * std::numeric_limits<double>::epsilon() * images_.span() / reach;
    sure_ = reach * reach * (1.0 - rounding);
    if (box.triclinic) {
      sure_ = std::min(sure_, box.smithSq);
    }
    list(reach, static_cast<double>(centres.size()) * whole, settling);
  }

  // Whether a cutoff list gives the near rows.
  bool listed() const { return listed_; }

  // Calls settle(place, row) for the centre at each place of the list, on the caller's
  // team where that pays. It returns whether the row settles the answer, which
  // the last row does whatever it returns.
  template <class Settle> void each(const Settle &settle) const {
    struct Nothing {};
    eachWith<Nothing>(
        [&](std::size_t place, const Row &row, Nothing &) { return settle(place, row); });
  }

  // The same with memory of the caller's own, which one thread uses for many centres.
  template <class Memory, class Settle> void eachWith(const Settle &settle) const {
    onTeam(time_, 20e3, 1024, [&](std::size_t begin, std::size_t end) {
      Rows rows;
      Memory memory;
      for (std::size_t place = begin; place < end; ++place) {
        const int centre = centres_[place];
        const auto &p = cloud_.pts[static_cast<std::size_t>(centre)];
        const double at[3] = {p.x, p.y, p.z};
        const auto answer = [&](const Row &row) { return settle(place, row, memory); };
        if (sure_ > 0.0 &&
            answer(listed_ ? fromList(centre, at, rows) : fromEvery(centre, at, rows))) {
          continue;
        }
        if (listed_ || !(sure_ > 0.0)) {
          measureEvery(at, rows);
        }
        settleByEvery(centre, at, rows, answer);
      }
    });
  }

  // The number of the nearest partner of each centre and its square. The first of equally
  // near ones is the nearest, and a centre without a partner gets -1.
  void nearest(std::vector<int> &numbers, std::vector<double> &squares) const {
    numbers.assign(centres_.size(), -1);
    squares.assign(centres_.size(), std::numeric_limits<double>::infinity());
    const auto settle = [&](std::size_t place, const Row &row) {
      int number = -1;
      double least = std::numeric_limits<double>::infinity();
      for (std::size_t k = 0; k < row.size(); ++k) {
        if (row.squares[k] < least) {
          least = row.squares[k];
          number = row.numbers[k];
        }
      }
      if (!(least < row.sure)) {
        return false;
      }
      numbers[place] = number;
      squares[place] = least;
      return true;
    };
    if (listed_ || partners_.size() > 4 * centres_.size()) {
      each(settle);
      return;
    }
    // From each partner to a block of centres, so that the centres share the lanes. With both
    // places negated the gaps are those from a centre to a partner, and round alike.
    const bool same = centres_ == partners_;
    const gen::FracBox &box = images_.box();
    const double sure =
        box.ok && box.triclinic ? box.smithSq : std::numeric_limits<double>::infinity();
    const auto centres = static_cast<double>(centres_.size());
    const double time =
        centres * (4.0 + pairTime(box, static_cast<double>(partners_.size())));
    constexpr std::size_t block = 512;
    onTeam(time, 8e3, block, [&](std::size_t begin, std::size_t end) {
      Rows rows;
      std::vector<double> places;
      std::vector<gen::LeastEight> eights;
      for (std::size_t from = begin; from < end; from += block) {
        const std::size_t n = std::min(block, end - from);
        gen::ImageRow::pack(cloud_, std::span(centres_).subspan(from, n), places);
        for (double &x : places) {
          x = -x;
        }
        eights.assign((n + 7) / 8, gen::LeastEight::none());
        for (std::size_t k = 0; k < partners_.size(); ++k) {
          const double *partner = xyz_.data() + 3 * k;
          const double at[3] = {-partner[0], -partner[1], -partner[2]};
          rows.measured.measure(images_, at, places.data(), n, 0.0);
          if (same && from <= k && k < from + n) {
            rows.measured.squares()[k - from] = std::numeric_limits<double>::infinity();
          }
          rows.measured.takeLess(static_cast<double>(k), eights);
        }
        for (std::size_t k = 0; k < n; ++k) {
          const std::size_t place = from + k;
          const double least = eights[k / 8].square[k % 8];
          const int number = static_cast<int>(eights[k / 8].number[k % 8]);
          if (least < sure && partners_[static_cast<std::size_t>(number)] != centres_[place]) {
            numbers[place] = number;
            squares[place] = least;
          } else {
            const double at[3] = {-places[3 * k], -places[3 * k + 1], -places[3 * k + 2]};
            measureEvery(at, rows);
            settleByEvery(centres_[place], at, rows,
                          [&](const Row &row) { return settle(place, row); });
          }
        }
      }
    });
  }

private:
  // The memory of one thread.
  struct Rows {
    gen::SquareRow measured;
    std::vector<int> atoms, numbers;
    std::vector<double> xyz, squares;
  };

  // Calls fn(begin, end) for ranges of about `most` centres, or fewer for a share for each
  // thread. All of them take one thread about `time` ns, and the caller does less than
  // `small` ns alone.
  template <class Fn>
  void onTeam(double time, double small, std::size_t most, const Fn &fn) const {
    const bool little = time < small * (seams::solo::crowded() ? 8.0 : 1.0);
    const seams::CallerOnly alone(little);
    // The placement of a team takes longer than a short call.
    std::optional<seams::team::Session> placed;
    if (time > 1e6) {
      placed.emplace();
    }
    using Chunks = seams::team::Chunks;
    const std::size_t n = centres_.size();
    const Chunks chunks = little ? Chunks(n, most) : Chunks::forTeam(n, most);
    seams::team::run({chunks.count()}, [&](std::size_t, std::size_t chunk, int) {
      fn(chunks.begin(chunk), chunks.end(chunk));
    });
  }

  // Calls answer(row) with the rows of every partner until one settles the answer. The wraps
  // of every partner are in rows.measured.
  template <class Answer>
  void settleByEvery(int centre, const double *at, Rows &rows, const Answer &answer) const {
    leaveOut(centre, rows);
    const gen::FracBox &box = images_.box();
    if (box.ok && box.triclinic) {
      if (sure_ < box.smithSq && answer(every(rows, box.smithSq, false))) {
        return;
      }
      images_.tighten(at, xyz_.data(), every_.size(), rows.measured.squares().data());
      leaveOut(centre, rows);
    }
    answer(every(rows, std::numeric_limits<double>::infinity(), true));
  }

  static double volume(const gen::FracBox &box) { return box.lx * box.ly * box.lz; }

  // How many of so many atoms are within reach of a place, spread evenly.
  static double around(const gen::FracBox &box, std::size_t atoms, double reach) {
    const double sphere = 4.0 / 3.0 * std::numbers::pi * reach * reach * reach;
    return std::min(1.0, sphere / volume(box)) * static_cast<double>(atoms);
  }

  // Takes a cutoff list if the whole rows cost more than `whole` ns with it.
  void list(double reach, double whole, double settling) {
    if (static_cast<std::size_t>(std::max(cloud_.nop, 0)) != cloud_.pts.size()) {
      return;
    }
    const gen::FracBox &box = images_.box();
    // A frame has no fewer atoms than either selection.
    const std::size_t least = std::max(centres_.size(), partners_.size());
    const double rows = static_cast<double>(centres_.size()) *
                        (40.0 + 5.0 * around(box, partners_.size(), reach));
    if (whole < listTime(cloud_, box, least, reach) + rows) {
      return;
    }
    const auto atoms = static_cast<std::size_t>(cloud_.nop);
    number_.assign(atoms, -1);
    std::vector<char> taken(atoms, 0);
    for (std::size_t k = 0; k < partners_.size(); ++k) {
      int &number = number_[static_cast<std::size_t>(partners_[k])];
      if (number != -1) {
        return; // A partner that is there twice counts twice.
      }
      number = static_cast<int>(k);
      taken[static_cast<std::size_t>(partners_[k])] = 1;
    }
    for (const int centre : centres_) {
      taken[static_cast<std::size_t>(centre)] = 1;
    }
    std::vector<int> named;
    for (std::size_t i = 0; i < atoms; ++i) {
      if (taken[i] != 0) {
        named.push_back(static_cast<int>(i));
      }
    }
    if (whole < listTime(cloud_, box, named.size(), reach) + rows) {
      return;
    }
    try {
      const std::vector<int> *some = named.size() == atoms ? nullptr : &named;
      listed_ = orthoFullCsr(cloud_, some, reach, offsets_, cols_);
    } catch (const std::exception &) {
      return; // The whole rows need neither the memory nor the range of a list.
    }
    if (listed_) {
      time_ = rows + static_cast<double>(centres_.size()) * settling;
      ascending_ = std::is_sorted(partners_.begin(), partners_.end());
    }
  }

  Row fromList(int centre, const double *at, Rows &rows) const {
    rows.numbers.clear();
    const auto i = static_cast<std::size_t>(centre);
    for (int k = offsets_[i]; k < offsets_[i + 1]; ++k) {
      const int number = number_[static_cast<std::size_t>(cols_[static_cast<std::size_t>(k)])];
      if (number >= 0) {
        rows.numbers.push_back(number);
      }
    }
    if (!ascending_) {
      std::sort(rows.numbers.begin(), rows.numbers.end());
    }
    const std::size_t n = rows.numbers.size();
    rows.atoms.resize(n);
    rows.xyz.resize(3 * n);
    for (std::size_t k = 0; k < n; ++k) {
      const auto number = static_cast<std::size_t>(rows.numbers[k]);
      rows.atoms[k] = partners_[number];
      std::copy_n(xyz_.data() + 3 * number, 3, rows.xyz.data() + 3 * k);
    }
    rows.measured.measure(images_, at, rows.xyz.data(), n, 0.0);
    return {rows.atoms, rows.numbers, rows.measured.squares(), sure_, false};
  }

  Row fromEvery(int centre, const double *at, Rows &rows) const {
    measureEvery(at, rows);
    const std::size_t found = rows.measured.mark(sure_);
    if (rows.squares.size() < found) {
      rows.atoms.resize(found);
      rows.numbers.resize(found);
      rows.squares.resize(found);
    }
    int *atoms = rows.atoms.data(), *numbers = rows.numbers.data();
    double *squares = rows.squares.data();
    const double *measured = rows.measured.squares().data();
    std::size_t n = 0;
    rows.measured.eachMarked([&](std::size_t k) {
      atoms[n] = partners_[k];
      numbers[n] = static_cast<int>(k);
      squares[n] = measured[k];
      n += partners_[k] != centre ? 1 : 0;
    });
    return {{atoms, n}, {numbers, n}, {squares, n}, sure_, false};
  }

  // The wraps of every partner. Those inside the Smith ball are the nearest images.
  void measureEvery(const double *at, Rows &rows) const {
    rows.measured.measure(images_, at, xyz_.data(), every_.size(), 0.0);
  }

  void leaveOut(int centre, Rows &rows) const {
    const auto squares = rows.measured.squares();
    for (std::size_t k = 0; k < squares.size(); ++k) {
      if (partners_[k] == centre) {
        squares[k] = std::numeric_limits<double>::infinity();
      }
    }
  }

  Row every(const Rows &rows, double sure, bool last) const {
    return {partners_, every_, rows.measured.squares(), sure, last};
  }

  const Cloud &cloud_;
  gen::ImageRow images_;
  const std::vector<int> &centres_, &partners_;
  std::vector<double> xyz_;
  // The numbers of every partner.
  std::vector<int> every_;
  // The number of each atom among the partners, or -1.
  std::vector<int> number_;
  std::vector<int> offsets_, cols_;
  // About how many ns the rows take one thread.
  double time_ = 0.0;
  // A near row has every partner with a square below this. Without a cell there are
  // no near rows.
  double sure_ = 0.0;
  bool listed_ = false, ascending_ = true;
};

} // namespace nneigh
