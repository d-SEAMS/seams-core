// SPDX-FileCopyrightText: 2018-present Rohit Goswami <rgoswami[at]ieee.org>
// SPDX-FileCopyrightText: 2018-present Amrita Goswami <amrita16thaug646[at]gmail.com>
// SPDX-License-Identifier: MIT

// The bonds of a shell, their l = 3 harmonics and the correlations of the
// shells over the lanes of rgsafemath. bop.cpp compiles this file once for
// each set of lanes. A lane takes the same steps as one number at a time, so
// every set gives the same bits.

namespace seams::harmonics {
namespace RGSAFEMATH_LANES_NAME {

using namespace rgsafemath::lanes::RGSAFEMATH_LANES_NAME;

// The channels of one bond in each lane: m = 0, then the sine and cosine parts
// of m = 1, 2 and 3. A bond of length zero counts as a bond along z.
RGSAFEMATH_LANES_INLINE void channels(const Pack &px, const Pack &py, const Pack &pz,
                                      const double *norm, Pack *channel) {
  const Pack zero(0.0), one(1.0), two(2.0), three(3.0), five(5.0);
  const Pack n0(norm[0]), n1(norm[1]), n2(norm[2]), n3(norm[3]);
  const Pack x2 = px * px;
  const Pack y2 = py * py;
  const Pack z2 = pz * pz;
  const Pack r2 = x2 + y2 + z2;
  const Mask apart = r2 > zero;
  // Clang takes a division into the arms of a select, and would divide by zero.
  const Pack square = r2 + select(apart, zero, one);
  const Pack inverse = one / (square * sqrt(square));
  const Pack axial = (five * z2 - r2) * inverse;
  const Pack planar = pz * inverse;
  channel[0] = select(apart, n0 * (planar * (five * z2 - three * r2)), two * n0);
  channel[1] = n1 * (py * axial);
  channel[2] = n1 * (px * axial);
  channel[3] = n2 * (planar * (y2 - x2));
  channel[4] = n2 * (two * px * py * planar);
  channel[5] = n3 * (py * (y2 - three * x2) * inverse);
  channel[6] = n3 * (px * (three * y2 - x2) * inverse);
}

// The channels of the bonds of one shell. x, y and z hold count rounded up to
// a multiple of eight. With terms, each bond goes to its own column. Otherwise
// the bonds add to sum from first to last.
static inline void octupole(const double *x, const double *y, const double *z, int count,
                            const double *norm, double *sum, double *terms, std::size_t stride) {
  for (int first = 0; first < count; first += Pack::width) {
    Pack channel[7];
    channels(Pack::load(x + first), Pack::load(y + first), Pack::load(z + first), norm, channel);
    const int live = count - first < Pack::width ? count - first : Pack::width;
    double lane[Pack::width];
    for (int c = 0; c < 7; ++c) {
      channel[c].store(lane);
      if (terms != nullptr) {
        for (int k = 0; k < live; ++k) {
          terms[static_cast<std::size_t>(c) * stride + static_cast<std::size_t>(first + k)] =
              lane[k];
        }
        continue;
      }
      double total = sum[c];
      for (int k = 0; k < live; ++k) {
        total += lane[k];
      }
      sum[c] = total;
    }
  }
}

// One bond of each atom, with the atoms side by side.
struct BondLanes {
  Pack square, atom, x, y, z;

  RGSAFEMATH_LANES_MEMBER BondLanes() noexcept {}
  RGSAFEMATH_LANES_MEMBER BondLanes(Pack d2, Pack j, Pack dx, Pack dy, Pack dz) noexcept
      : square(d2), atom(j), x(dx), y(dy), z(dz) {}

  RGSAFEMATH_LANES_MEMBER static BondLanes load(const gen::BondColumns &from, std::ptrdiff_t at) {
    return {Pack::load(from.square + at), Pack::load(from.atom + at), Pack::load(from.x + at),
            Pack::load(from.y + at), Pack::load(from.z + at)};
  }
  RGSAFEMATH_LANES_MEMBER void store(const gen::BondColumns &to, std::ptrdiff_t at) const {
    square.store(to.square + at);
    atom.store(to.atom + at);
    x.store(to.x + at);
    y.store(to.y + at);
    z.store(to.z + at);
  }
};

RGSAFEMATH_LANES_INLINE void exchange(Mask swap, Pack &a, Pack &b) {
  const Pack first = select(swap, b, a);
  b = select(swap, a, b);
  a = first;
}

// The nearer bond first. At the same distance the lower atom is first.
RGSAFEMATH_LANES_INLINE void inOrder(BondLanes &a, BondLanes &b) {
  const Mask swap = either(b.square < a.square, both(b.square == a.square, b.atom < a.atom));
  exchange(swap, a.square, b.square);
  exchange(swap, a.atom, b.atom);
  exchange(swap, a.x, b.x);
  exchange(swap, a.y, b.y);
  exchange(swap, a.z, b.z);
}

// A pack for each place of a row, with the row at start[k] in lane k.
RGSAFEMATH_LANES_INLINE void places(const double *column, const int *start, Pack *place) {
  for (int k = 0; k < Pack::width; ++k) {
    place[k] = Pack::load(column + start[k]);
  }
  transpose(place);
}

// The bonds of some atoms from the nearest on: bond s of atom a goes to
// s * stride + a in each column of near. The rows of the atoms follow each
// other in bonds, and a whole pack after the last can be read. With apart, a
// bond counts when it has a length, and otherwise when it ends at another
// atom. count takes the number of them, and with four only the nearest four go
// to near. An atom with fewer than four stands at the far end of the others.
template <bool apart, bool four>
static inline void nearest(const gen::BondColumns &bonds, const int *offsets, int begin, int atoms,
                           int stride, const gen::BondColumns &near, double *count) {
  constexpr int wide = Pack::width;
  const Pack none(std::numeric_limits<double>::infinity());
  const int end = offsets[atoms] - offsets[0];
  for (int first = 0; first < atoms; first += wide) {
    int start[wide];
    double length[wide], own[wide];
    int longest = 0;
    for (int k = 0; k < wide; ++k) {
      const int a = std::min(first + k, atoms - 1);
      const int size = offsets[a + 1] - offsets[a];
      start[k] = offsets[a] - offsets[0];
      length[k] = size;
      own[k] = begin + a;
      longest = std::max(longest, size);
    }
    const Pack rows = Pack::load(length), centre = Pack::load(own);
    Pack found(0.0);
    BondLanes site[4];
    for (int from = 0; from < longest; from += wide) {
      Pack square[wide], atom[wide], x[wide], y[wide], z[wide];
      places(bonds.square, start, square);
      places(bonds.atom, start, atom);
      places(bonds.x, start, x);
      places(bonds.y, start, y);
      places(bonds.z, start, z);
      for (int k = 0; k < wide && from + k < longest; ++k) {
        const int s = from + k;
        const Mask other =
            apart ? square[k] > Pack(0.0) : either(atom[k] < centre, centre < atom[k]);
        const Mask in = both(Pack(static_cast<double>(s)) < rows, other);
        found = found + select(in, Pack(1.0), Pack(0.0));
        // A bond that does not count goes behind all others.
        BondLanes bond(select(in, square[k], none), atom[k], x[k], y[k], z[k]);
        if constexpr (four) {
          for (int t = 0; t < s && t < 4; ++t) {
            inOrder(site[t], bond);
          }
          if (s < 4) site[s] = bond;
        } else {
          for (int t = 0; t < s; ++t) {
            BondLanes nearer = BondLanes::load(near, t * stride + first);
            inOrder(nearer, bond);
            nearer.store(near, t * stride + first);
          }
          bond.store(near, s * stride + first);
        }
      }
      for (int &at : start) at = std::min(at + wide, end);
    }
    for (int s = 0; s < 4; ++s) {
      const std::ptrdiff_t at = s * stride + first;
      if constexpr (four) {
        if (s < longest) site[s].store(near, at);
      }
      const Pack far = s < longest ? Pack::load(near.atom + at) : centre;
      select(Pack(static_cast<double>(s)) < found, far, centre).store(near.atom + at);
    }
    found.store(count + first);
  }
}

// The product of two rows of channels. A channel with |m| > 0 stands for a
// conjugate pair and counts twice. Exact keeps what each step rounds away.
template <bool exact>
RGSAFEMATH_LANES_INLINE Pack product(const Pack *a, const Pack *b) {
  if constexpr (exact) {
    Pack sum(0.0), lost(0.0);
    for (int c = 0; c < 7; ++c) {
      const Twofold<Pack> term = two_product(c == 0 ? a[c] : a[c] + a[c], b[c]);
      const Twofold<Pack> next = two_sum(sum, term.hi);
      sum = next.hi;
      lost = lost + (next.lo + term.lo);
    }
    return sum + lost;
  } else {
    // The order of rgsafemath::dot_fixed.
    const Pack low = (a[1] * b[1] + a[2] * b[2]) + a[3] * b[3];
    const Pack high = (a[4] * b[4] + a[5] * b[5]) + a[6] * b[6];
    return a[0] * b[0] + Pack(2.0) * (low + high);
  }
}

// q_3m of some atoms from the first bonds that nearest has stored, no more
// than keep of them. They add from the nearest on, and compensated keeps what
// each addition rounds away. An atom has a row of eight: the channels and
// their squared norm.
template <bool compensated, bool exact>
static inline void shells(const gen::BondColumns &near, int stride, const double *count, int atoms,
                          int keep, const double *norm, double *rows) {
  constexpr int wide = Pack::width;
  for (int first = 0; first < atoms; first += wide) {
    const Pack size = load_first(count + first, atoms - first, 0.0);
    const int most = std::min(keep, static_cast<int>(reduce_max(size)));
    Pack total[8], lost[7];
    for (Pack &part : total) part = Pack(0.0);
    for (Pack &part : lost) part = Pack(0.0);
    for (int s = 0; s < most; ++s) {
      const int at = s * stride + first;
      Pack channel[7];
      channels(Pack::load(near.x + at), Pack::load(near.y + at), Pack::load(near.z + at), norm,
               channel);
      const Mask in = Pack(static_cast<double>(s)) < size;
      for (int c = 0; c < 7; ++c) {
        const Pack term = select(in, channel[c], Pack(0.0));
        if constexpr (compensated) {
          const Twofold<Pack> next = two_sum(total[c], term);
          total[c] = next.hi;
          lost[c] = lost[c] + next.lo;
        } else {
          total[c] = total[c] + term;
        }
      }
    }
    if constexpr (compensated) {
      for (int c = 0; c < 7; ++c) total[c] = total[c] + lost[c];
    }
    total[7] = product<exact>(total, total);
    store_rows(total, 8, std::min(wide, atoms - first), rows + 8 * static_cast<std::size_t>(first),
               8);
  }
}

// A pack for each column of rows of eight, with row at[k] in lane k.
RGSAFEMATH_LANES_INLINE void columns(const double *rows, const int *at, Pack *column) {
  for (int c = 0; c < 8; c += Pack::width) {
    for (int k = 0; k < Pack::width; ++k) {
      column[c + k] = Pack::load(rows + 8 * static_cast<std::size_t>(at[k]) + c);
    }
    transpose(column + c);
  }
}

// The correlations of each atom from begin to end over its bonds, and how many
// of these are staggered and eclipsed by the edges of a rule. Atom i has its
// row in near, the far end of bond s is atom ends.atom[i * ends.slots + s] with
// its row in far, and ends.kept[i] of them are bonds. The others name any
// atom. A shell whose squared norm is no more than least has no correlation.
template <bool exact, bool closed>
static inline void correlations(const double *near, const double *far, const ShellEnds &ends,
                                int begin, int end, double least, const double *edge,
                                int *staggered, int *eclipsed, const SavedColumns &saved) {
  constexpr int wide = Pack::width;
  const Pack zero(0.0), one(1.0), floor(least);
  const Pack lowKind(static_cast<double>(static_cast<int>(molSys::bond_type::staggered)));
  const Pack middleKind(static_cast<double>(static_cast<int>(molSys::bond_type::eclipsed)));
  const Pack otherKind(static_cast<double>(static_cast<int>(molSys::bond_type::out_of_range)));
  const Pack staggeredMax(edge[0]), eclipsedMin(edge[1]), eclipsedMax(edge[2]);
  for (int first = begin; first < end; first += wide) {
    const int live = std::min(wide, end - first);
    int own[wide];
    double size[wide];
    int most = 0;
    for (int k = 0; k < wide; ++k) {
      own[k] = first + std::min(k, live - 1);
      size[k] = ends.kept[own[k]];
      most = std::max(most, ends.kept[own[k]]);
    }
    const Pack bonds = Pack::load(size);
    Pack mine[8], low(0.0), middle(0.0);
    columns(near, own, mine);
    for (int s = 0; s < most; ++s) {
      int at[wide];
      for (int k = 0; k < wide; ++k) {
        at[k] = ends.atom[static_cast<std::ptrdiff_t>(own[k]) * ends.slots + s];
      }
      Pack other[8];
      columns(far, at, other);
      const Mask whole = both(mine[7] > floor, other[7] > floor);
      const Pack scale = select(whole, sqrt(mine[7] * other[7]), one);
      const Pack c = select(whole, product<exact>(mine, other) / scale, zero);
      const Mask in = Pack(static_cast<double>(s)) < bonds;
      const Mask isLow = closed ? c <= staggeredMax : c < staggeredMax;
      const Mask isMiddle = closed ? both(c >= eclipsedMin, c <= eclipsedMax)
                                   : both(c > eclipsedMin, c < eclipsedMax);
      // A bond within both ranges is staggered.
      const Pack counts = select(isLow, one, zero);
      low = low + select(in, counts, zero);
      middle = middle + select(both(in, isMiddle), one - counts, zero);
      if (saved.value != nullptr) {
        const int to = s * saved.stride + (first - begin);
        c.store(saved.value + to);
        select(isLow, lowKind, select(isMiddle, middleKind, otherKind)).store(saved.kind + to);
      }
    }
    double lows[wide], middles[wide];
    low.store(lows);
    middle.store(middles);
    for (int k = 0; k < live; ++k) {
      staggered[first + k] = static_cast<int>(lows[k]);
      eclipsed[first + k] = static_cast<int>(middles[k]);
    }
  }
}

} // namespace RGSAFEMATH_LANES_NAME
} // namespace seams::harmonics
