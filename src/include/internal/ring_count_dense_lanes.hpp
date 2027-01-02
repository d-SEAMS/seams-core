// Copyright (c) d-SEAMS developers
// SPDX-License-Identifier: MIT

// The sums of the dense ring count over the lanes of rgsafemath.
// ring_count_dense.cpp compiles this file once for each set of lanes. Every sum
// runs over eight running totals, so its bits do not depend on the set. The
// arrays hold a multiple of eight, with weights of zero at the end.

namespace seams::dense {
namespace RGSAFEMATH_LANES_NAME {

using namespace rgsafemath::lanes::RGSAFEMATH_LANES_NAME;

RGSAFEMATH_LANES_INLINE double weighted(const double *weight, const double *value, int n) {
  Eight total(0.0);
  for (int k = 0; k < n; k += 8) {
    total = total + Eight::load(weight + k) * Eight::load(value + k);
  }
  return total.sum();
}

// The sum of left_i M[i][j] right_j. row takes one value for each i.
static inline double bilinear(const double *matrix, std::size_t stride, const Picked &left,
                              const Picked &right, double *row) {
  for (int i = 0; i < left.n; ++i) {
    const double *from = matrix + static_cast<std::size_t>(left.at[i]) * stride;
    Eight total(0.0);
    for (int j = 0; j < right.n; j += 8) {
      total = total + Eight::load(right.weight + j) * Eight::at(from, right.at + j);
    }
    row[i] = total.sum();
  }
  for (int i = left.n; i % 8 != 0; ++i) {
    row[i] = 0.0;
  }
  return weighted(left.weight, row, left.n);
}

// The pair, path and triangle sums of A between the atoms of p, q and r.
static inline Corners corners(const double *matrix, std::size_t stride, const Picked &p,
                              const Picked &q, const Picked &r, CornerRows &rows) {
  const int wide = (r.n + 7) & ~7;
  const auto line = [wide](std::vector<double> &block, int i) {
    return block.data() + static_cast<std::size_t>(i) * static_cast<std::size_t>(wide);
  };
  for (std::vector<double> *sums :
       {&rows.pq, &rows.pr, &rows.qp, &rows.qr, &rows.rp, &rows.rq, &rows.triangle, &rows.around}) {
    std::fill(sums->begin(), sums->end(), 0.0);
  }
  for (int a = 0; a < p.n; ++a) {
    const double *from = matrix + static_cast<std::size_t>(p.at[a]) * stride;
    const Eight weight(p.weight[a]);
    double *to = line(rows.fromP, a);
    Eight total(0.0);
    for (int c = 0; c < r.n; c += 8) {
      const Eight bond = Eight::at(from, r.at + c);
      const Eight product = bond * Eight::load(r.weight + c);
      product.store(to + c);
      total = total + product;
      (Eight::load(rows.rp.data() + c) + weight * bond).store(rows.rp.data() + c);
    }
    rows.pr[static_cast<std::size_t>(a)] = total.sum();
  }
  for (int b = 0; b < q.n; ++b) {
    const double *from = matrix + static_cast<std::size_t>(q.at[b]) * stride;
    const Eight weight(q.weight[b]);
    double *to = line(rows.fromQ, b);
    Eight total(0.0);
    for (int c = 0; c < r.n; c += 8) {
      const Eight bond = Eight::at(from, r.at + c);
      bond.store(to + c);
      total = total + Eight::load(r.weight + c) * bond;
      (Eight::load(rows.rq.data() + c) + weight * bond).store(rows.rq.data() + c);
    }
    rows.qr[static_cast<std::size_t>(b)] = total.sum();
  }
  for (int a = 0; a < p.n; ++a) {
    const double *from = matrix + static_cast<std::size_t>(p.at[a]) * stride;
    const Eight weight(p.weight[a]);
    double bonds[8 * kCornerBlocks];
    Eight total(0.0);
    for (int b = 0; b < q.n; b += 8) {
      const Eight bond = Eight::at(from, q.at + b);
      const Eight product = Eight::load(q.weight + b) * bond;
      product.store(bonds + b);
      total = total + product;
      (Eight::load(rows.qp.data() + b) + weight * bond).store(rows.qp.data() + b);
    }
    rows.pq[static_cast<std::size_t>(a)] = total.sum();
    const double *left = line(rows.fromP, a);
    for (int b = 0; b < q.n; ++b) {
      rows.around[static_cast<std::size_t>(b)] =
          bonds[b] == 0.0 ? 0.0 : weighted(left, line(rows.fromQ, b), r.n);
    }
    rows.triangle[static_cast<std::size_t>(a)] = weighted(bonds, rows.around.data(), q.n);
  }
  const auto through = [](const double *weight, const double *one, const double *two, int n) {
    Eight total(0.0);
    for (int k = 0; k < n; k += 8) {
      total = total + Eight::load(weight + k) * Eight::load(one + k) * Eight::load(two + k);
    }
    return total.sum();
  };
  Corners out;
  out.pq = weighted(p.weight, rows.pq.data(), p.n);
  out.qr = weighted(q.weight, rows.qr.data(), q.n);
  out.rp = weighted(p.weight, rows.pr.data(), p.n);
  out.throughP = through(p.weight, rows.pr.data(), rows.pq.data(), p.n);
  out.throughQ = through(q.weight, rows.qp.data(), rows.qr.data(), q.n);
  out.throughR = through(r.weight, rows.rq.data(), rows.rp.data(), r.n);
  out.triangle = weighted(p.weight, rows.triangle.data(), p.n);
  return out;
}

using Two = Twofold<Eight>;

RGSAFEMATH_LANES_INLINE rgsafemath::EftPair together(const Two &total) {
  rgsafemath::EftPair out;
  sum(total, out.hi, out.lo);
  return out;
}

RGSAFEMATH_LANES_INLINE Two two(const Paired &from, std::size_t k) {
  return {Eight::load(from.hi + k), Eight::load(from.lo + k)};
}

RGSAFEMATH_LANES_INLINE Two twoAt(const Paired &from, const int *at) {
  return {Eight::at(from.hi, at), Eight::at(from.lo, at)};
}

// The sum of the parts, one element at a time, as high and low words.
static inline void fold(const std::vector<double> *parts, int count, std::size_t n, double *hi,
                        double *lo) {
  for (std::size_t k = 0; k < n; k += 8) {
    Two sum = two_sum(Eight::load(parts[0].data() + k), Eight::load(parts[1].data() + k));
    for (int p = 2; p < count; ++p) {
      sum = sum + Eight::load(parts[p].data() + k);
    }
    sum.hi.store(hi + k);
    sum.lo.store(lo + k);
  }
}

// The high word of x takes the bits above `unit`, the low word the rest.
static inline void split(const double *x, std::size_t n, double unit, double *hi, double *lo) {
  const Eight step(unit);
  for (std::size_t k = 0; k < n; k += 8) {
    const Eight value = Eight::load(x + k);
    const Eight high = (value + step) - step;
    high.store(hi + k);
    (value - high).store(lo + k);
  }
}

// The same for scale times the elements of x at `at`, whose rounding error
// joins the low word.
static inline void splitScaled(double scale, const double *x, const int *at, std::size_t n,
                               double unit, double *hi, double *lo) {
  const Eight step(unit), factor(scale);
  for (std::size_t k = 0; k < n; k += 8) {
    const Two value = two_product(factor, Eight::at(x, at + k));
    const Eight high = (value.hi + step) - step;
    high.store(hi + k);
    ((value.hi - high) + value.lo).store(lo + k);
  }
}

static inline rgsafemath::EftPair contract(const Paired &x, const double *y, std::size_t n) {
  Two total{Eight(0.0), Eight(0.0)};
  for (std::size_t k = 0; k < n; k += 8) {
    total = total + two(x, k) * Eight::load(y + k);
  }
  return together(total);
}

// Sums of b^2, b^2 d and a^4, and the squares of a.
static inline SquareSums squareSums(const Paired &b, const double *d, const double *a,
                                    std::size_t n, double *hi, double *lo) {
  Two all{Eight(0.0), Eight(0.0)}, closed = all, fourth = all;
  for (std::size_t k = 0; k < n; k += 8) {
    const Two paths = two(b, k);
    const Two square = paths * paths;
    all = all + square;
    closed = closed + square * Eight::load(d + k);
    const Eight bond = Eight::load(a + k);
    const Two bond2 = two_product(bond, bond);
    bond2.hi.store(hi + k);
    bond2.lo.store(lo + k);
    fourth = fourth + bond2 * bond2;
  }
  return {together(all), together(closed), together(fourth)};
}

// Sums of b c and b d c, and the products b d.
static inline WalkSums walkSums(const Paired &b, const Paired &c, const double *d, std::size_t n,
                                double *hi, double *lo) {
  Two all{Eight(0.0), Eight(0.0)}, closed = all;
  for (std::size_t k = 0; k < n; k += 8) {
    const Two paths = two(b, k);
    const Two walks = two(c, k);
    const Two bonded = paths * Eight::load(d + k);
    bonded.hi.store(hi + k);
    bonded.lo.store(lo + k);
    all = all + paths * walks;
    closed = closed + bonded * walks;
  }
  return {together(all), together(closed)};
}

// The sum of x y w over the atoms at `at`.
static inline rgsafemath::EftPair along(const Paired &x, const Paired &y, const Row &row) {
  Two total{Eight(0.0), Eight(0.0)};
  for (int k = 0; k < row.n; k += 8) {
    total = total + twoAt(x, row.at + k) * twoAt(y, row.at + k) * Eight::load(row.weight + k);
  }
  return together(total);
}

// Three sums over the atoms at `at`: b x d w, x y w and x y d w.
static inline HouseSums houseSums(const Paired &b, const Paired &x, const Paired &y,
                                  const double *d, const Row &row) {
  Two roof{Eight(0.0), Eight(0.0)}, open = roof, closed = roof;
  for (int k = 0; k < row.n; k += 8) {
    const Eight weight = Eight::load(row.weight + k);
    const Two bonds = two_product(weight, Eight::at(d, row.at + k));
    const Two one = twoAt(x, row.at + k);
    const Two pair = one * twoAt(y, row.at + k);
    roof = roof + twoAt(b, row.at + k) * one * bonds;
    open = open + pair * weight;
    closed = closed + pair * bonds;
  }
  return {together(roof), together(open), together(closed)};
}

// The sum of (w a)^2 over the atoms at `at`.
static inline rgsafemath::EftPair squaredBonds(const double *a, const Row &row) {
  Two total{Eight(0.0), Eight(0.0)};
  for (int k = 0; k < row.n; k += 8) {
    const Two pair = two_product(Eight::at(a, row.at + k), Eight::load(row.weight + k));
    total = total + pair * pair;
  }
  return together(total);
}

// The sum over i < j < n of w_i w_j bonds_ij, times paths_ij with paths. The
// rows of both arrays are `wide` apart.
static inline rgsafemath::EftPair pairs(const double *weight, const double *bonds,
                                        const double *paths, int n, std::size_t wide) {
  Two total{Eight(0.0), Eight(0.0)};
  for (int i = 0; i < n; ++i) {
    const std::size_t from = static_cast<std::size_t>(i) * wide;
    const Eight left(weight[i]);
    for (int j = i + 1; j < n; j += 8) {
      const std::size_t at = from + static_cast<std::size_t>(j);
      Two term = two_product(Eight::load(weight + j), Eight::load(bonds + at));
      if (paths != nullptr) {
        term = term * Eight::load(paths + at);
      }
      total = total + term * left;
    }
  }
  return together(total);
}

// The same sum with twofold weights, and w_l bonds_il bonds_jl summed over l
// in twofold arithmetic for the paths.
static inline rgsafemath::EftPair pairsTwofold(const Paired &weight, const double *bonds, int n,
                                               std::size_t wide) {
  using seams::rings::ddAdd;
  using seams::rings::ddMul;
  rgsafemath::EftPair out{0.0, 0.0};
  for (int i = 0; i < n; ++i) {
    const double *one = bonds + static_cast<std::size_t>(i) * wide;
    for (int j = i + 1; j < n; ++j) {
      if (one[j] == 0.0) {
        continue;
      }
      const double *other = bonds + static_cast<std::size_t>(j) * wide;
      Two total{Eight(0.0), Eight(0.0)};
      for (std::size_t l = 0; l < wide; l += 8) {
        total = total + two(weight, l) * two_product(Eight::load(one + l), Eight::load(other + l));
      }
      const rgsafemath::EftPair ends = ddMul(rgsafemath::EftPair{weight.hi[i], weight.lo[i]},
                                             rgsafemath::EftPair{weight.hi[j], weight.lo[j]});
      out = ddAdd(out, ddMul(ddMul(ends, one[j]), together(total)));
    }
  }
  return out;
}

// The sum over k >= first of (1 - x_k) (1 - y_k) p_k q_k r_k, r one row every
// `stride` elements. The arrays end at n.
static inline rgsafemath::EftPair openTriples(const double *x, const double *y, const double *p,
                                              const double *q, const double *r, std::size_t stride,
                                              std::size_t first, std::size_t n) {
  const Eight one(1.0);
  Two total{one - one, one - one};
  for (std::size_t k = first; k < n; k += 8) {
    double part[5][8] = {{1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0}};
    const std::size_t live = n - k < 8 ? n - k : 8;
    for (std::size_t t = 0; t < live; ++t) {
      part[4][t] = r[(k + t) * stride];
    }
    const double *from[4] = {x + k, y + k, p + k, q + k};
    if (live < 8) {
      for (int a = 0; a < 4; ++a) {
        for (std::size_t t = 0; t < live; ++t) {
          part[a][t] = from[a][t];
        }
        from[a] = part[a];
      }
    }
    const Two gaps = two_product(one - Eight::load(from[0]), one - Eight::load(from[1]));
    const Two tensors = two_product(Eight::load(from[2]), Eight::load(from[3]));
    total = total + gaps * tensors * Eight::load(part[4]);
  }
  return together(total);
}

// to = scale (1 - x) (1 - y) z
static inline void openRow(double scale, const double *x, const double *y, const double *z,
                           std::size_t n, double *to) {
  const Pack one(1.0), factor(scale);
  std::size_t k = 0;
  for (; k + Pack::width <= n; k += Pack::width) {
    (factor * (one - Pack::load(x + k)) * (one - Pack::load(y + k)) * Pack::load(z + k))
        .store(to + k);
  }
  if (k < n) {
    const int left = static_cast<int>(n - k);
    double last[8];
    (factor * (one - load_first(x + k, left, 1.0)) * (one - load_first(y + k, left, 1.0)) *
     load_first(z + k, left, 0.0))
        .store(last);
    std::copy(last, last + left, to + k);
  }
}

} // namespace RGSAFEMATH_LANES_NAME
} // namespace seams::dense
