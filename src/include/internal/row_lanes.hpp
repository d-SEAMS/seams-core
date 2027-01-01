// SPDX-FileCopyrightText: 2018-present Rohit Goswami <rgoswami[at]ieee.org>
// SPDX-FileCopyrightText: 2018-present Amrita Goswami <amrita16thaug646[at]gmail.com>
// SPDX-License-Identifier: MIT

// Rows of different lengths with one row in each lane. Each file that is
// compiled once for every set of lanes includes this inside its own namespace,
// so there is no include guard.

// The rows from `first` on of a block of `rows` rows, which follow each other in
// its columns from offsets[0]. A lane after the last row repeats that row. A
// whole pack after the last place of a column can be read.
struct RowLanes {
  Pack length;
  int longest;
  int start[Pack::width];
  int end;

  RGSAFEMATH_LANES_MEMBER RowLanes(const int *offsets, int first, int rows) noexcept
      : longest(0), end(offsets[rows] - offsets[0]) {
    double size[Pack::width];
    for (int k = 0; k < Pack::width; ++k) {
      const int row = first + k < rows ? first + k : rows - 1;
      const int places = offsets[row + 1] - offsets[row];
      start[k] = offsets[row] - offsets[0];
      size[k] = places;
      longest = places > longest ? places : longest;
    }
    length = Pack::load(size);
  }

  // The next Pack::width places of every row: place s of the row in lane k is
  // lane k of place[s]. A place after the end of its row holds any number.
  RGSAFEMATH_LANES_MEMBER void read(const double *column, Pack *place) const noexcept {
    for (int k = 0; k < Pack::width; ++k) {
      place[k] = Pack::load(column + start[k]);
    }
    transpose(place);
  }

  RGSAFEMATH_LANES_MEMBER void next() noexcept {
    for (int &at : start) {
      at = at + Pack::width < end ? at + Pack::width : end;
    }
  }

  // The rows that have a place number s.
  RGSAFEMATH_LANES_MEMBER Mask has(int s) const noexcept {
    return Pack(static_cast<double>(s)) < length;
  }
};

// The first n numbers of the rows at[k], with one row in each lane: number c of
// them is in column[c]. A row starts stride numbers after the one before it. n
// rounds up to whole packs in the rows and in column.
RGSAFEMATH_LANES_INLINE void rowColumns(const double *rows, int stride, const int *at, int n,
                                        Pack *column) noexcept {
  for (int c = 0; c < n; c += Pack::width) {
    for (int k = 0; k < Pack::width; ++k) {
      column[c + k] = Pack::load(rows + static_cast<std::ptrdiff_t>(at[k]) * stride + c);
    }
    transpose(column + c);
  }
}
