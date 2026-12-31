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

#ifndef DSEAMS_XYZ_TEXT_HPP
#define DSEAMS_XYZ_TEXT_HPP

#include <array>
#include <cstddef>
#include <cstdint>
#include <mol_sys.hpp>
#include <optional>
#include <stdexcept>
#include <string>
#include <string_view>
#include <vector>

#include "descriptor.hpp"

// The text of an XYZ file: where its frames begin, and which cell and which
// columns the comment line of a frame names. Every reader of these files takes
// both from here. This header is not installed.

namespace seams::xyz {

/** @brief A comment line names a cell or columns that no reader follows. */
class Refusal : public std::runtime_error {
public:
  using std::runtime_error::runtime_error;
};

/** @brief The cell of a comment line, with a along x and b in the xy plane. */
struct Cell {
  std::array<double, 3> origin{}; ///< the corner where the three edges meet
  std::array<double, 3> edges{};  ///< lx ly lz
  std::array<double, 3> tilts{};  ///< xy xz yz, all zero for right angles

  void giveTo(molSys::PointCloud<molSys::Point<double>, double> &cloud) const;
};

/** @brief The words of an atom line that hold one property. */
struct Column {
  std::string_view name;
  char type = 0;         ///< S text, R real, I integer, L logical, 0 any other
  std::size_t words = 0; ///< how many
  std::size_t first = 0; ///< the first of them, counted from 0
};

/** @brief What a comment line says about its frame. Without a list of columns an
 *  atom line is a name and a place.
 */
struct Comment {
  std::optional<Cell> cell;
  bool listed = false;                    ///< whether there is a list of columns
  std::optional<std::size_t> species = 0; ///< the word with the name of the atom
  std::size_t place = 1;                  ///< the first of the three words of its place
  std::vector<Column> others;             ///< the further columns of the list
};

/** @brief Read `Lattice=`, `Origin=` and `Properties=` of a comment line.
 *  @details The names in the result are pieces of the line. A lattice of nine
 *  zeros is no cell.
 *  @throws Refusal for a lattice that is not a cell with a along x and b in the
 *  xy plane, and for a list of columns without a place
 */
Comment readComment(std::string_view line);

/** @brief The words of a line, at most `most` of them. */
void splitWords(std::string_view line, std::size_t most, std::vector<std::string_view> &words);

/** @brief Read a word that is one number as a whole. The exponent may have the D
 *  of a Fortran program.
 */
bool readNumber(std::string_view word, double &value);

/** @brief The message for a frame with fewer atoms than its first line says. */
std::string truncated(std::uint64_t expected, std::uint64_t read);

/** @brief One frame as the text of a file of its own. Each atom line begins with
 *  the name and the place, the one order of columns that chemfiles follows.
 */
struct PlainFrame {
  std::vector<char> text;
  std::optional<Cell> cell; ///< the text does not have it
};

/** @brief The frames of an open XYZ file. */
class Frames {
public:
  /** @brief Open a file and find its frames, which takes one pass over it.
   *  @details A blank line in the place of an atom count ends the frames. A last
   *  frame that the end of the file cuts off is one of them.
   *  @throws std::runtime_error when the file cannot be read, or a frame does
   *  not begin with an atom count
   */
  explicit Frames(const std::string &path);

  std::size_t count() const { return frames_.size(); }

  /** @brief One frame in the order of columns that chemfiles follows.
   *  @param frame Its number, counted from 0
   *  @param everyColumn Whether all further columns follow the place. Without
   *  it only the molecule number `mol` does.
   *  @throws Refusal as readComment does
   *  @throws std::runtime_error when the file ends within the frame or cannot be
   *  read
   */
  PlainFrame plain(std::size_t frame, bool everyColumn) const;

private:
  struct Entry {
    std::uint64_t at; // the place of its first line in the file
    std::uint32_t atoms;
  };

  files::Descriptor file_;
  std::vector<Entry> frames_;
  std::uint64_t end_ = 0;     // where the last frame ends
  std::uint64_t missing_ = 0; // lines that the last frame lacks
};

} // namespace seams::xyz

#endif // DSEAMS_XYZ_TEXT_HPP
