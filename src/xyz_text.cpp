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

#include "xyz_text.hpp"

#include "number_parse.hpp"

#include <algorithm>
#include <charconv>
#include <cmath>
#include <initializer_list>
#include <neighbours.hpp>
#include <span>

namespace seams::xyz {

namespace {

constexpr std::size_t npos = std::string_view::npos;

// The words of one atom line that a list of columns may name.
constexpr std::size_t kMostWords = 65536;

// How much of a file one read takes. No line with an atom count is as long.
constexpr std::size_t kBlock = 65536;

bool isBlank(char c) { return c == ' ' || (c >= '\t' && c <= '\r'); }

bool isDigit(char c) { return c >= '0' && c <= '9'; }

bool isNameLetter(char c) {
  return isDigit(c) || (c >= 'a' && c <= 'z') || (c >= 'A' && c <= 'Z') || c == '_' || c == '-';
}

std::size_t behindBlanks(std::string_view text, std::size_t at) {
  while (at < text.size() && isBlank(text[at])) {
    ++at;
  }
  return at;
}

std::string_view trimmed(std::string_view text) {
  text.remove_prefix(behindBlanks(text, 0));
  while (!text.empty() && isBlank(text.back())) {
    text.remove_suffix(1);
  }
  return text;
}

// The text up to a sign or to the end, and the text loses both.
std::string_view upTo(char sign, std::string_view &text) {
  const std::size_t end = std::min(text.find(sign), text.size());
  const std::string_view part = text.substr(0, end);
  text.remove_prefix(std::min(end + 1, text.size()));
  return part;
}

// The next word of a text, which loses it. Empty at the end.
std::string_view nextWord(std::string_view &text) {
  text.remove_prefix(behindBlanks(text, 0));
  const auto end = std::find_if(text.begin(), text.end(), isBlank);
  const std::string_view word = text.substr(0, static_cast<std::size_t>(end - text.begin()));
  text.remove_prefix(word.size());
  return word;
}

bool parseNumber(std::string_view word, double &value) {
  // libc++ on the macOS 11 conda SDK deletes from_chars for a double.
#if defined(__cpp_lib_to_chars) && __cpp_lib_to_chars >= 201611L
  const char *const last = word.data() + word.size();
  const auto [end, error] = std::from_chars(word.data(), last, value);
  return error == std::errc{} && end == last;
#else
  return parseExactDouble(word, value);
#endif
}

// Whether a text begins with as many finite numbers as there are values.
bool finiteNumbers(std::string_view text, std::span<double> values) {
  for (double &value : values) {
    if (!readNumber(nextWord(text), value) || !std::isfinite(value)) {
      return false;
    }
  }
  return true;
}

// The value at the beginning of a text: what stands in quotes or braces, or one
// word.
std::string_view valueAt(std::string_view text) {
  if (!text.empty() && (text[0] == '"' || text[0] == '\'' || text[0] == '{')) {
    const std::size_t close = text.find(text[0] == '{' ? '}' : text[0], 1);
    text.remove_prefix(1);
    if (close != npos) {
      return text.substr(0, close - 1);
    }
  }
  return nextWord(text);
}

// The value behind `key=` in a comment line, or nothing. Quoted text may hold
// the same words, so it is passed over.
std::optional<std::string_view> valueOf(std::string_view line, std::string_view key) {
  bool inName = false; // whether the letter in front belongs to a name
  for (std::size_t at = 0; at < line.size(); ++at) {
    if (!inName && line.substr(at).starts_with(key)) {
      const std::size_t sign = behindBlanks(line, at + key.size());
      if (sign < line.size() && line[sign] == '=') {
        return valueAt(line.substr(behindBlanks(line, sign + 1)));
      }
    }
    if (!inName && (line[at] == '"' || line[at] == '\'')) {
      const std::size_t close = line.find(line[at], at + 1);
      at = close == npos ? at : close;
    }
    inName = isNameLetter(line[at]);
  }
  return std::nullopt;
}

// The cell of the text ax ay az bx by bz cx cy cz.
std::optional<Cell> cellOf(std::string_view lattice) {
  std::array<double, 9> rows{};
  if (!finiteNumbers(lattice, rows)) {
    throw Refusal("XYZ Lattice is not a cell.");
  }
  if (std::all_of(rows.begin(), rows.end(), [](double value) { return value == 0.0; })) {
    return std::nullopt;
  }
  const auto [ax, ay, az, bx, by, bz, cx, cy, cz] = rows;
  const double tolerance = 1e-8 * std::max({1.0, std::abs(ax), std::abs(by), std::abs(cz)});
  const auto isZero = [tolerance](double value) { return std::abs(value) <= tolerance; };
  if (!(ax > 0.0 && by > 0.0 && cz > 0.0 && isZero(ay) && isZero(az) && isZero(bz))) {
    throw Refusal("XYZ Lattice is not a reduced cell.");
  }
  Cell cell;
  cell.edges = {ax, by, cz};
  // A cell without a tilt above the tolerance has right angles.
  if (!(isZero(bx) && isZero(cx) && isZero(cy))) {
    cell.tilts = {bx, cx, cy};
  }
  return cell;
}

// The corner of the cell, which some programs write next to its edges.
std::array<double, 3> originOf(std::string_view line) {
  for (const std::string_view key : {"Origin", "origin"}) {
    std::array<double, 3> origin{};
    if (const auto text = valueOf(line, key); text && finiteNumbers(*text, origin)) {
      return origin;
    }
  }
  return {};
}

// The columns of a list name:type:count. A part that is none of these ends the
// list, which then keeps a rest.
std::vector<Column> columnsOf(std::string_view &list) {
  std::vector<Column> columns;
  std::size_t first = 0;
  while (!list.empty()) {
    std::string_view rest = list;
    Column column;
    column.name = upTo(':', rest);
    const std::string_view type = upTo(':', rest);
    const std::string_view count = upTo(':', rest);
    const char *const last = count.data() + count.size();
    const auto [end, error] = std::from_chars(count.data(), last, column.words);
    if (error != std::errc{} || end != last || column.words < 1 ||
        column.words > kMostWords - first) {
      return columns;
    }
    const bool known = type == "S" || type == "R" || type == "I" || type == "L";
    column.type = known ? type[0] : '\0';
    column.first = first;
    first += column.words;
    columns.push_back(column);
    list = rest;
  }
  return columns;
}

// Take the column out that has the first of these names and fits.
template <class Fits>
std::optional<Column> takeColumn(std::vector<Column> &columns,
                                 std::initializer_list<std::string_view> names, Fits fits) {
  for (const std::string_view name : names) {
    const auto found = std::find_if(columns.begin(), columns.end(), [&](const Column &column) {
      return column.name == name && fits(column);
    });
    if (found != columns.end()) {
      const Column taken = *found;
      columns.erase(found);
      return taken;
    }
  }
  return std::nullopt;
}

bool isNumeric(const Column &column) { return column.type == 'R' || column.type == 'I'; }

void readColumns(std::string_view list, Comment &comment) {
  std::string_view rest = list;
  comment.others = columnsOf(rest);
  const auto place = takeColumn(comment.others, {"pos", "position", "positions"},
                                [](const Column &c) { return c.words == 3 && isNumeric(c); });
  if (!place) {
    const std::string text =
        "XYZ Properties=\"" + std::string(list.substr(0, 200)) + (list.size() > 200 ? "...\"" : "\"");
    throw Refusal(text + (rest.empty() ? " names no column pos:R:3."
                                       : " is not a list of name:type:count."));
  }
  comment.listed = true;
  comment.place = place->first;
  comment.species.reset();
  if (const auto species = takeColumn(comment.others, {"species", "element", "Z", "type"},
                                      [](const Column &c) { return c.words == 1; })) {
    comment.species = species->first;
    return;
  }
  // Text in front of the place under any other name is the name of the atom.
  const auto text = std::find_if(
      comment.others.begin(), comment.others.end(), [&comment](const Column &c) {
        return c.type == 'S' && c.words == 1 && c.first < comment.place;
      });
  if (text != comment.others.end()) {
    comment.species = text->first;
  }
}

std::string notACount(std::size_t frame) {
  return "XYZ header of frame " + std::to_string(frame) + " is not an atom count.";
}

void append(std::vector<char> &out, std::string_view text) {
  out.insert(out.end(), text.begin(), text.end());
}

// The same for a number, with an e for the D of a Fortran exponent.
void appendNumber(std::vector<char> &out, std::string_view word) {
  append(out, word);
  const std::size_t mark = word.find_first_of("Dd");
  if (mark != npos && mark > 0 && (isDigit(word[mark - 1]) || word[mark - 1] == '.')) {
    out[out.size() - word.size() + mark] = 'e';
  }
}

} // namespace

void Cell::giveTo(molSys::PointCloud<molSys::Point<double>, double> &cloud) const {
  nneigh::setBoxFromLammpsEdges(cloud, origin[0], origin[1], origin[2], edges[0], edges[1],
                                edges[2], tilts[0], tilts[1], tilts[2]);
}

Comment readComment(std::string_view line) {
  Comment comment;
  if (const auto lattice = valueOf(line, "Lattice")) {
    comment.cell = cellOf(*lattice);
    if (comment.cell) {
      comment.cell->origin = originOf(line);
    }
  }
  if (const auto list = valueOf(line, "Properties")) {
    readColumns(*list, comment);
  }
  return comment;
}

void splitWords(std::string_view line, std::size_t most, std::vector<std::string_view> &words) {
  words.clear();
  while (words.size() < most) {
    const std::string_view word = nextWord(line);
    if (word.empty()) {
      return;
    }
    words.push_back(word);
  }
}

bool readNumber(std::string_view word, double &value) {
  if (word.size() > 1 && word[0] == '+' && word[1] != '+' && word[1] != '-') {
    word.remove_prefix(1);
  }
  if (parseNumber(word, value)) {
    return true;
  }
  std::vector<char> plain;
  appendNumber(plain, word);
  return parseNumber({plain.data(), plain.size()}, value);
}

std::string truncated(std::uint64_t expected, std::uint64_t read) {
  return "XYZ frame is truncated: expected " + std::to_string(expected) + " atoms, read " +
         std::to_string(read) + ".";
}

Frames::Frames(const std::string &path) : file_(path) {
  if (!file_.open()) {
    throw std::runtime_error("could not open the file at '" + path + "'");
  }
  std::vector<char> block(kBlock);
  std::uint64_t lines = 0; // that the last frame still lacks
  char before = '\n';      // the byte in front of a block
  for (std::uint64_t at = 0;;) {
    const std::int64_t got = file_.read(block.data(), block.size(), at);
    if (got < 0) {
      throw std::runtime_error("could not read the file at '" + path + "'");
    }
    const std::string_view text(block.data(), static_cast<std::size_t>(got));
    std::size_t begin = 0; // of the next line
    for (std::size_t end; (end = text.find('\n', begin)) != npos; begin = end + 1) {
      if (lines > 0) {
        --lines;
        continue;
      }
      std::string_view count = trimmed(text.substr(begin, end - begin));
      if (count.empty()) {
        end_ = at + begin;
        return;
      }
      count.remove_prefix(count[0] == '+' ? 1 : 0);
      std::uint32_t atoms = 0;
      const char *const last = count.data() + count.size();
      const auto [stop, error] = std::from_chars(count.data(), last, atoms);
      if (error != std::errc{} || stop != last) {
        throw std::runtime_error(notACount(frames_.size() + 1));
      }
      frames_.push_back({at + begin, atoms});
      lines = std::uint64_t{atoms} + 1;
    }
    if (text.size() < block.size()) {
      // The end of the file. A last line without a line end belongs to its
      // frame, but an atom count without one begins none.
      const bool unended = (text.empty() ? before : text.back()) != '\n';
      end_ = at + (lines > 0 ? text.size() : begin);
      missing_ = lines - (lines > 0 && unended ? 1 : 0);
      return;
    }
    if (lines == 0 && begin == 0) {
      throw std::runtime_error(notACount(frames_.size() + 1));
    }
    // An atom count that this block cuts off is read again from its beginning.
    at += lines > 0 ? text.size() : begin;
    before = text.back();
  }
}

PlainFrame Frames::plain(std::size_t frame, bool everyColumn) const {
  const Entry &entry = frames_[frame];
  const bool last = frame + 1 == frames_.size();
  if (last && missing_ > 0 && entry.atoms > 0) {
    throw std::runtime_error(
        truncated(entry.atoms, entry.atoms - std::min<std::uint64_t>(missing_, entry.atoms)));
  }
  const std::uint64_t end = last ? end_ : frames_[frame + 1].at;
  std::vector<char> text(static_cast<std::size_t>(end - entry.at));
  if (file_.read(text.data(), text.size(), entry.at) != static_cast<std::int64_t>(text.size())) {
    throw std::runtime_error("the file could not be read");
  }
  std::string_view lines(text.data(), text.size());
  upTo('\n', lines);
  const Comment comment = readComment(upTo('\n', lines));

  PlainFrame out;
  out.cell = comment.cell;
  out.text.reserve(text.size() + 64);
  append(out.text, std::to_string(entry.atoms));
  append(out.text, "\nProperties=\"species:S:1:pos:R:3");

  // The words of an atom line in the order that they get there.
  struct Word {
    std::size_t at;
    bool number;
  };
  std::vector<Word> order;
  if (comment.species) {
    order.push_back({*comment.species, false});
  }
  for (std::size_t k = 0; k < 3; ++k) {
    order.push_back({comment.place + k, true});
  }
  for (const Column &column : comment.others) {
    const bool wanted = everyColumn
                            ? column.type != 0 && column.name.find('"') == npos
                            : column.name == "mol" && column.words == 1 && isNumeric(column);
    if (!wanted) {
      continue;
    }
    append(out.text, ":");
    append(out.text, column.name);
    append(out.text, ":");
    out.text.push_back(column.type);
    append(out.text, ":");
    append(out.text, std::to_string(column.words));
    for (std::size_t k = 0; k < column.words; ++k) {
      order.push_back({column.first + k, column.type == 'R'});
    }
  }
  append(out.text, "\"\n");

  std::size_t most = 0; // words of a line that are read
  bool asItStands = comment.species.has_value();
  for (std::size_t k = 0; k < order.size(); ++k) {
    most = std::max(most, order[k].at + 1);
    asItStands = asItStands && order[k].at == k;
  }
  if (asItStands && lines.find('D') == npos && lines.find('d') == npos) {
    append(out.text, lines);
    return out;
  }
  std::vector<std::string_view> words;
  while (!lines.empty()) {
    splitWords(upTo('\n', lines), most, words);
    std::string_view gap = comment.species ? "" : "X ";
    // A line that lacks a word ends there, and chemfiles names it.
    for (std::size_t k = 0; k < order.size() && order[k].at < words.size(); ++k) {
      append(out.text, gap);
      gap = " ";
      if (order[k].number) {
        appendNumber(out.text, words[order[k].at]);
      } else {
        append(out.text, words[order[k].at]);
      }
    }
    out.text.push_back('\n');
  }
  return out;
}

} // namespace seams::xyz
