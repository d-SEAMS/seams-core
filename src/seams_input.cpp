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

#include <Eigen/Geometry>
#include <algorithm>
#include <atomic>
#include <charconv>
#include <chrono>
#include <cmath>
#include <cerrno>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <dump_places.hpp>
#include <exception>
#include <fcntl.h>
#include <file_stamp.hpp>
#include <optional>
#include <vector>
#include <filesystem>
#include <fstream>
#include <generic.hpp>
#include <limits>
#include <map>
#include <sstream>
#include <neighbours.hpp>
#include <memory>
#include <mutex>
#include <seams_input.hpp>
#include <string_view>
#include <thread>
#include <utility>
#include <sys/stat.h>

// Larger than the 884736-molecule cell. A header past this is not a frame
// the reader will allocate.
constexpr int kMaxDeclaredAtoms = 8000000;

bool declaredAtomsOk(int nop) {
  return nop >= 0 && nop <= kMaxDeclaredAtoms;
}
#if defined(_WIN32) && !defined(__MINGW32__)
#include <io.h>
#else
#include <unistd.h>
#endif
#ifdef _WIN32
#include <io.h>
#endif
#include <unordered_map>

#ifdef SEAMS_HAS_OPENMP
#include <omp.h>
#endif

namespace {
// A header atom count is untrusted. Every atom line takes at least
// minLineBytes, so reserving more than the unread bytes can hold
// allocates gigabytes for a few-byte file.
std::size_t atomsThatFit(int nop, long long bytesLeft, std::size_t minLineBytes) {
  if (nop <= 0) {
    return 0;
  }
  const auto left = static_cast<std::size_t>(std::max(bytesLeft, 0LL));
  return std::min(static_cast<std::size_t>(nop), left / minLineBytes + 1);
}

/**
 * @details Record the ID-to-index entry for the most recently appended point.
 *  A duplicate atom ID means the input is corrupt (two atoms cannot share an
 *  ID within one frame); the map can only keep one of the colliding atoms, so
 *  name the ID loudly instead of failing silently downstream.
 */
void mapAtomIdToIndex(
    molSys::PointCloud<molSys::Point<double>, double> &yCloud) {
  const int idx = static_cast<int>(yCloud.pts.size()) - 1;
  const int id = yCloud.pts.back().atomID;
  if (!yCloud.idIndexMap.emplace(id, idx).second) {
    std::cerr << "Warning: duplicate atom ID " << id
              << " in the input frame; the ID-to-index map keeps only the "
                 "last atom read with this ID\n";
    yCloud.idIndexMap[id] = idx;
  }
}

bool isLammpsTimestep(const std::string &line) {
  return line.size() >= 14 && line.compare(0, 14, "ITEM: TIMESTEP") == 0;
}

bool isLammpsItem(const std::string &line) {
  return line.size() >= 5 && line.compare(0, 5, "ITEM:") == 0;
}

// The numbers of a dump are scanned with from_chars, which knows no locale:
// istringstream >> double copies the line and walks a facet. Returns the place
// behind the number at p, or a null pointer.
const char *scanNumber(const char *p, const char *end, int &value) {
  const auto parsed = std::from_chars(p, end, value);
  return parsed.ec == std::errc{} ? parsed.ptr : nullptr;
}

const char *scanNumber(const char *p, const char *end, double &value) {
  // libc++ on the macOS 11 conda SDK deletes from_chars for a double, and that
  // build keeps strtod.
#if defined(__cpp_lib_to_chars) && __cpp_lib_to_chars >= 201611L
  const auto parsed = std::from_chars(p, end, value);
  return parsed.ec == std::errc{} ? parsed.ptr : nullptr;
#else
  char buf[64];
  const auto n =
      std::min<std::size_t>(static_cast<std::size_t>(end - p), sizeof(buf) - 1);
  std::memcpy(buf, p, n);
  buf[n] = '\0';
  char *last = nullptr;
  value = std::strtod(buf, &last);
  return last == buf ? nullptr : p + (last - buf);
#endif
}

// Blanks part the fields of a line.
bool isBlank(char c) { return c == ' ' || c == '\t' || c == '\r'; }

const char *nextField(const char *p, const char *end) {
  return std::find_if_not(p, end, isBlank);
}

const char *fieldEnd(const char *p, const char *end) {
  return std::find_if(p, end, isBlank);
}

// Reads the next field of a line when all of it is one number, and moves p
// behind it.
template <class Number>
bool readNumber(const char *&p, const char *end, Number &value) {
  const char *first = nextField(p, end);
  // from_chars takes no plus sign, which a format of dump_modify can ask for.
  if (end - first > 1 && first[0] == '+' &&
      (first[1] == '.' || (first[1] >= '0' && first[1] <= '9'))) {
    ++first;
  }
  const char *const last = scanNumber(first, end, value);
  if (last == nullptr || (last != end && !isBlank(*last))) {
    return false;
  }
  p = last;
  return true;
}

// Up to `cap` numbers of a line. Words between them are passed over.
int parseDumpFields(std::string_view line, double *out, int cap) {
  const char *p = line.data();
  const char *const end = p + line.size();
  int n = 0;
  while (n < cap && (p = nextField(p, end)) != end) {
    if (const char *const last = scanNumber(p, end, out[n])) {
      p = last;
      ++n;
    } else {
      p = fieldEnd(p, end);
    }
  }
  return n;
}

bool parseDumpInt(std::string_view line, int &out) {
  const char *p = line.data();
  const char *const end = p + line.size();
  while (p < end && (*p == ' ' || *p == '\t')) ++p;
  const auto parsed = std::from_chars(p, end, out);
  return parsed.ec == std::errc{};
}

#ifndef O_BINARY
#define O_BINARY 0
#endif

int openForRead(const std::string &path) {
#if defined(_WIN32) && !defined(__MINGW32__)
  return _open(path.c_str(), _O_RDONLY | _O_BINARY);
#else
  return ::open(path.c_str(), O_RDONLY | O_BINARY);
#endif
}

void closeFd(int fd) {
#if defined(_WIN32) && !defined(__MINGW32__)
  _close(fd);
#else
  ::close(fd);
#endif
}

std::int64_t seekFd(int fd, std::int64_t off, int whence) {
#ifdef _WIN32
  return ::_lseeki64(fd, off, whence);
#else
  return static_cast<std::int64_t>(::lseek(fd, static_cast<off_t>(off), whence));
#endif
}

// pread where there is one. It leaves the position of the descriptor alone,
// which a forked process shares. A Windows descriptor has one user at a
// time here, so a seek and a read do the same.
std::int64_t readAt(int fd, char *buf, std::size_t n, std::uint64_t off) {
#ifdef _WIN32
  if (seekFd(fd, static_cast<std::int64_t>(off), SEEK_SET) < 0) {
    return -1;
  }
  const unsigned int chunk =
      static_cast<unsigned int>(std::min<std::size_t>(n, 1u << 30));
  return ::_read(fd, buf, chunk);
#else
  return ::pread(fd, buf, n, static_cast<off_t>(off));
#endif
}

// A buffered, seekable read of one descriptor, which it closes. The
// position is a number of this object and every read names it: after a
// fork, parent and child hold one descriptor with one position, and a read
// from there would continue where the other process stopped. It reads no
// further than the end of the file at that moment, so a dump that is still
// being written is followed, and a descriptor that cannot seek to its end
// (a /proc file: size 0, endless content) reads as empty. The first read at
// a new place takes a page and each further one twice as much, up to the
// buffer, so a look at one line does not cost the text behind it.
class FdReadBuf : public std::streambuf {
public:
  explicit FdReadBuf(int fd) : fd_(fd), buf_(1 << 16) {
    setg(buf_.data(), buf_.data(), buf_.data());
  }
  ~FdReadBuf() override {
    if (fd_ >= 0) {
      closeFd(fd_);
    }
  }
  FdReadBuf(const FdReadBuf &) = delete;
  FdReadBuf &operator=(const FdReadBuf &) = delete;

protected:
  int_type underflow() override {
    if (gptr() < egptr()) {
      return traits_type::to_int_type(*gptr());
    }
    const std::int64_t size = seekFd(fd_, 0, SEEK_END);
    if (size <= end_) {
      return traits_type::eof();
    }
    const std::int64_t n = fill(static_cast<std::size_t>(
        std::min(static_cast<std::int64_t>(ahead_), size - end_)));
    if (n <= 0) {
      return traits_type::eof();
    }
    ahead_ = std::min(2 * ahead_, buf_.size());
    end_ += n;
    setg(buf_.data(), buf_.data(), buf_.data() + n);
    return traits_type::to_int_type(*gptr());
  }

  pos_type seekoff(off_type off, std::ios_base::seekdir dir,
                   std::ios_base::openmode which) override {
    if (!(which & std::ios_base::in)) {
      return pos_type(off_type(-1));
    }
    const std::int64_t here = end_ - (egptr() - gptr());
    if (dir == std::ios_base::cur) {
      if (off == 0) {
        return pos_type(here);
      }
      return seekpos(pos_type(here + off), which);
    }
    if (dir == std::ios_base::end) {
      const std::int64_t r = seekFd(fd_, off, SEEK_END);
      return r < 0 ? pos_type(off_type(-1)) : reset(r);
    }
    return seekpos(pos_type(off), which);
  }

  pos_type seekpos(pos_type sp, std::ios_base::openmode which) override {
    if (!(which & std::ios_base::in)) {
      return pos_type(off_type(-1));
    }
    const auto at = static_cast<std::int64_t>(sp);
    return at < 0 ? pos_type(off_type(-1)) : reset(at);
  }

private:
  // The next bytes of the file, from this object's position. A descriptor
  // that refuses pread is read through its own position.
  std::int64_t fill(std::size_t want) {
    std::int64_t n = -1;
    do {
      n = readAt(fd_, buf_.data(), want, static_cast<std::uint64_t>(end_));
    } while (n < 0 && errno == EINTR);
#ifndef _WIN32
    if (n < 0 && seekFd(fd_, end_, SEEK_SET) == end_) {
      do {
        n = ::read(fd_, buf_.data(), want);
      } while (n < 0 && errno == EINTR);
    }
#endif
    return n;
  }

  pos_type reset(std::int64_t at) {
    end_ = at;
    ahead_ = kFirstRead;
    setg(buf_.data(), buf_.data(), buf_.data());
    return pos_type(at);
  }

  static constexpr std::size_t kFirstRead = 4096;

  int fd_;
  std::vector<char> buf_;
  std::int64_t end_ = 0;
  std::size_t ahead_ = kFirstRead;
};

// One descriptor. The stream reads that descriptor and nothing else.
class OwnedFdStream {
public:
  explicit OwnedFdStream(int fd) : fd_(fd), buf_(fd), in_(&buf_) {}
  std::istream &stream() { return in_; }
  int descriptor() const { return fd_; }
  bool failed() const { return in_.bad(); }

private:
  int fd_;
  FdReadBuf buf_;
  std::istream in_;
};

bool streamReadFailed(std::istream &in) { return in.bad(); }

// Live dump position, matching LAMMPS ReaderNative (rerun keeps FILE* at
// the next snapshot) and chemfiles LAMMPSTrajectory::read_next. Random
// access seeks a cached ITEM: TIMESTEP offset table.
struct LammpsDumpSession {
  std::mutex mu;
  std::string path;
  std::unique_ptr<OwnedFdStream> io;
  std::vector<std::uint64_t> offsets;
  int lastFrame = 0;
  bool fullyIndexed = false;
  seams::files::Stamp stamp;

  int descriptor() const { return io ? io->descriptor() : -1; }
  std::istream &stream() { return io->stream(); }

  bool open(const std::string &filename) {
    path = filename;
    const auto now = seams::files::stampOf(filename);
    if (!now) {
      return false;
    }
    stamp = *now;
    const int raw = openForRead(filename);
    if (raw < 0) {
      return false;
    }
    io = std::make_unique<OwnedFdStream>(raw);
    offsets.clear();
    lastFrame = 0;
    fullyIndexed = false;
    return static_cast<bool>(stream());
  }

  bool stale() const {
    const auto now = seams::files::stampOf(path);
    return !now || !seams::files::sameText(*now, stamp);
  }

  // Every ITEM: TIMESTEP that begins a line, in one pass over the file. The
  // text passes through one window, so the length of a trajectory costs no
  // memory. An mmap of the file would fault with SIGBUS when another writer
  // truncates it before the pages are read. pread stops at the bytes that
  // still belong to this descriptor.
  bool indexAll() {
    const int fd = descriptor();
    const std::int64_t size = seekFd(fd, 0, SEEK_END);
    if (size <= 0) {
      return false;
    }
    constexpr std::string_view kMark = "ITEM: TIMESTEP";
    std::vector<char> window(
        static_cast<std::size_t>(std::min<std::int64_t>(size, 1 << 20)));
    std::vector<std::uint64_t> found;
    std::uint64_t base = 0; // where the window begins in the file
    std::size_t held = 0;   // the bytes in it
    std::size_t next = 0;   // the first one where no mark was looked for
    while (static_cast<std::int64_t>(base + held) < size) {
      const auto left = static_cast<std::uint64_t>(size) - (base + held);
      const std::int64_t n =
          readAt(fd, window.data() + held,
                 static_cast<std::size_t>(
                     std::min<std::uint64_t>(window.size() - held, left)),
                 base + held);
      if (n < 0) {
        if (errno == EINTR) {
          continue;
        }
        return false;
      }
      if (n == 0) {
        break;
      }
      held += static_cast<std::size_t>(n);
      const std::string_view text(window.data(), held);
      for (auto at = text.find(kMark, next); at != std::string_view::npos;
           at = text.find(kMark, at + kMark.size())) {
        if (base + at == 0 || text[at - 1] == '\n') {
          found.push_back(base + at);
        }
      }
      // A mark can begin in the last bytes and end in the next window. The
      // byte before it says whether it begins a line.
      if (held >= kMark.size()) {
        base += held - kMark.size();
        std::memmove(window.data(), window.data() + held - kMark.size(), kMark.size());
        held = kMark.size();
        next = 1;
      }
    }
    offsets = std::move(found);
    fullyIndexed = true;
    return !offsets.empty();
  }

  bool discoverNext() {
    if (offsets.empty()) {
      stream().clear();
      stream().seekg(0);
    } else {
      stream().clear();
      stream().seekg(static_cast<std::streamoff>(offsets.back()));
      std::string skip;
      if (!std::getline(stream(), skip)) {
        return false;
      }
    }
    while (stream()) {
      const auto here = stream().tellg();
      if (here < 0) {
        return false;
      }
      std::string line;
      if (!std::getline(stream(), line)) {
        return false;
      }
      if (isLammpsTimestep(line)) {
        offsets.push_back(static_cast<std::uint64_t>(here));
        return true;
      }
    }
    return false;
  }

  bool positionAt(int frame) {
    if (frame < 1) {
      return false;
    }
    if (lastFrame + 1 == frame && lastFrame > 0) {
      // The next frame begins where the last one was left, unless another
      // line stands between them. Then it is looked for below.
      const auto here = stream().tellg();
      std::string line;
      if (here >= 0 && std::getline(stream(), line) && isLammpsTimestep(line)) {
        if (static_cast<int>(offsets.size()) < frame) {
          offsets.push_back(static_cast<std::uint64_t>(here));
        }
        lastFrame = frame;
        return true;
      }
    }
    while (static_cast<int>(offsets.size()) < frame) {
      if (!discoverNext()) {
        return false;
      }
    }
    stream().clear();
    stream().seekg(static_cast<std::streamoff>(offsets[static_cast<std::size_t>(frame - 1)]));
    std::string line;
    if (!std::getline(stream(), line) || !isLammpsTimestep(line)) {
      return false;
    }
    lastFrame = frame;
    return true;
  }

  int nframes() {
    if (!fullyIndexed) {
      indexAll();
    }
    if (!fullyIndexed) {
      while (discoverNext()) {
      }
      fullyIndexed = true;
    }
    return static_cast<int>(offsets.size());
  }

  bool ensureIndexed(int frame) {
    if (frame < 1) {
      return false;
    }
    if (!fullyIndexed && static_cast<int>(offsets.size()) < frame) {
      indexAll();
    }
    while (static_cast<int>(offsets.size()) < frame) {
      if (!discoverNext()) {
        return false;
      }
    }
    return true;
  }
};

std::mutex gDumpMu;
std::unordered_map<std::string, std::shared_ptr<LammpsDumpSession>> gDumps;

std::shared_ptr<LammpsDumpSession> sessionFor(const std::string &filename) {
  if (!gen::file_exists(filename)) {
    return nullptr;
  }
  std::lock_guard<std::mutex> lock(gDumpMu);
  auto &slot = gDumps[filename];
  if (!slot || slot->stale()) {
    slot = std::make_shared<LammpsDumpSession>();
    if (!slot->open(filename)) {
      slot.reset();
      return nullptr;
    }
  }
  return slot;
}

void noteCoordColumn(int col, const std::string &tok, int &x, int &y,
                     int &z) {
  // LAMMPS ReaderNative (src/reader_native.cpp): take x if present,
  // otherwise the first of xs / xu / xsu in column order.
  if (tok == "x") {
    x = col;
  } else if ((tok == "xu" || tok == "xs" || tok == "xsu") && x < 0) {
    x = col;
  } else if (tok == "y") {
    y = col;
  } else if ((tok == "yu" || tok == "ys" || tok == "ysu") && y < 0) {
    y = col;
  } else if (tok == "z") {
    z = col;
  } else if ((tok == "zu" || tok == "zs" || tok == "zsu") && z < 0) {
    z = col;
  }
}

// The columns that the reader uses, by the names on an ITEM: ATOMS line. The
// other ones may hold any text, such as the name of an element.
class DumpColumns {
public:
  enum Use : std::size_t { Type, X, Y, Z, Id, Mol };
  using Row = std::array<double, 6>;

  // `words` are the words of the line, with ITEM: and ATOMS in front. With
  // `placesOnly` the type and the molecule are two of the other columns.
  DumpColumns(std::vector<std::string> words, bool placesOnly)
      : names_(std::move(words)), needed_(placesOnly ? X : Type) {
    names_.erase(names_.begin(), names_.begin() + 2);
    for (std::size_t i = 0; i < names_.size(); ++i) {
      const int col = static_cast<int>(i);
      if (names_[i] == "type" && !placesOnly) {
        column_[Type] = col;
      } else if (names_[i] == "mol" && !placesOnly) {
        column_[Mol] = col;
      } else if (names_[i] == "id") {
        column_[Id] = col;
      } else {
        noteCoordColumn(col, names_[i], column_[X], column_[Y], column_[Z]);
      }
    }
    for (const Use axis : {X, Y, Z}) {
      scaled_[axis - X] =
          has(axis) && names_[static_cast<std::size_t>(column_[axis])].find('s', 1) == 1;
    }
    const int last = *std::max_element(column_.begin(), column_.end());
    use_.assign(static_cast<std::size_t>(last + 1), kNone);
    for (std::size_t use = 0; use < column_.size(); ++use) {
      if (column_[use] != kNone) {
        use_[static_cast<std::size_t>(column_[use])] = static_cast<int>(use);
      }
    }
  }

  bool has(Use use) const { return column_[use] != kNone; }

  // Whether a coordinate is a fraction of an edge: xs and xsu, not x and xu.
  bool scaled(Use axis) const { return scaled_[axis - X]; }

  // How many of the three coordinates are.
  int scaled() const { return int{scaled_[0]} + int{scaled_[1]} + int{scaled_[2]}; }

  // The first column that an atom needs and the line does not name, or null.
  const char *missing() const {
    constexpr std::array<const char *, 4> names = {"type", "x", "y", "z"};
    for (std::size_t use = needed_; use < names.size(); ++use) {
      if (column_[use] == kNone) {
        return names[use];
      }
    }
    return nullptr;
  }

  // Reads the numbers of an atom line. Returns an empty text, or what keeps
  // the line from being an atom.
  std::string read(const std::string &line, Row &row) const {
    const char *p = line.data();
    const char *const end = p + line.size();
    for (std::size_t col = 0; col < use_.size(); ++col) {
      const char *const first = nextField(p, end);
      if (use_[col] == kNone) {
        p = fieldEnd(first, end);
        continue;
      }
      const auto use = static_cast<std::size_t>(use_[col]);
      const bool place = use == X || use == Y || use == Z;
      if (readNumber(p, end, row[use]) && (place || isInt(row[use]))) {
        continue;
      }
      if (first == end) {
        return "ends before column " + names_[col];
      }
      const auto shown = std::min<std::ptrdiff_t>(fieldEnd(first, end) - first, 40);
      return "holds \"" + std::string(first, first + shown) + "\" in column " + names_[col];
    }
    return {};
  }

private:
  static constexpr int kNone = -1;

  // An ID, a type and a molecule are whole numbers that an int holds.
  static bool isInt(double value) {
    return value == std::trunc(value) && value >= std::numeric_limits<int>::min() &&
           value <= std::numeric_limits<int>::max();
  }

  std::vector<std::string> names_;
  std::size_t needed_; // an atom needs the uses from this one to Z
  std::array<int, 6> column_ = {kNone, kNone, kNone, kNone, kNone, kNone}; // by use
  std::array<bool, 3> scaled_{};                                           // by axis
  std::vector<int> use_; // by column, up to the last one that is used
};

// The cell of ITEM: BOX BOUNDS abc origin, which dump_modify triclinic/general
// writes: on each line an edge along any direction, then a coordinate of the
// origin. LAMMPS runs with the edge a along x and b in the xy plane and turns
// that frame about the origin for the dump. The engine works in the frame of
// the run, so turn() turns an atom back.
class GeneralCell {
public:
  void add(const std::string &line) {
    double fields[4];
    const int n = parseDumpFields(line, fields, 4);
    numbers_.insert(numbers_.end(), fields, fields + n);
  }

  // Stores the cell in the cloud. False when the lines are no right-handed one.
  bool store(molSys::PointCloud<molSys::Point<double>, double> &yCloud) {
    if (numbers_.size() != 12) {
      return false;
    }
    const Eigen::Map<const Eigen::Matrix<double, 3, 4, Eigen::RowMajor>> lines(numbers_.data());
    const Eigen::Matrix3d edges = lines.leftCols<3>().transpose();
    origin_ = lines.col(3);
    const Eigen::Vector3d x = edges.col(0).normalized();
    const Eigen::Vector3d z = edges.col(0).cross(edges.col(1)).normalized();
    turn_.row(0) = x;
    turn_.row(1) = z.cross(x);
    turn_.row(2) = z;
    Eigen::Matrix3d turned = turn_ * edges;
    // A right angle that has gone through a rotation and the digits of a file
    // is off by a rounding, and the cell stays an orthorhombic one.
    const double least = 1e-10 * edges.colwise().norm().maxCoeff();
    turned = (turned.array().abs() < least).select(0.0, turned);
    return nneigh::setBoxFromLammpsEdges(yCloud, origin_[0], origin_[1], origin_[2],
                                         turned(0, 0), turned(1, 1), turned(2, 2),
                                         turned(0, 1), turned(0, 2), turned(1, 2));
  }

  // Turns the place of an atom. A fraction of an edge is the same in both.
  void turn(DumpColumns::Row &row) const {
    Eigen::Map<Eigen::Vector3d> r(&row[DumpColumns::X]);
    const Eigen::Vector3d from = turn_ * (r - origin_);
    r = origin_ + from;
  }

private:
  std::vector<double> numbers_;
  Eigen::Vector3d origin_ = Eigen::Vector3d::Zero();
  Eigen::Matrix3d turn_ = Eigen::Matrix3d::Identity(); // from the dump to the run
};

// What keeps these columns from giving a place in the cell, or an empty text.
std::string noPlaces(const DumpColumns &columns, bool general, const gen::FracBox &cell) {
  if (const char *const name = columns.missing()) {
    return std::string("its ITEM: ATOMS line names no ") + name + " column";
  }
  if (general && columns.scaled() != 0 && columns.scaled() != 3) {
    return "its ITEM: ATOMS line mixes scaled and unscaled coordinates in a general "
           "triclinic box";
  }
  if (columns.scaled() != 0 && !cell.ok) {
    return "its coordinates are scaled and its header gives no cell";
  }
  return {};
}

// Turns the coordinates that are fractions of the edges into places. The edge
// c leans into x and y and b into x, so z comes first and then y.
void unscale(const DumpColumns &columns, const gen::FracBox &cell, DumpColumns::Row &row) {
  const auto along = [&](DumpColumns::Use axis, double from, double edge) {
    double &r = row[axis];
    if (!columns.scaled(axis)) {
      return (r - from) / edge;
    }
    const double fraction = r;
    r = from + fraction * edge;
    return fraction;
  };
  const double c = along(DumpColumns::Z, cell.oz, cell.lz);
  const double b = along(DumpColumns::Y, cell.oy + c * cell.yz, cell.ly);
  along(DumpColumns::X, cell.ox + b * cell.xy + c * cell.xz, cell.lx);
}

} // namespace

int sinp::nLammpsFrames(const std::string &filename) {
  try {
    auto sess = sessionFor(filename);
    if (sess == nullptr) {
      return 0;
    }
    std::lock_guard<std::mutex> lock(sess->mu);
    return sess->nframes();
  } catch (const std::ios_base::failure &) {
    return 0;
  }
}

void sinp::dropLammpsDumpIndex(const std::string &filename) {
  std::lock_guard<std::mutex> lock(gDumpMu);
  gDumps.erase(filename);
}

void sinp::forEachLammpsFrame(
    const std::string &filename, int first, int last, int typeFilter,
    const std::function<void(
        int, molSys::PointCloud<molSys::Point<double>, double> &)> &fn,
    int nThreads, int part, int parts) {
  const int nframes = nLammpsFrames(filename);
  if (nframes <= 0) {
    return;
  }
  if (first < 1) {
    first = 1;
  }
  if (last <= 0 || last > nframes) {
    last = nframes;
  }
  if (first > last) {
    return;
  }
  parts = std::max(parts, 1);
  if (part < 0 || part >= parts) {
    return;
  }
  std::vector<int> frames;
  for (int round = 0; first + round * parts <= last; ++round) {
    const int slot = round % 2 == 0 ? part : parts - 1 - part;
    const int frame = first + round * parts + slot;
    if (frame <= last) {
      frames.push_back(frame);
    }
  }
  const int count = static_cast<int>(frames.size());

  // The handler runs inside the OpenMP region and must not throw: no lock,
  // no string copy, only the first exception kept.
  std::atomic<bool> failed{false};
  std::exception_ptr error;
#ifdef SEAMS_HAS_OPENMP
  const int threads = nThreads > 0 ? nThreads : omp_get_max_threads();
#pragma omp parallel for schedule(dynamic, 1) num_threads(threads)             \
    if (threads > 1 && count > 1)
#endif
  for (int k = 0; k < count; ++k) {
    const int frame = frames[static_cast<std::size_t>(k)];
    try {
      molSys::PointCloud<molSys::Point<double>, double> cloud;
      if (typeFilter > 0) {
        cloud = readLammpsTrjO(filename, frame, cloud, typeFilter);
      } else {
        cloud = readLammpsTrj(filename, frame, cloud);
      }
      fn(frame, cloud);
    } catch (...) {
      if (!failed.exchange(true, std::memory_order_acq_rel)) {
        error = std::current_exception();
      }
    }
  }
  if (error) {
    try {
      std::rethrow_exception(error);
    } catch (const std::exception &ex) {
      throw std::runtime_error(ex.what());
    }
  }
}

/**
 * @details Get all the ring information, from the R.I.N.G.S. file. Each line
 * contains the IDs of the atoms in the ring. This is saved inside a vector of
 * vectors. Rings which have more than three consecutive water molecules are
 * discarded.
 */
std::vector<std::vector<int>> sinp::readBonds(std::string filename) {
  std::unique_ptr<std::ifstream> inpFile;
  inpFile = std::make_unique<std::ifstream>(filename);
  std::vector<std::vector<int>> bonds;
  std::string line;                // Current line being read in
  std::vector<std::string> tokens; // Vector containing word tokens
  std::vector<int> id;             // Vector for the IDs in the ring

  if (!(gen::file_exists(filename))) {
    std::cerr << "Fatal Error: The bond file does not exist or you gave the "
                 "wrong path.\n";
    // Throw exception?
    return bonds;
  }

  // Format of the file:
  // 481 Bonds
  // 272    214    906   1361    388      1
  // 388   1361   1042   1548    237      1
  // 272   1536   1582   1701   1905      1

  if (inpFile->is_open()) {
    // ----------------------------------------------------------
    // At this point we know that the file is open
    std::getline((*inpFile), line); // Read in bonds
    // Run this until EOF or you reach the next timestep
    while (std::getline((*inpFile), line)) {
      // Read in lines and tokenize them into std::string words
      tokens = gen::tokenizer(line);

      id.clear();
      bool ok = true;
      for (int i = 0; i < static_cast<int>(tokens.size()); i++) {
        try {
          id.push_back(std::stoi(tokens[static_cast<std::size_t>(i)]));
        } catch (...) {
          ok = false;
          break;
        }
      }
      if (!ok || id.empty()) {
        continue;
      }
      bonds.push_back(id);

    } // end of while, till EOF
    // The comment above this function shows a RINGS line whose last
    // column is a constant 0/1 flag, not an atom ID. Drop that column
    // only when every row carries the same flag and is wider than a pair.
    bool dropFlag = !bonds.empty();
    int flag = 0;
    for (std::size_t row = 0; row < bonds.size(); row++) {
      const auto &ids = bonds[row];
      if (ids.size() < 3 || (ids.back() != 0 && ids.back() != 1)) {
        dropFlag = false;
        break;
      }
      if (row == 0) {
        flag = ids.back();
      } else if (ids.back() != flag) {
        dropFlag = false;
        break;
      }
    }
    if (dropFlag) {
      for (auto &ids : bonds) {
        ids.pop_back();
      }
    }
    // ----------------------------------------------------------
  } // End of if file open statement

  inpFile->close();

  return bonds;
}
namespace {

// Extended XYZ stores the cell as Lattice="ax ay az bx by bz cx cy cz".
// A reduced cell becomes the LAMMPS box (lengths, then xy xz yz). The
// coordinate span is not a cell.
bool latticeCell(const std::string &comment,
                 molSys::PointCloud<molSys::Point<double>, double> &yCloud) {
  const auto key = comment.find("Lattice=");
  if (key == std::string::npos) {
    return false;
  }
  const auto open = comment.find_first_of("\"'", key + 8);
  if (open == std::string::npos) {
    throw std::runtime_error("XYZ Lattice is not a cell.");
  }
  const char quote = comment[open];
  const auto close = comment.find(quote, open + 1);
  if (close == std::string::npos) {
    throw std::runtime_error("XYZ Lattice is not a cell.");
  }
  std::istringstream in(comment.substr(open + 1, close - open - 1));
  double cell[9];
  for (double &value : cell) {
    if (!(in >> value)) {
      throw std::runtime_error("XYZ Lattice is not a cell.");
    }
  }
  const double ax = cell[0];
  const double ay = cell[1];
  const double az = cell[2];
  const double bx = cell[3];
  const double by = cell[4];
  const double bz = cell[5];
  const double cx = cell[6];
  const double cy = cell[7];
  const double cz = cell[8];
  const double scale = std::max(std::abs(ax), std::max(std::abs(by), std::abs(cz)));
  const double tol = 1e-8 * (scale > 1.0 ? scale : 1.0);
  if (!(ax > 0.0 && by > 0.0 && cz > 0.0) || std::abs(ay) > tol ||
      std::abs(az) > tol || std::abs(bz) > tol) {
    throw std::runtime_error("XYZ Lattice is not a reduced cell.");
  }
  // The reduced frame is the one of setBoxFromLammpsEdges: a along x, b in
  // the xy plane. A cell with no tilt above the tolerance is orthorhombic.
  const bool tilt =
      std::abs(bx) > tol || std::abs(cx) > tol || std::abs(cy) > tol;
  return nneigh::setBoxFromLammpsEdges(yCloud, 0.0, 0.0, 0.0, ax, by, cz,
                                       tilt ? bx : 0.0, tilt ? cx : 0.0,
                                       tilt ? cy : 0.0);
}

} // namespace

/**
 * @details Function for reading in an XYZ file
 */
molSys::PointCloud<molSys::Point<double>, double> sinp::readXYZ(std::string filename) {
  std::unique_ptr<std::ifstream> xyzFile;
  xyzFile = std::make_unique<std::ifstream>(filename);
  molSys::PointCloud<molSys::Point<double>, double>
      yCloud;
  std::string line;                // Current line being read in
  std::vector<std::string> tokens; // Vector containing word tokens
  std::vector<double> numbers;     // Vector containing type double numbers
  int nop = -1;                    // Number of atoms in targetFrame
  int iatom = 0;
  molSys::Point<double> iPoint; // Current point being read in from the file
  double xLo = 0.0, xHi = 0.0, yLo = 0.0, yHi = 0.0, zLo = 0.0, zHi = 0.0;
  bool haveLattice = false;

  if (!(gen::file_exists(filename))) {
    std::cerr
        << "Fatal Error: The file does not exist or you gave the wrong path.\n";
    // Throw exception?
        throw std::runtime_error("Wrong filepath");
  }

  // --------
  // Before filling up the PointCloud, if the vectors are filled
  // empty them
  //yCloud = molSys::clearPointCloud(yCloud);
  // --------

  // Format of an XYZ file:
  //  1970
  // generated by VMD
  //  O         43.603500       16.926201       15.215700
  //  O         39.912601       14.775100       19.379200
  if (xyzFile->is_open()) {

    // ----------------------------------------------------------
    // At this point we know that the XYZ file is open

    // The first line contains the number of atoms
    if (!std::getline((*xyzFile), line)) {
      xyzFile->close();
      throw std::runtime_error("XYZ header is not an atom count.");
    }
    try {
      nop = std::stoi(line);
    } catch (...) {
      xyzFile->close();
      throw std::runtime_error("XYZ header is not an atom count.");
    }
    if (!declaredAtomsOk(nop)) {
      xyzFile->close();
      throw std::runtime_error("XYZ header is not an atom count.");
    }
    // The comment may carry an extended-XYZ Lattice.
    std::string comment;
    std::getline((*xyzFile), comment);
    try {
      haveLattice = latticeCell(comment, yCloud);
    } catch (...) {
      xyzFile->close();
      throw;
    }
    struct stat st {};
    const auto at = static_cast<long long>(xyzFile->tellg());
    const long long left =
        ::stat(filename.c_str(), &st) == 0 && at >= 0
            ? static_cast<long long>(st.st_size) - at
            : 0;
    // "0 0 0" and its newline.
    yCloud.pts.reserve(atomsThatFit(nop, left, 6));
    yCloud.nop = nop;
    // Run this until EOF or you reach the next timestep
    std::map<std::string, int> elementType;
    // Stop at the declared count. A later frame is the next record,
    // not extra atoms of this one.
    while (static_cast<int>(yCloud.pts.size()) < nop &&
           std::getline((*xyzFile), line)) {

      // Read in lines and tokenize them into std::string words and <double>
      // numbers
      tokens = gen::tokenizer(line);
      numbers = gen::tokenizerDouble(line);

      // Skip whitespace
      if (tokens.size() == 0) {
        continue;
      }

      const std::size_t coordinateOffset = tokens.size() >= 4 ? 1 : 0;
      if (tokens.size() < coordinateOffset + 3) {
        continue;
      }

      // One element stays type 1. A second element takes the next type,
      // in order of first appearance, so Si then N is 1 then 2.
      if (coordinateOffset == 1) {
        const std::string &symbol = tokens[0];
        char *end = nullptr;
        std::strtod(symbol.c_str(), &end);
        const bool numeric = end != symbol.c_str() && *end == '\0';
        if (numeric) {
          iPoint.type = 1;
        } else {
          auto found = elementType.find(symbol);
          if (found == elementType.end()) {
            const int id = static_cast<int>(elementType.size()) + 1;
            found = elementType.emplace(symbol, id).first;
          }
          iPoint.type = found->second;
        }
      } else {
        iPoint.type = 1;
      }
      try {
        iPoint.x = std::stod(tokens[coordinateOffset]);
        iPoint.y = std::stod(tokens[coordinateOffset + 1]);
        iPoint.z = std::stod(tokens[coordinateOffset + 2]);
      } catch (...) {
        xyzFile->close();
        throw std::runtime_error("XYZ coordinate is not a number.");
      }
      if (yCloud.pts.empty()) {
        xLo = xHi = iPoint.x;
        yLo = yHi = iPoint.y;
        zLo = zHi = iPoint.z;
      } else {
        xLo = std::min(xLo, iPoint.x);
        xHi = std::max(xHi, iPoint.x);
        yLo = std::min(yLo, iPoint.y);
        yHi = std::max(yHi, iPoint.y);
        zLo = std::min(zLo, iPoint.z);
        zHi = std::max(zHi, iPoint.z);
      }
      iatom++;
      iPoint.molID = iatom;
      iPoint.atomID = iatom;
      yCloud.pts.push_back(iPoint);
      mapAtomIdToIndex(yCloud);
    } // end of while, looping through lines till EOF
    // ----------------------------------------------------------
  } // End of if file open statement

  xyzFile->close();

  if (!haveLattice && yCloud.pts.size() == 1) {
    xHi = xLo + 10;
    yHi = yLo + 10;
    zHi = zLo + 10;
  } // for a single point in the system (never happens)

  if (!haveLattice) {
    yCloud.box = {xHi - xLo, yHi - yLo, zHi - zLo};
    yCloud.boxLow = {xLo, yLo, zLo};
  }
  yCloud.currentFrame = 1;

  if (yCloud.pts.size() != static_cast<std::size_t>(yCloud.nop)) {
    // A short or over-long frame is not a structure. Callers that kept
    // the header count used to index past pts, and callers that rewrote
    // nop used to report the fragment as one frame.
    throw std::runtime_error(
        "XYZ frame is truncated: expected " + std::to_string(yCloud.nop) +
        " atoms, read " + std::to_string(yCloud.pts.size()) + ".");
  }

  return yCloud;
}

// External Libraries

namespace {
// Which atoms a read keeps. Places keeps all of them and reads neither their
// types nor their molecules.
enum class LammpsKeep { All, Places, Type, TypeInSlice };

bool keepsOneType(LammpsKeep keep) {
  return keep == LammpsKeep::Type || keep == LammpsKeep::TypeInSlice;
}

// The descriptor was opened with the stream, so it names the same inode.
// fstat's result is checked. A failure is a change, and the stat is not used.
bool dumpChangedDuringRead(int fd, const std::string &path,
                           const struct stat &opened) {
  struct stat now {};
  if (::fstat(fd, &now) != 0) {
    return true;
  }
  if (now.st_size != opened.st_size) {
    return true;
  }
  struct stat atPath {};
  if (stat(path.c_str(), &atPath) != 0) {
    return true;
  }
  return atPath.st_ino != now.st_ino;
}

// A writer can append in the gap between the last byte and this check.
// One short poll keeps that snapshot. A file that stays the same size
// and inode through the poll is finished, and a short frame is an error.
bool dumpStillGrowing(int fd, const std::string &path, const struct stat &opened) {
  if (dumpChangedDuringRead(fd, path, opened)) {
    return true;
  }
  const auto deadline =
      std::chrono::steady_clock::now() + std::chrono::milliseconds(50);
  while (std::chrono::steady_clock::now() < deadline) {
    std::this_thread::sleep_for(std::chrono::milliseconds(1));
    if (dumpChangedDuringRead(fd, path, opened)) {
      return true;
    }
  }
  return false;
}

// Parse one snapshot. The session has already consumed ITEM: TIMESTEP.
// Stop at the next ITEM: TIMESTEP and seek back so the live position sits
// on that line, matching LAMMPS ReaderNative::read_time.
void parseLammpsFrameBody(
    std::istream &file, int fd, const std::string &path, int frame,
    molSys::PointCloud<molSys::Point<double>, double> &yCloud, int typeFilter,
    LammpsKeep keep, bool isSlice, std::array<double, 3> coordLow,
    std::array<double, 3> coordHigh) {
  struct stat opened {};
  const bool haveOpened = fstat(fd, &opened) == 0;
  std::string line;
  std::vector<std::string> tokens;
  std::vector<double> tilt;
  int nop = -1;
  bool readNOP = false;
  bool readBox = false;
  bool isTriclinic = false;
  std::optional<GeneralCell> general; // the cell, when it has any direction
  std::optional<DumpColumns> columns; // while the atoms are read
  gen::FracBox cell;                  // for the scaled ones among them
  std::string unusable;               // why they give no places
  std::string refused;                // the same, once an atom line asks for them
  int lines = 0;                      // atom lines with columns that do
  int atoms = 0;                      // those with all their numbers, of any type
  std::string leftOut;                // what is wrong with the first other one
  molSys::Point<double> iPoint;

  while (true) {
    const auto mark = file.tellg();
    if (!std::getline(file, line)) {
      break;
    }
    if (isLammpsTimestep(line)) {
      if (mark >= 0) {
        file.clear();
        file.seekg(mark);
      }
      break;
    }

    const bool itemLine = isLammpsItem(line);
    if (itemLine) {
      tokens = gen::tokenizer(line);
      // The atoms end at an item of any kind: the time and the units of the
      // next frame stand in front of its ITEM: TIMESTEP.
      columns.reset();
    } else {
      tokens.clear();
    }

    if (readNOP && !itemLine) {
      if (parseDumpInt(line, nop) && nop >= 0) {
        if (!declaredAtomsOk(nop)) {
          throw std::runtime_error("declared atom count is past the reader limit");
        }
        const auto at = static_cast<long long>(file.tellg());
        const long long left =
            haveOpened && at >= 0 ? static_cast<long long>(opened.st_size) - at : 0;
        // The fewest columns a dump can carry is "x y z".
        const std::size_t hint = atomsThatFit(nop, left, 6);
        yCloud.pts.reserve(hint);
        yCloud.idIndexMap.reserve(hint);
        if (!keepsOneType(keep)) {
          yCloud.nop = nop;
        }
      }
      readNOP = false;
    }
    if (readBox) {
      if (itemLine) {
        readBox = false;
        if (general && !general->store(yCloud)) {
          throw std::runtime_error(
              sinp::unreadFrame(frame, path, "the edges of its box are no right-handed cell"));
        }
        if (isTriclinic) {
          for (std::size_t k = 0; k < tilt.size(); k++) {
            yCloud.box.push_back(tilt[k]);
          }
        }
      } else if (general) {
        general->add(line);
      } else {
        double fields[3];
        const int n = parseDumpFields(line, fields, 3);
        if (n >= 2) {
          yCloud.box.push_back(fields[1] - fields[0]);
          yCloud.boxLow.push_back(fields[0]);
          if (n >= 3) {
            isTriclinic = true;
            tilt.push_back(fields[2]);
          }
        }
      }
    }
    if (columns && line.find_first_not_of(" \t\r") != std::string::npos) {
      if (!unusable.empty()) {
        refused = unusable;
        continue;
      }
      lines += 1;
      DumpColumns::Row row{};
      const std::string wrong = columns->read(line, row);
      if (!wrong.empty()) {
        if (leftOut.empty()) {
          leftOut = wrong;
        }
        continue;
      }
      if (columns->scaled() != 0) {
        unscale(*columns, cell, row);
      } else if (general) {
        general->turn(row);
      }
      atoms += 1;
      iPoint.type = static_cast<int>(row[DumpColumns::Type]);
      // A dump with no id column cannot reuse the type column: every
      // oxygen would share one ID and the last atom would win the map.
      iPoint.atomID =
          columns->has(DumpColumns::Id) ? static_cast<int>(row[DumpColumns::Id]) : atoms;
      iPoint.molID = columns->has(DumpColumns::Mol) ? static_cast<int>(row[DumpColumns::Mol])
                                                    : iPoint.atomID;
      iPoint.x = row[DumpColumns::X];
      iPoint.y = row[DumpColumns::Y];
      iPoint.z = row[DumpColumns::Z];
      if (isSlice) {
        iPoint.inSlice = sinp::atomInSlice(iPoint.x, iPoint.y, iPoint.z,
                                           coordLow, coordHigh);
        if (keep == LammpsKeep::TypeInSlice && !iPoint.inSlice) {
          continue;
        }
      }
      if (keepsOneType(keep) && iPoint.type != typeFilter) {
        continue;
      }
      yCloud.pts.push_back(iPoint);
      mapAtomIdToIndex(yCloud);
    }

    if (itemLine && tokens.size() > 1) {
      if (tokens[1] == "NUMBER") {
        readNOP = true;
      } else if (tokens[1] == "BOX") {
        readBox = true;
        general.reset();
        if (std::find(tokens.begin(), tokens.end(), "abc") != tokens.end()) {
          general.emplace();
        }
      } else if (tokens[1] == "ATOMS") {
        columns.emplace(tokens, keep == LammpsKeep::Places);
        cell = gen::makeFracBox(yCloud);
        unusable = noPlaces(*columns, general.has_value(), cell);
      }
    }
  }

  if (nop != 0 && lines == 0 && !refused.empty()) {
    throw std::runtime_error(sinp::unreadFrame(frame, path, refused));
  }

  // Fewer atom lines than the declared count is not a frame when the
  // file is finished. A count that does not fit in int leaves nop unset
  // and is not this case. A dump still being written changes under the
  // read; that snapshot keeps the atoms it has.
  // A read error is the stream state (errno on the owned descriptor),
  // not a finished short file. A stable size and inode is a finished file.
  if (nop >= 0 && lines < nop && !streamReadFailed(file) &&
      !(haveOpened && dumpStillGrowing(fd, path, opened))) {
    throw std::runtime_error(
        "LAMMPS dump frame is truncated: expected " + std::to_string(nop) +
        " atoms, read " + std::to_string(lines) + ".");
  }

  // A frame cut short (a dump still being written) and one with a line that is
  // no atom keep the atoms they have. The warning goes to stderr, which every
  // rank of a frame split keeps, as one text, because threads write there too.
  yCloud.nop = static_cast<int>(yCloud.pts.size());
  if (nop >= 0 ? atoms != nop : atoms > 0 || !leftOut.empty()) {
    std::cerr << "Warning: frame " + std::to_string(frame) + " of " + path + ": " +
                     (nop >= 0 ? "expected " + std::to_string(nop) + " atoms"
                               : std::string("no count of atoms in the header")) +
                     ", read " + std::to_string(atoms) + "." +
                     (leftOut.empty() ? "" : " The first line left out " + leftOut + ".") + "\n";
  }
}

struct CloneRead {
  std::unique_ptr<OwnedFdStream> io;
};

bool openCloneAt(const std::string &filename, int frame, CloneRead &out) {
  auto sess = sessionFor(filename);
  if (sess == nullptr) {
    return false;
  }
  std::uint64_t off = 0;
  {
    std::lock_guard<std::mutex> lock(sess->mu);
    if (!sess->ensureIndexed(frame)) {
      return false;
    }
    off = sess->offsets[static_cast<std::size_t>(frame - 1)];
  }
  const int raw = openForRead(filename);
  if (raw < 0) {
    return false;
  }
  out.io = std::make_unique<OwnedFdStream>(raw);
  out.io->stream().seekg(static_cast<std::streamoff>(off));
  std::string line;
  if (!std::getline(out.io->stream(), line) || !isLammpsTimestep(line)) {
    out.io.reset();
    return false;
  }
  return true;
}

// The text of a file from one place on, as far as it was asked for. pread,
// not mmap: a writer that truncates the dump faults an mmap with SIGBUS.
class TextFrom {
public:
  // `length` bounds the text: nothing that is appended later is read.
  TextFrom(int fd, std::uint64_t place, std::uint64_t length)
      : fd_(fd), place_(place), length_(length) {}
  const char *begin() const { return bytes_.data(); }
  const char *end() const { return bytes_.data() + bytes_.size(); }
  std::size_t size() const { return bytes_.size(); }
  std::uint64_t left() const { return length_ - bytes_.size(); }

  // Up to `more` further bytes. The text ends where a read finds nothing.
  // False when the descriptor cannot be read. The bytes may move.
  bool extend(std::size_t more) {
    const std::size_t held = bytes_.size();
    const auto want = static_cast<std::size_t>(std::min<std::uint64_t>(more, left()));
    bytes_.resize(held + want);
    std::size_t got = 0;
    while (got < want) {
      const std::int64_t n =
          readAt(fd_, bytes_.data() + held + got, want - got, place_ + held + got);
      if (n < 0 && errno == EINTR) {
        continue;
      }
      if (n < 0) {
        return false;
      }
      if (n == 0) {
        length_ = held + got;
        break;
      }
      got += static_cast<std::size_t>(n);
    }
    bytes_.resize(held + got);
    return true;
  }

private:
  int fd_;
  std::uint64_t place_;
  std::uint64_t length_;
  std::vector<char> bytes_;
};

// id type x y z on one orthorhombic frame. Anything else returns false and
// the streaming parser reads the frame. The map is filled in one pass so a
// 1e5-atom dump does not rehash and does not cross the iostream per line.
// Only the text of the frame is read, and another set of columns is refused
// after the first page.
bool parseIdTypeXyz(int fd, const std::string &filename, std::uint64_t frameAt,
                    molSys::PointCloud<molSys::Point<double>, double> &yCloud,
                    int typeFilter, LammpsKeep keep, std::uint64_t &nextAt,
                    bool *sawType2 = nullptr) {
  if (keep == LammpsKeep::TypeInSlice) {
    return false;
  }
  struct stat st {};
  if (::stat(filename.c_str(), &st) != 0 || st.st_size <= 0 ||
      frameAt >= static_cast<std::uint64_t>(st.st_size)) {
    return false;
  }
  constexpr std::size_t kPage = 4096;
  TextFrom text(fd, frameAt, static_cast<std::uint64_t>(st.st_size) - frameAt);
  if (!text.extend(kPage) || text.size() == 0) {
    return false;
  }
  const char *p = text.begin();
  const char *const end = text.end();
  auto nextLine = [&](const char *&s, const char *&e) {
    s = p;
    while (p < end && *p != '\n') {
      ++p;
    }
    e = p;
    if (e > s && e[-1] == '\r') {
      --e;
    }
    if (p < end && *p == '\n') {
      ++p;
    }
  };
  const char *s = nullptr;
  const char *e = nullptr;
  auto startsWith = [](const char *s, const char *e, const char *lit) {
    const std::size_t n = std::strlen(lit);
    return static_cast<std::size_t>(e - s) >= n && std::memcmp(s, lit, n) == 0;
  };
  nextLine(s, e);
  if (!startsWith(s, e, "ITEM: TIMESTEP")) {
    return false;
  }
  nextLine(s, e);
  nextLine(s, e);
  if (!startsWith(s, e, "ITEM: NUMBER")) {
    return false;
  }
  nextLine(s, e);
  int nop = 0;
  const char *np = s;
  if (!readNumber(np, e, nop) || !declaredAtomsOk(nop)) {
    return false;
  }
  nextLine(s, e);
  const std::string_view bounds(s, static_cast<std::size_t>(e - s));
  if (!startsWith(s, e, "ITEM: BOX") || bounds.find("xy") != std::string_view::npos ||
      bounds.find("abc") != std::string_view::npos) {
    return false;
  }
  double span[3];
  double low[3];
  for (int axis = 0; axis < 3; ++axis) {
    nextLine(s, e);
    const char *bp = s;
    double lo = 0;
    double hi = 0;
    if (!readNumber(bp, e, lo) || !readNumber(bp, e, hi)) {
      return false;
    }
    low[axis] = lo;
    span[axis] = hi - lo;
  }
  nextLine(s, e);
  while (e > s && (e[-1] == ' ' || e[-1] == '\t')) {
    --e;
  }
  if (std::string_view(s, static_cast<std::size_t>(e - s)) !=
          "ITEM: ATOMS id type x y z" ||
      p[-1] != '\n') {
    return false;
  }
  yCloud.pts.clear();
  yCloud.idIndexMap.clear();
  yCloud.box = {span[0], span[1], span[2]};
  yCloud.boxLow = {low[0], low[1], low[2]};
  const bool filter = keepsOneType(keep);
  int kept = 0;
  const auto atomsAt = static_cast<std::size_t>(p - text.begin());
  // "1 1 0 0 0" and its newline. A count the bytes cannot hold is a
  // truncated frame, found here before the table of the lines is sized.
  const auto rest = static_cast<long long>(text.size() - atomsAt + text.left());
  bool failed = atomsThatFit(nop, rest + 1, 10) < static_cast<std::size_t>(nop);
  if (failed) {
    nop = 0;
  }
  yCloud.idIndexMap.reserve(static_cast<std::size_t>(nop));
  // Where each atom line begins, and where the text behind the last one
  // does. The numbers are parsed with no per-line string, and the lines are
  // independent, so the team splits them.
  std::vector<std::size_t> lineAt(static_cast<std::size_t>(nop) + 1, atomsAt);
  for (std::size_t lines = 0; !failed && lines + 1 < lineAt.size();) {
    const std::size_t at = lineAt[lines];
    const void *const newline =
        at < text.size() ? std::memchr(text.begin() + at, '\n', text.size() - at) : nullptr;
    if (newline == nullptr && text.left() > 0) {
      // The lines of a frame have nearly one length. The digits an atom ID
      // gains along the frame are what the two percent are for.
      const std::size_t mean = lines > 0 ? (at - atomsAt) / lines + 1 : 64;
      const std::size_t more = (lineAt.size() - 1 - lines) * mean;
      failed = !text.extend(std::max(more + more / 50, kPage));
      continue;
    }
    if (at >= text.size() || startsWith(text.begin() + at, text.end(), "ITEM:")) {
      failed = true;
      continue;
    }
    // The last line of a file may lack its newline.
    lineAt[++lines] =
        newline == nullptr
            ? text.size() + 1
            : static_cast<std::size_t>(static_cast<const char *>(newline) - text.begin()) + 1;
  }
  const std::size_t behind = std::min(failed ? atomsAt : lineAt.back(), text.size());
  struct Parsed {
    int id = 0;
    int typ = 0;
    double x = 0;
    double y = 0;
    double z = 0;
    char ok = 0;
  };
  std::vector<Parsed> parsed(static_cast<std::size_t>(failed ? 0 : nop));
  if (!failed) {
#ifdef SEAMS_HAS_OPENMP
#pragma omp parallel for schedule(static) if (nop >= 1024 && !omp_in_parallel())
#endif
    for (int i = 0; i < nop; ++i) {
      const char *ap = text.begin() + lineAt[static_cast<std::size_t>(i)];
      const char *ae = text.begin() + lineAt[static_cast<std::size_t>(i) + 1] - 1;
      if (ae > ap && ae[-1] == '\r') {
        --ae;
      }
      Parsed row;
      row.ok = readNumber(ap, ae, row.id) && readNumber(ap, ae, row.typ) &&
                       readNumber(ap, ae, row.x) && readNumber(ap, ae, row.y) &&
                       readNumber(ap, ae, row.z)
                   ? 1
                   : 0;
      parsed[static_cast<std::size_t>(i)] = row;
    }
    yCloud.pts.reserve(static_cast<std::size_t>(nop));
    for (int i = 0; i < nop; ++i) {
      const Parsed &row = parsed[static_cast<std::size_t>(i)];
      if (!row.ok) {
        failed = true;
        break;
      }
      // The default oxygen choice is decided in this pass. A type-1
      // crystal never parses the frame a second time.
      if (sawType2 != nullptr && row.typ == 2) {
        *sawType2 = true;
      }
      if (filter && row.typ != typeFilter) {
        continue;
      }
      molSys::Point<double> point;
      point.atomID = row.id;
      point.molID = row.id;
      point.type = row.typ;
      point.x = row.x;
      point.y = row.y;
      point.z = row.z;
      yCloud.pts.push_back(point);
      if (!yCloud.idIndexMap.emplace(row.id, kept).second) {
        std::cerr << "Warning: duplicate atom ID " << row.id
                  << " in the input frame; the ID-to-index map keeps only the "
                     "last atom read with this ID\n";
        yCloud.idIndexMap[row.id] = kept;
      }
      ++kept;
    }
  }
  if (failed) {
    // The snapshot was taken at st.st_size. An append or a replace during
    // the copy changes that size or the inode. The atoms already parsed
    // are the frame; falling through would open the grown file, see a
    // stable short count, and report a finished truncated dump.
    struct stat later {};
    const bool moved = ::stat(filename.c_str(), &later) != 0 ||
                       later.st_size != st.st_size || later.st_ino != st.st_ino;
    if (moved && kept > 0) {
      yCloud.nop = kept;
      nextAt = frameAt + behind;
      return true;
    }
    yCloud.pts.clear();
    yCloud.idIndexMap.clear();
    yCloud.box.clear();
    yCloud.boxLow.clear();
    return false;
  }
  yCloud.nop = kept;
  nextAt = frameAt + behind;
  return true;
}

void loadLammpsFrame(
    const std::string &filename, int targetFrame,
    molSys::PointCloud<molSys::Point<double>, double> &yCloud, int typeFilter,
    LammpsKeep keep, bool isSlice, std::array<double, 3> coordLow,
    std::array<double, 3> coordHigh) {
  yCloud = molSys::clearPointCloud(yCloud);
  if (!gen::file_exists(filename)) {
    std::cerr << "Fatal Error: " << filename
              << " does not exist or you gave the wrong path.\n";
    yCloud.currentFrame = targetFrame;
    return;
  }
  auto sess = sessionFor(filename);
  if (sess == nullptr) {
    std::cerr << "Fatal Error: could not open " << filename << ".\n";
    yCloud.currentFrame = targetFrame;
    return;
  }
  std::unique_lock<std::mutex> lock(sess->mu, std::try_to_lock);
  if (lock.owns_lock()) {
    if (!sess->positionAt(targetFrame)) {
      std::cerr << "You entered a frame that doesn't exist.\n";
      yCloud.currentFrame = targetFrame;
      return;
    }
    std::uint64_t nextAt = 0;
    if (!isSlice && targetFrame >= 1 &&
        static_cast<std::size_t>(targetFrame) <= sess->offsets.size() &&
        parseIdTypeXyz(sess->descriptor(), filename,
                       sess->offsets[static_cast<std::size_t>(targetFrame - 1)],
                       yCloud, typeFilter, keep, nextAt)) {
      sess->stream().clear();
      sess->stream().seekg(static_cast<std::streamoff>(nextAt));
      yCloud.currentFrame = targetFrame;
      return;
    }
    parseLammpsFrameBody(sess->stream(), sess->descriptor(), filename, targetFrame,
                         yCloud, typeFilter, keep, isSlice, coordLow, coordHigh);
    yCloud.currentFrame = targetFrame;
    return;
  }
  CloneRead clone;
  if (!openCloneAt(filename, targetFrame, clone)) {
    std::cerr << "You entered a frame that doesn't exist.\n";
    yCloud.currentFrame = targetFrame;
    return;
  }
  parseLammpsFrameBody(clone.io->stream(), clone.io->descriptor(), filename, targetFrame,
                       yCloud, typeFilter, keep, isSlice, coordLow, coordHigh);
  yCloud.currentFrame = targetFrame;
}
} // namespace

molSys::PointCloud<molSys::Point<double>, double>
sinp::readDumpPlaces(const std::string &filename, int frame) {
  molSys::PointCloud<molSys::Point<double>, double> cloud;
  loadLammpsFrame(filename, frame, cloud, -1, LammpsKeep::Places, false, {}, {});
  return cloud;
}

bool sinp::readDefaultOxygen(
    const std::string &filename, int frame,
    molSys::PointCloud<molSys::Point<double>, double> &yCloud) {
  auto sess = sessionFor(filename);
  if (sess == nullptr) {
    return false;
  }
  std::unique_lock<std::mutex> lock(sess->mu, std::try_to_lock);
  if (!lock.owns_lock() || !sess->positionAt(frame)) {
    return false;
  }
  const std::uint64_t frameAt = sess->offsets[static_cast<std::size_t>(frame - 1)];
  bool saw2 = false;
  std::uint64_t nextAt = 0;
  yCloud = molSys::clearPointCloud(yCloud);
  if (!parseIdTypeXyz(sess->descriptor(), filename, frameAt, yCloud, 1,
                      LammpsKeep::Type, nextAt, &saw2)) {
    return false;
  }
  if (!saw2) {
    sess->stream().clear();
    sess->stream().seekg(static_cast<std::streamoff>(nextAt));
    yCloud.currentFrame = frame;
    return true;
  }
  yCloud = molSys::clearPointCloud(yCloud);
  nextAt = 0;
  if (!parseIdTypeXyz(sess->descriptor(), filename, frameAt, yCloud, 2,
                      LammpsKeep::Type, nextAt)) {
    return false;
  }
  sess->stream().clear();
  sess->stream().seekg(static_cast<std::streamoff>(nextAt));
  yCloud.currentFrame = frame;
  return true;
}

/**
 * @details  Function for reading in a lammps file. Reads in a specified frame
 *  (frame number and not timestep value).
 * @param[in] filename The name of the lammps trajectory file to be read in
 * @param[in] targetFrame The frame number whose information will be read in
 * @param[in,out] yCloud Storage for the frame. The result takes it over, so
 *  yCloud holds no atoms after the call.
 * @param[in] isSlice This decides whether a slice will be created or not
 * @param[in] coordLow Contains the lower limits of the slice, if a slice is to
 *  be created
 * @param[in] coordHigh Contains the upper limits of the slice, if a slice is to
 *  be created
 * @return The frame, or an empty cloud with a message on standard error when
 *  the file has no such frame
 */
molSys::PointCloud<molSys::Point<double>, double>
sinp::readLammpsTrj(std::string filename, int targetFrame,
                    molSys::PointCloud<molSys::Point<double>, double> &yCloud,
                    bool isSlice, std::array<double, 3> coordLow,
                    std::array<double, 3> coordHigh) {
  loadLammpsFrame(filename, targetFrame, yCloud, -1, LammpsKeep::All, isSlice,
                  coordLow, coordHigh);
  return std::move(yCloud);
}

/**
 * @details One LAMMPS dump frame, one atom type. The type argument is
 *  any LAMMPS type (the O in the name is historical). isSlice sets
 *  inSlice and does not drop atoms. nop is the type-filtered count.
 * @param[in] filename The name of the lammps trajectory file to be read in
 * @param[in] targetFrame The frame number whose information will be read in
 * @param[in,out] yCloud Storage for the frame. The result takes it over, so
 *  yCloud holds no atoms after the call.
 * @param[in] typeO The LAMMPS type ID to keep
 * @param[in] isSlice If true, set inSlice from the box; do not drop
 * @param[in] coordLow Lower limits of the slice. An axis with lo == hi
 *  is unconstrained.
 * @param[in] coordHigh Upper limits of the slice
 * @return The frame, or an empty cloud with a message on standard error when
 *  the file has no such frame
 */
molSys::PointCloud<molSys::Point<double>, double>
sinp::readLammpsTrjO(std::string filename, int targetFrame,
                     molSys::PointCloud<molSys::Point<double>, double> &yCloud,
                     int typeO, bool isSlice, std::array<double, 3> coordLow,
                     std::array<double, 3> coordHigh) {
  loadLammpsFrame(filename, targetFrame, yCloud, typeO, LammpsKeep::Type,
                  isSlice, coordLow, coordHigh);
  return std::move(yCloud);
}

/**
 * @details One LAMMPS dump frame, one atom type, dropping atoms
 *  outside the slice when isSlice is true. nop is the kept count.
 * @param[in] filename The name of the lammps trajectory file to be read in
 * @param[in] targetFrame The frame number whose information will be read in
 * @param[in,out] yCloud Storage for the frame. The result takes it over, so
 *  yCloud holds no atoms after the call.
 * @param[in] typeI The LAMMPS type ID to keep
 * @param[in] isSlice If true, drop atoms outside the box
 * @param[in] coordLow Lower limits of the slice. An axis with lo == hi
 *  is unconstrained.
 * @param[in] coordHigh Upper limits of the slice
 * @return The frame, or an empty cloud with a message on standard error when
 *  the file has no such frame
 */
molSys::PointCloud<molSys::Point<double>, double> sinp::readLammpsTrjreduced(
    std::string filename, int targetFrame,
    molSys::PointCloud<molSys::Point<double>, double> &yCloud, int typeI,
    bool isSlice, std::array<double, 3> coordLow,
    std::array<double, 3> coordHigh) {
  loadLammpsFrame(filename, targetFrame, yCloud, typeI,
                  LammpsKeep::TypeInSlice, isSlice, coordLow, coordHigh);
  return std::move(yCloud);
}

#ifdef SEAMS_HAS_READCON
#include <kept_files.hpp>
#include <readcon-core.hpp>
#include <numbers>
#ifdef SEAMS_HAS_READCON_DB
#include <readcon-db.h>
#endif

namespace {

bool conAnglesOrtho(const double angles[3]) {
  for (int k = 0; k < 3; k++) {
    if (std::abs(angles[k] - 90.0) > 1e-8) {
      return false;
    }
  }
  return true;
}

// CON lengths and angles are the ASE / eOn crystallographic basis.
// An orthorhombic cell stays three bound spans so the pair loop does
// not take the triclinic path. A shear is stored as dump spans plus
// xy, xz, yz, the same box a tilt dump already carries. The conversion
// does not need libminimage.
void applyConCell(molSys::PointCloud<molSys::Point<double>, double> &yCloud,
                  const double cell[3], const double angles[3]) {
  const double aLen = cell[0];
  const double bLen = cell[1];
  const double cLen = cell[2];
  yCloud.boxLow = {0.0, 0.0, 0.0};
  yCloud.boxEdges.clear();
  if (!(aLen > 0.0 && bLen > 0.0 && cLen > 0.0)) {
    yCloud.box = {aLen, bLen, cLen};
    return;
  }
  constexpr double deg = std::numbers::pi / 180.0;
  const double cosA = std::cos(angles[0] * deg);
  const double cosB = std::cos(angles[1] * deg);
  const double cosG = std::cos(angles[2] * deg);
  const double sinG = std::sin(angles[2] * deg);
  if (std::abs(sinG) < 1e-18) {
    yCloud.box = {aLen, bLen, cLen};
    return;
  }
  const double xy = bLen * cosG;
  const double ly = bLen * sinG;
  const double xz = cLen * cosB;
  const double yz = cLen * (cosA - cosB * cosG) / sinG;
  const double cz2 = cLen * cLen - xz * xz - yz * yz;
  if (!(cz2 > 0.0)) {
    yCloud.box = {aLen, bLen, cLen};
    return;
  }
  const double lz = std::sqrt(cz2);
  if (conAnglesOrtho(angles)) {
    yCloud.box = {aLen, ly, lz};
    return;
  }
  const double xmin = std::min(std::min(0.0, xy), std::min(xz, xy + xz));
  const double xmax = std::max(std::max(0.0, xy), std::max(xz, xy + xz));
  const double ymin = std::min(0.0, yz);
  const double ymax = std::max(0.0, yz);
  yCloud.box = {aLen + xmax - xmin, ly + ymax - ymin, lz, xy, xz, yz};
  yCloud.boxLow = {xmin, ymin, 0.0};
  yCloud.boxEdges = {aLen, ly, 0.0, 0.0};
}

bool cloudFromHandle(
    const readcon::RKRConFrame *handle, int frameNo,
    molSys::PointCloud<molSys::Point<double>, double> &yCloud) {
  readcon::CFrame *frame = readcon::rkr_frame_to_c_frame(handle);
  if (frame == nullptr) {
    return false;
  }
  applyConCell(yCloud, frame->cell, frame->angles);
  uintptr_t nxyz = 0;
  const double *xyz = readcon::rkr_frame_xyz_f64(handle, &nxyz);
  // n is the atom count and the buffer is row-major xyz. Matching only
  // y and z of atom 0 accepts a column-major buffer when that atom has
  // y == z and the next x happens to equal them.
  const bool rowMajor =
      xyz != nullptr && nxyz == frame->num_atoms &&
      (frame->num_atoms == 0 ||
       (xyz[0] == frame->atoms[0].x && xyz[1] == frame->atoms[0].y &&
        xyz[2] == frame->atoms[0].z &&
        (frame->num_atoms < 2 || xyz[3] == frame->atoms[1].x)));
  yCloud.pts.reserve(frame->num_atoms);
  for (size_t i = 0; i < frame->num_atoms; i++) {
    const readcon::CAtom &atom = frame->atoms[i];
    molSys::Point<double> pt;
    pt.type = static_cast<int>(atom.atomic_number);
    pt.atomID = static_cast<int>(atom.atom_id);
    pt.molID = pt.atomID;
    if (rowMajor) {
      pt.x = xyz[3 * i];
      pt.y = xyz[3 * i + 1];
      pt.z = xyz[3 * i + 2];
    } else {
      pt.x = atom.x;
      pt.y = atom.y;
      pt.z = atom.z;
    }
    yCloud.pts.push_back(pt);
    mapAtomIdToIndex(yCloud);
  }
  readcon::free_c_frame(frame);
  yCloud.nop = static_cast<int>(yCloud.pts.size());
  yCloud.currentFrame = frameNo;
  return true;
}

// readcon's last error: the line of the file, where it knows one, and the reason.
std::string readconReason() {
  const readcon::rkr_error *last = readcon::rkr_last_error();
  if (last == nullptr) {
    return "no reason given";
  }
  const std::string where = last->line > 0 ? "line " + std::to_string(last->line) + ": " : "";
  return where + last->message;
}

// Whether the last failure was the end of the file.
bool readconEnded() {
  const readcon::rkr_error *last = readcon::rkr_last_error();
  return last == nullptr ||
         last->code == static_cast<std::int32_t>(readcon::RKR_STATUS_INDEX_OUT_OF_BOUNDS);
}

// Whether a skip of so many frames from the start failed on the blank lines at
// the end of the file. A skip takes them for a broken frame when the frame
// before them names its sections. A parse takes them for the end.
bool skippedIntoBlank(const std::string &filename, std::size_t skip) {
  const auto failed = static_cast<std::size_t>(readcon::rkr_last_error()->frame_index);
  if (failed >= skip) {
    return false;
  }
  readcon::ConFrameIterator again(filename);
  return !again.nth(failed) && readconEnded();
}

// Reads the frame behind `skip` others into an empty cloud, with the number
// frameNo, and opens the file at the first call. Returns false at the end of
// the file. The iterator gives nothing there and nothing for a frame that does
// not parse, so readcon's last error tells the two apart. A file or a frame it
// cannot read throws std::runtime_error with the reason.
bool takeConFrame(std::optional<readcon::ConFrameIterator> &frames, const std::string &filename,
                  std::size_t skip, int frameNo,
                  molSys::PointCloud<molSys::Point<double>, double> &yCloud) {
  try {
    if (!frames) {
      frames.emplace(filename);
    }
    const std::optional<readcon::ConFrame> frame = frames->nth(skip);
    if (!frame) {
      const std::string why = readconReason();
      if (readconEnded() || skippedIntoBlank(filename, skip)) {
        return false;
      }
      throw std::runtime_error(why);
    }
    if (!cloudFromHandle(frame->get_handle(), frameNo, yCloud)) {
      throw std::runtime_error(readconReason());
    }
    return true;
  } catch (const std::bad_alloc &) {
    throw;
  } catch (const std::exception &e) {
    throw std::runtime_error(sinp::unreadFrame(frameNo, filename, e.what()));
  }
}

// A CON file that is read by frame number. An iterator passes every frame before
// the one asked for. Once the iterators have passed about as much text as the
// file holds, readcon looks up where each frame begins. That is one more pass,
// and from then on a read costs its own frame.
struct ConFile {
  std::optional<readcon::Trajectory> frames;
  bool refused = false; // as a whole
  double passed = 0.0;  // bytes
};

// One read of one frame. The file waits for the next one (kept_files.hpp).
class ConReader {
public:
  explicit ConReader(const std::string &filename)
      : filename_(filename), sources_(seams::files::settled({filename})),
        size_(sources_ ? static_cast<double>(sources_->front().stamp.size) : 0.0) {
    if (std::optional<ConFile> waiting = Waiting::take(sources_)) {
      file_ = std::move(*waiting);
    }
  }
  ConReader(const ConReader &) = delete;
  ConReader &operator=(const ConReader &) = delete;
  ~ConReader() {
    if (file_.passed > 0.0) {
      Waiting::give(std::move(sources_), std::move(file_));
    }
  }

  // Returns false at the end of the file and throws like takeConFrame.
  bool read(int frameNo, molSys::PointCloud<molSys::Point<double>, double> &yCloud) {
    const auto index = static_cast<std::size_t>(frameNo - 1);
    if (opened()) {
      if (index >= file_.frames->size()) {
        return false;
      }
      const std::optional<readcon::ConFrame> frame = placed(index);
      if (frame && cloudFromHandle(frame->get_handle(), frameNo, yCloud)) {
        return true;
      }
      // An iterator reads the frame once more, because it names the line.
    }
    std::optional<readcon::ConFrameIterator> frames;
    const bool found = takeConFrame(frames, filename_, index, frameNo, yCloud);
    // About 256 bytes for the header of a frame and 64 for each atom.
    file_.passed += found ? static_cast<double>(index) * (256.0 + 64.0 * yCloud.nop) : size_;
    return found;
  }

private:
  using Waiting = seams::files::Kept<ConFile>;

  // A readcon with a pool of threads would wait for them in a forked child, which
  // has none, and an unpacked text would stay in memory.
  bool opened() {
    if (sources_ && !file_.frames && !file_.refused && file_.passed >= size_) {
      file_.refused = readcon::rkr_has_parallel_support() != 0 || seams::files::packed(filename_);
      try {
        if (!file_.refused) {
          file_.frames.emplace(filename_, false); // writes no index beside the file
        }
      } catch (const std::exception &) {
        // One frame is damaged. An iterator still gives those before it.
        file_.refused = true;
      }
    }
    return file_.frames.has_value();
  }

  std::optional<readcon::ConFrame> placed(std::size_t index) const {
    try {
      return file_.frames->at(index);
    } catch (const std::exception &) {
      return std::nullopt;
    }
  }

  const std::string &filename_;
  std::optional<std::vector<seams::files::Source>> sources_;
  const double size_;
  ConFile file_;
};

#ifdef SEAMS_HAS_READCON_DB
// shards.json is the manifest readcon-db's campaign commands write
// (shard-init, drain, join). The C ABI opens one LMDB env, so a root
// is fanned out by that layout instead of a second parser.
uint32_t campaignShardCount(const std::filesystem::path &manifest) {
  std::ifstream in(manifest);
  if (!in) {
    return 0;
  }
  std::string text((std::istreambuf_iterator<char>(in)),
                   std::istreambuf_iterator<char>());
  const auto key = text.find("\"n_shards\"");
  if (key == std::string::npos) {
    return 0;
  }
  const auto colon = text.find(':', key);
  if (colon == std::string::npos) {
    return 0;
  }
  const unsigned long n = std::strtoul(text.c_str() + colon + 1, nullptr, 10);
  if (n == 0 || n > 4096) {
    return 0;
  }
  return static_cast<uint32_t>(n);
}

std::string campaignDest(const std::string &corpus, std::uint64_t trajId) {
  const auto manifest = std::filesystem::path(corpus) / "shards.json";
  const uint32_t n = campaignShardCount(manifest);
  if (n == 0) {
    return corpus;
  }
  char name[32];
  std::snprintf(name, sizeof name, "shard_%04u",
                static_cast<unsigned>(trajId % n));
  return (std::filesystem::path(corpus) / name).string();
}

std::vector<std::string> campaignEnvs(const std::string &corpus) {
  const auto manifest = std::filesystem::path(corpus) / "shards.json";
  const uint32_t n = campaignShardCount(manifest);
  std::vector<std::string> roots;
  if (n == 0) {
    roots.push_back(corpus);
    return roots;
  }
  for (uint32_t i = 0; i < n; i++) {
    char name[32];
    std::snprintf(name, sizeof name, "shard_%04u", i);
    const auto dir = std::filesystem::path(corpus) / name;
    if (std::filesystem::is_regular_file(dir / "data.mdb")) {
      roots.push_back(dir.string());
    }
  }
  return roots;
}
#endif

} // namespace

bool sinp::loadConFrame(const std::string &filename, int frameNo,
                        molSys::PointCloud<molSys::Point<double>, double> &yCloud) {
  yCloud = molSys::clearPointCloud(yCloud);
  if (frameNo < 1) {
    return false;
  }
  return ConReader(filename).read(frameNo, yCloud);
}

int sinp::nConFrames(const std::string &filename) {
  int frames = 0;
  try {
    readcon::ConFrameIterator cursor(filename);
    while (cursor.forward()) {
      frames += 1;
    }
    std::string why = "the file has no frames";
    bool damaged = frames == 0;
    if (!readconEnded()) {
      why = readconReason();
      // The end of the file cuts off a frame that is still being written, and
      // blank lines can stand behind the last one. A parse takes both for the
      // end. When it finds anything else, the frame that failed is damaged.
      damaged = damaged || cursor.nth(0).has_value() || !readconEnded();
    }
    if (damaged) {
      throw std::runtime_error(why);
    }
  } catch (const std::bad_alloc &) {
    throw;
  } catch (const std::exception &e) {
    throw std::runtime_error(unreadFrame(frames + 1, filename, e.what()));
  }
  return frames;
}

molSys::PointCloud<molSys::Point<double>, double>
sinp::readCon(std::string filename, int targetFrame,
              molSys::PointCloud<molSys::Point<double>, double> &yCloud) {
  try {
    if (!loadConFrame(filename, targetFrame, yCloud) && targetFrame > 0) {
      std::cerr << "Frame " << targetFrame << " not found in " << filename << "\n";
    }
  } catch (const std::runtime_error &e) {
    std::cerr << e.what() << "\n";
  }
  return yCloud;
}

void sinp::forEachConFrame(
    const std::string &filename, int first, int last,
    const std::function<void(
        int, molSys::PointCloud<molSys::Point<double>, double> &)> &fn) {
  const int begin = std::max(first, 1);
  std::optional<readcon::ConFrameIterator> frames;
  // The try block holds the reader alone, so an exception of fn goes to the
  // caller and is not taken for an unreadable file.
  const auto take = [&](int at, molSys::PointCloud<molSys::Point<double>, double> &cloud) {
    try {
      // The iterator moves past the frames it skips and the one it gives.
      const std::size_t skip = at == begin ? static_cast<std::size_t>(begin - 1) : 0;
      return takeConFrame(frames, filename, skip, at, cloud);
    } catch (const std::runtime_error &e) {
      if (at > begin) {
        throw;
      }
      std::cerr << e.what() << "\n";
      return false;
    }
  };
  int at = begin;
  for (; last <= 0 || at <= last; ++at) {
    molSys::PointCloud<molSys::Point<double>, double> cloud;
    if (!take(at, cloud)) {
      break;
    }
    fn(at, cloud);
  }
  if (at == begin) {
    molSys::PointCloud<molSys::Point<double>, double> empty;
    fn(begin, empty);
  }
}

#ifdef SEAMS_HAS_READCON_DB
int sinp::ingestConCorpus(const std::string &corpus, std::uint64_t trajId,
                          const std::string &conPath) {
  const std::string dest = campaignDest(corpus, trajId);
  std::error_code ec;
  std::filesystem::create_directories(dest, ec);
  if (ec) {
    std::cerr << "Cannot create corpus " << dest << ": " << ec.message()
              << "\n";
    return -1;
  }
  size_t id = 0;
  if (rkrdb_open(dest.c_str(), &id) != RKRDB_OK) {
    std::cerr << "Cannot open corpus " << dest << "\n";
    return -1;
  }
  uint32_t nframes = 0;
  const int st =
      rkrdb_append_trajectory(id, trajId, conPath.c_str(), &nframes);
  rkrdb_close(id);
  if (st != RKRDB_OK) {
    std::cerr << "Cannot ingest " << conPath << " into " << dest << "\n";
    return -1;
  }
  return static_cast<int>(nframes);
}

molSys::PointCloud<molSys::Point<double>, double> sinp::readConCorpus(
    const std::string &corpus, const std::string &symbol,
    const std::string &formula, int targetFrame,
    molSys::PointCloud<molSys::Point<double>, double> &yCloud) {
  yCloud = molSys::clearPointCloud(yCloud);
  if (targetFrame < 1) {
    return yCloud;
  }
  struct Hit {
    std::string root;
    std::uint64_t traj = 0;
    std::uint32_t frame = 0;
  };
  std::vector<Hit> hits;
  const char *sym = symbol.empty() ? nullptr : symbol.c_str();
  const char *form = formula.empty() ? nullptr : formula.c_str();
  for (const std::string &root : campaignEnvs(corpus)) {
    size_t id = 0;
    if (rkrdb_open_readonly(root.c_str(), &id) != RKRDB_OK) {
      continue;
    }
    const int st = rkrdb_select_campaign(
        id, -1, sym, 0, UINT32_MAX, form, 0.0, 0.0, 0, 0.0, 0.0, 0, nullptr,
        0, 0, 0, 0);
    if (st == RKRDB_OK) {
      const int n = rkrdb_result_count(id);
      for (int i = 0; i < n; i++) {
        Hit hit;
        hit.root = root;
        if (rkrdb_result_key(id, static_cast<size_t>(i), &hit.traj,
                             &hit.frame) == RKRDB_OK) {
          hits.push_back(hit);
        }
      }
    }
    rkrdb_close(id);
  }
  std::sort(hits.begin(), hits.end(), [](const Hit &a, const Hit &b) {
    if (a.traj != b.traj) {
      return a.traj < b.traj;
    }
    return a.frame < b.frame;
  });
  if (targetFrame > static_cast<int>(hits.size())) {
    std::cerr << "Frame " << targetFrame << " not found in corpus " << corpus
              << " (" << hits.size() << " hits).\n";
    return yCloud;
  }
  const Hit &hit = hits[static_cast<std::size_t>(targetFrame - 1)];
  size_t id = 0;
  if (rkrdb_open_readonly(hit.root.c_str(), &id) != RKRDB_OK) {
    std::cerr << "Cannot reopen corpus " << hit.root << "\n";
    return yCloud;
  }
  std::string text(1u << 20, '\0');
  int n = rkrdb_get_frame_text(id, hit.traj, hit.frame, text.data(),
                               text.size());
  if (n == RKRDB_ERR) {
    text.assign(8u << 20, '\0');
    n = rkrdb_get_frame_text(id, hit.traj, hit.frame, text.data(), text.size());
  }
  rkrdb_close(id);
  if (n < 0) {
    std::cerr << "Cannot read frame text from " << hit.root << "\n";
    return yCloud;
  }
  text.resize(static_cast<std::size_t>(n));
  readcon::CConFrameIterator *frames =
      readcon::read_con_string_iterator(text.c_str());
  if (frames == nullptr) {
    std::cerr << "readcon-core rejected the corpus blob\n";
    return yCloud;
  }
  readcon::RKRConFrame *handle = readcon::con_frame_iterator_next(frames);
  if (handle == nullptr || !cloudFromHandle(handle, targetFrame, yCloud)) {
    std::cerr << "Cannot decode corpus frame " << targetFrame << "\n";
    yCloud = molSys::clearPointCloud(yCloud);
  }
  if (handle != nullptr) {
    readcon::free_rkr_frame(handle);
  }
  readcon::free_con_frame_iterator(frames);
  return yCloud;
}
#endif // SEAMS_HAS_READCON_DB
#endif // SEAMS_HAS_READCON
