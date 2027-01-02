// Copyright (c) d-SEAMS developers
// Readers that wait for the next read of their files (kept_files.hpp), shown
// with readers that hold a number in place of an open file.
#include "fresh_temp.hpp"
#include "settled_files.hpp"
#include <catch2/catch_test_macros.hpp>

#include <kept_files.hpp>

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cstddef>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <functional>
#include <memory>
#include <optional>
#include <string>
#include <thread>
#include <utility>
#include <vector>

#include <sys/stat.h>
#include <sys/wait.h>
#include <unistd.h>

namespace {

namespace fs = std::filesystem;
using dseams_test::settledFiles;
using seams::files::Kept;
using seams::files::Source;

// The readers of one type wait together, so every case has a type of its own.
// Its numbers stand in closed() in the order in which they closed.
template <int Case> struct NoteClose {
  void operator()(int *reader) const {
    closed().push_back(*reader);
    delete reader;
  }
  static std::vector<int> &closed() {
    static std::vector<int> all;
    return all;
  }
};
template <int Case> using Reader = std::unique_ptr<int, NoteClose<Case>>;
template <int Case> Reader<Case> reader(int number) { return Reader<Case>(new int(number)); }

std::string file(const fs::path &path, const std::string &text) {
  std::ofstream(path, std::ios::binary) << text;
  return path.string();
}

// The number of the reader that waits for these files, or 0. It waits on
// afterwards.
template <int Case> int waiting(const std::vector<Source> &sources) {
  auto found = Kept<Reader<Case>>::take(sources);
  if (!found) {
    return 0;
  }
  const int number = **found;
  Kept<Reader<Case>>::give(sources, std::move(*found));
  return number;
}

} // namespace

TEST_CASE("a reader waits for the next read of its files", "[kept_files]") {
  using Readers = Kept<Reader<1>>;
  const auto &closed = NoteClose<1>::closed();
  const auto dir = dseams_test::freshDir();
  const auto one = settledFiles({file(dir / "one", "1")});
  const auto two = settledFiles({file(dir / "two", "2")});
  REQUIRE_FALSE(Readers::take(one).has_value());

  Readers::give(one, reader<1>(7));
  CHECK_FALSE(Readers::take(two).has_value());
  auto found = Readers::take(settledFiles({(dir / "one").string()}));
  REQUIRE(found.has_value());
  CHECK(**found == 7);
  // One caller has it at a time.
  CHECK_FALSE(Readers::take(one).has_value());

  // Of two readers the one that came back last is found first.
  Readers::give(one, std::move(*found));
  Readers::give(one, reader<1>(8));
  const auto later = Readers::take(one);
  const auto earlier = Readers::take(one);
  REQUIRE(later.has_value());
  REQUIRE(earlier.has_value());
  CHECK(**later == 8);
  CHECK(**earlier == 7);
  CHECK_FALSE(Readers::take(one).has_value());
  CHECK(closed.empty());
  fs::remove_all(dir);
}

TEST_CASE("a reader of two files is found by both", "[kept_files]") {
  const auto dir = dseams_test::freshDir();
  const auto steps = file(dir / "steps", "1");
  const auto names = file(dir / "names", "2");
  const auto both = settledFiles({steps, names});
  Kept<Reader<2>>::give(both, reader<2>(7));
  CHECK(waiting<2>(settledFiles({steps})) == 0);
  CHECK(waiting<2>(settledFiles({names, steps})) == 0);
  CHECK(waiting<2>(settledFiles({steps, names})) == 7);
  file(names, "3");
  CHECK(waiting<2>(settledFiles({steps, names})) == 0);
  CHECK(NoteClose<2>::closed() == std::vector<int>{7});
  fs::remove_all(dir);
}

TEST_CASE("a changed file closes its reader", "[kept_files]") {
  const auto dir = dseams_test::freshDir();
  const fs::path path = dir / "steps";
  struct Change {
    const char *name;
    std::function<void()> make;
  };
  const std::vector<Change> changes = {
      {"a new text of the same size", [&] { file(path, "2"); }},
      {"a new text under the old time",
       [&] {
         const auto old = fs::last_write_time(path);
         file(path, "3");
         fs::last_write_time(path, old);
       }},
      {"one more line", [&] { std::ofstream(path, std::ios::app) << "4"; }},
      {"another file",
       [&] {
         file(dir / "next", "5");
         fs::rename(dir / "next", path);
       }},
      {"no file", [&] { fs::remove(path); }}};
  const auto &closed = NoteClose<3>::closed();
  file(path, "1");
  const auto other = settledFiles({file(dir / "other", "1")});
  Kept<Reader<3>>::give(other, reader<3>(100));
  int number = 0;
  for (const Change &change : changes) {
    INFO(change.name);
    Kept<Reader<3>>::give(settledFiles({path.string()}), reader<3>(++number));
    REQUIRE(waiting<3>(settledFiles({path.string()})) == number);
    change.make();
    CHECK(closed.size() == static_cast<std::size_t>(number - 1));
    // A search in vain, here for a file nobody read, closes it.
    CHECK(waiting<3>(settledFiles({file(dir / "third", "1")})) == 0);
    REQUIRE(closed.size() == static_cast<std::size_t>(number));
    CHECK(closed.back() == number);
    if (fs::exists(path)) {
      CHECK(waiting<3>(settledFiles({path.string()})) == 0);
    }
  }
  CHECK(waiting<3>(other) == 100);
  fs::remove_all(dir);
}

TEST_CASE("a search without a stamp closes the readers of changed files", "[kept_files]") {
  using Readers = Kept<Reader<6>>;
  const auto &closed = NoteClose<6>::closed();
  const auto dir = dseams_test::freshDir();
  const auto steps = file(dir / "steps", "1");
  const auto other = settledFiles({file(dir / "other", "1")});
  Readers::give(other, reader<6>(1));
  Readers::give(settledFiles({steps}), reader<6>(2));
  CHECK_FALSE(Readers::take(std::nullopt).has_value());
  CHECK(closed.empty());
  fs::remove(steps);
  // The next read of the lost file asks for this.
  const auto lost = seams::files::settled({steps});
  REQUIRE_FALSE(lost.has_value());
  CHECK_FALSE(Readers::take(lost).has_value());
  CHECK(closed == std::vector<int>{2});
  CHECK(waiting<6>(other) == 1);
  // A reader of files without a stamp does not wait.
  Readers::give(lost, reader<6>(3));
  CHECK(closed == std::vector<int>{2, 3});
  CHECK_FALSE(Readers::take(lost).has_value());
  fs::remove_all(dir);
}

TEST_CASE("a stamp counts once the next change would show", "[kept_files]") {
  constexpr std::int64_t kSecond = 1000000000;
  constexpr std::int64_t kWhole = 1700000000 * kSecond;
  seams::files::Stamp at;
  CHECK(seams::files::settledAt(at, 0));
  at.changed = kWhole + 4000000;
  CHECK_FALSE(seams::files::settledAt(at, at.changed + kSecond / 100));
  CHECK(seams::files::settledAt(at, at.changed + 3 * kSecond / 100));
  CHECK_FALSE(seams::files::settledAt(at, at.changed - kSecond));
  at.changed = kWhole;
  CHECK_FALSE(seams::files::settledAt(at, at.changed + 3 * kSecond / 100));
  CHECK_FALSE(seams::files::settledAt(at, at.changed + 2 * kSecond - 1));
  CHECK(seams::files::settledAt(at, at.changed + 2 * kSecond));
}

TEST_CASE("two texts written in a row never share a stamp", "[kept_files]") {
  const auto dir = dseams_test::freshDir();
  const auto path = (dir / "steps").string();
  std::optional<std::vector<Source>> former;
  int equal = 0;
  const auto until = std::chrono::steady_clock::now() + std::chrono::milliseconds(200);
  for (int round = 0; std::chrono::steady_clock::now() < until; ++round) {
    file(path, round % 2 == 0 ? "a" : "b");
    // A reader opened here would wait with this stamp.
    const auto now = seams::files::settled({path});
    equal += now.has_value() && now == former ? 1 : 0;
    former = now;
  }
  CHECK(equal == 0);
  fs::remove_all(dir);
}

TEST_CASE("the reader that has waited longest makes room", "[kept_files]") {
  using Readers = Kept<Reader<4>>;
  const auto &closed = NoteClose<4>::closed();
  const auto dir = dseams_test::freshDir();
  const auto sources = settledFiles({file(dir / "steps", "1")});
  const int most = static_cast<int>(Readers::most());
  REQUIRE(most >= 16);
  REQUIRE(Readers::most() >= std::thread::hardware_concurrency());
  for (int number = 1; number <= most; ++number) {
    Readers::give(sources, reader<4>(number));
  }
  CHECK(closed.empty());
  Readers::give(sources, reader<4>(most + 1));
  Readers::give(sources, reader<4>(most + 2));
  CHECK(closed == std::vector<int>{1, 2});
  for (int number = most + 2; number > 2; --number) {
    const auto found = Readers::take(sources);
    REQUIRE(found.has_value());
    REQUIRE(**found == number);
  }
  CHECK_FALSE(Readers::take(sources).has_value());
  fs::remove_all(dir);
}

TEST_CASE("no reader waits across a fork", "[kept_files]") {
  using Readers = Kept<Reader<5>>;
  const auto &closed = NoteClose<5>::closed();
  const auto dir = dseams_test::freshDir();
  const auto sources = settledFiles({file(dir / "steps", "1")});
  Readers::give(sources, reader<5>(1));
  Readers::give(sources, reader<5>(2));
  // What a process sees that forks or has been forked. The readers were
  // closed before the two parted, in either order, and each keeps readers of
  // its own.
  const std::vector<int> both = {1, 2};
  const auto alone = [&](int own) {
    if (!std::is_permutation(closed.begin(), closed.end(), both.begin(), both.end()) ||
        Readers::take(sources).has_value()) {
      return false;
    }
    Readers::give(sources, reader<5>(own));
    return waiting<5>(sources) == own;
  };
  const pid_t child = ::fork();
  REQUIRE(child >= 0);
  if (child == 0) {
    ::_exit(alone(3) ? 0 : 1);
  }
  CHECK(alone(4));
  int status = 0;
  REQUIRE(::waitpid(child, &status, 0) == child);
  REQUIRE(WIFEXITED(status));
  CHECK(WEXITSTATUS(status) == 0);
  // The child had no part in this one.
  CHECK(waiting<5>(sources) == 4);
  fs::remove_all(dir);
}

namespace {

struct CountClose {
  void operator()(int *reader) const {
    ++closed();
    delete reader;
  }
  static std::atomic<int> &closed() {
    static std::atomic<int> count{0};
    return count;
  }
};

} // namespace

TEST_CASE("a fork beside threads that read leaves both sides free", "[kept_files]") {
  using Readers = Kept<std::unique_ptr<int, CountClose>>;
  const auto dir = dseams_test::freshDir();
  // Of the type that take() asks for, so that a search copies nothing.
  const std::optional<std::vector<Source>> sources = settledFiles({file(dir / "steps", "1")});
  const std::optional<std::vector<Source>> nowhere(std::in_place);
  std::atomic<bool> stop{false};
  std::atomic<int> opened{0};
  const auto read = [&] {
    auto found = Readers::take(sources);
    if (!found) {
      found.emplace(new int(++opened));
    }
    Readers::give(sources, std::move(*found));
  };
  // From here on the shelf has room for a reader, in a child too.
  read();
  std::vector<std::thread> team;
  for (int k = 0; k < 4; ++k) {
    team.emplace_back([&] {
      while (!stop) {
        read();
      }
    });
  }
  int failed = 0;
  for (int k = 0; k < 40 && failed == 0; ++k) {
    // The heap can stay locked in the child by a thread that only the parent
    // has: the address sanitizer of GCC 14 does nothing about it. So the child
    // allocates nothing. Its reader is made here and stands on no file.
    std::unique_ptr<int, CountClose> own(new int(++opened));
    const pid_t child = ::fork();
    if (child == 0) {
      // The lock of the readers is free here, whichever thread held it before.
      // A child that waits for it nevertheless ends by the signal.
      ::alarm(30);
      const bool none = !Readers::take(sources).has_value();
      Readers::give(nowhere, std::move(own));
      const auto found = Readers::take(nowhere);
      ::_exit(none && found.has_value() ? 0 : 1);
    }
    int status = 0;
    failed += child > 0 && ::waitpid(child, &status, 0) == child && WIFEXITED(status) &&
                      WEXITSTATUS(status) == 0
                  ? 0
                  : 1;
  }
  stop = true;
  for (auto &one : team) {
    one.join();
  }
  CHECK(failed == 0);
  // Every reader has closed or waits.
  int left = 0;
  while (Readers::take(sources)) {
    ++left;
  }
  CHECK(left <= 4);
  CHECK(CountClose::closed().load() == opened.load());
  fs::remove_all(dir);
}

TEST_CASE("a packed file is known by its first bytes", "[kept_files]") {
  const auto dir = dseams_test::freshDir();
  const auto packed = [&](const std::string &text) {
    return seams::files::packed(file(dir / "steps", text));
  };
  CHECK(packed("\x1f\x8b\x08 gzip"));
  CHECK(packed("\x1f\x8b"));
  CHECK(packed("BZh91AY&SY bzip2"));
  CHECK(packed("\xfd" "7zXZ xz"));
  CHECK(packed("\x28\xb5\x2f\xfd zstd"));
  // A zstd file can begin with a frame that its readers skip.
  CHECK(packed("\x5a\x2a\x4d\x18 zstd"));
  CHECK_FALSE(packed("Random Number Seed\n"));
  CHECK_FALSE(packed("ITEM: TIMESTEP\n"));
  CHECK_FALSE(packed("\x1f"));
  CHECK_FALSE(packed("BZ"));
  CHECK_FALSE(packed(""));
  CHECK_FALSE(seams::files::packed((dir / "absent").string()));
  fs::remove_all(dir);
}

TEST_CASE("only a regular file has a stamp", "[kept_files]") {
  const auto dir = dseams_test::freshDir();
  const auto pipe = (dir / "pipe").string();
  REQUIRE(::mkfifo(pipe.c_str(), 0600) == 0);
  // An open of a pipe would wait here for a writer.
  CHECK_FALSE(seams::files::settled({pipe}).has_value());
  CHECK_FALSE(seams::files::settled({dir.string()}).has_value());
  CHECK_FALSE(seams::files::settled({(dir / "absent").string()}).has_value());
  const auto steps = file(dir / "steps", "1");
  REQUIRE(settledFiles({steps}).size() == 1);
  CHECK_FALSE(seams::files::settled({steps, pipe}).has_value());
  fs::remove_all(dir);
}
