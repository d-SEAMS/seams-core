#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include <bop.hpp>
#include <chill_plus_scheme.hpp>
#include <domain.hpp>
#include <franzblau.hpp>
#include <mol_sys.hpp>
#include <neighbours.hpp>
#include <team_run.hpp>
#include <thread_team.hpp>

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <cstdlib>
#include <string>
#include <thread>
#include <vector>

#ifdef SEAMS_HAS_OPENMP
#include <omp.h>
#endif
#ifdef __linux__
#include <sched.h>
#endif

#if defined(SEAMS_HAS_OPENMP) && defined(__linux__)
// First in the file: TeamWidth would bind a narrowed team once per process.
// teamFor keeps the width the caller asked for, so a small frame still
// gets eight threads and the caller's cpu mask is never rebound.
TEST_CASE("a team on a small frame keeps the requested width and the caller's cpus", "[thread]") {
  cpu_set_t before;
  REQUIRE(sched_getaffinity(0, sizeof(before), &before) == 0);
  const int saved = omp_get_max_threads();
  omp_set_num_threads(8);
  {
    const seams::TeamWidth team(4096);
    REQUIRE(omp_get_max_threads() == 8);
  }
  REQUIRE(omp_get_max_threads() == 8);
  omp_set_num_threads(saved);
  cpu_set_t after;
  REQUIRE(sched_getaffinity(0, sizeof(after), &after) == 0);
  REQUIRE(CPU_EQUAL(&before, &after));
}
#endif

namespace {

molSys::PointCloud<molSys::Point<double>, double> jitteredIce(int cells) {
  molSys::PointCloud<molSys::Point<double>, double> cloud;
  const double bond = 2.75;
  const double lattice = 4.0 * bond / std::sqrt(3.0);
  const double side = cells * lattice;
  const double basis[8][3] = {{0, 0, 0},       {0.5, 0.5, 0},   {0.5, 0, 0.5},
                              {0, 0.5, 0.5},   {0.25, 0.25, 0.25}, {0.75, 0.75, 0.25},
                              {0.75, 0.25, 0.75}, {0.25, 0.75, 0.75}};
  unsigned s = 1;
  int id = 1;
  for (int i = 0; i < cells; i++) {
    for (int j = 0; j < cells; j++) {
      for (int k = 0; k < cells; k++) {
        for (const auto &b : basis) {
          molSys::Point<double> p;
          p.type = 1;
          p.atomID = id;
          p.molID = id;
          const double xyz[3] = {i + b[0], j + b[1], k + b[2]};
          double *out[3] = {&p.x, &p.y, &p.z};
          for (int c = 0; c < 3; c++) {
            s = s * 1664525u + 1013904223u;
            const double jitter = (static_cast<int>(s % 1000) / 1000.0 - 0.5) * 0.3;
            *out[c] = std::fmod((xyz[c] * lattice + jitter), side);
            if (*out[c] < 0.0) {
              *out[c] += side;
            }
          }
          cloud.pts.push_back(p);
          cloud.idIndexMap[id] = id - 1;
          id++;
        }
      }
    }
  }
  cloud.nop = static_cast<int>(cloud.pts.size());
  cloud.currentFrame = 1;
  cloud.box = {side, side, side};
  cloud.boxLow = {0.0, 0.0, 0.0};
  return cloud;
}

struct Snapshot {
  std::vector<std::vector<int>> neighbours;
  std::vector<int> published;
  std::vector<int> ovito;
  std::vector<double> q6;
  std::vector<double> q6bar;
  std::vector<int> rings;
  std::vector<std::vector<int>> ringList;
};

std::vector<std::vector<int>> rowsByIndex(
    const molSys::PointCloud<molSys::Point<double>, double> &cloud,
    const std::vector<std::vector<int>> &byId) {
  std::vector<std::vector<int>> rows(static_cast<std::size_t>(cloud.nop));
  for (int i = 0; i < cloud.nop; i++) {
    rows[static_cast<std::size_t>(i)].push_back(i);
    if (static_cast<int>(byId.size()) <= i) {
      continue;
    }
    for (std::size_t k = 1; k < byId[static_cast<std::size_t>(i)].size(); k++) {
      const auto it = cloud.idIndexMap.find(byId[static_cast<std::size_t>(i)][k]);
      if (it != cloud.idIndexMap.end()) {
        rows[static_cast<std::size_t>(i)].push_back(it->second);
      }
    }
  }
  return rows;
}

std::vector<int> census(const std::vector<std::vector<int>> &rings) {
  std::vector<int> counts(7, 0);
  for (const auto &ring : rings) {
    if (ring.size() < counts.size()) {
      counts[ring.size()]++;
    }
  }
  return counts;
}

Snapshot runOnce(const molSys::PointCloud<molSys::Point<double>, double> &base, int threads) {
#ifdef SEAMS_HAS_OPENMP
  omp_set_dynamic(0);
  omp_set_num_threads(threads);
#else
  (void)threads;
#endif
  auto cloud = base;
  const auto nList = nneigh::neighListO(3.5, cloud, 1);
  Snapshot snap;
  snap.neighbours = nList;
  snap.published.resize(static_cast<std::size_t>(cloud.nop));
  snap.ovito.resize(static_cast<std::size_t>(cloud.nop));
  {
    auto labeled = cloud;
    chill::applyChillPlus(labeled, nList, chill::ChillPlusRule::Published);
    for (int i = 0; i < cloud.nop; i++) {
      snap.published[static_cast<std::size_t>(i)] =
          static_cast<int>(labeled.pts[static_cast<std::size_t>(i)].iceType);
    }
  }
  {
    auto labeled = cloud;
    chill::applyChillPlus(labeled, nList, chill::ChillPlusRule::Ovito);
    for (int i = 0; i < cloud.nop; i++) {
      snap.ovito[static_cast<std::size_t>(i)] =
          static_cast<int>(labeled.pts[static_cast<std::size_t>(i)].iceType);
    }
  }
  const auto q = chill::steinhardtQl(cloud, nList, 6);
  snap.q6 = q.ql;
  snap.q6bar = q.qlBar;
  snap.ringList = primitive::ringNetwork(rowsByIndex(cloud, nList), 6);
  snap.rings = census(snap.ringList);
  return snap;
}

thread_local bool inFirstRegion = false;

} // namespace

#ifdef SEAMS_HAS_OPENMP
// GNU's runtime ends the workers that a region has no use for. The next region
// starts others with the cpu mask of the caller, which is a single cpu in a
// call that places its team.
TEST_CASE("a stage with fewer chunks than threads keeps every worker", "[thread]") {
  const int saved = omp_get_max_threads();
  const int dynamic = omp_get_dynamic();
  omp_set_dynamic(0);
  omp_set_num_threads(4);
  int team = 0;
#pragma omp parallel reduction(+ : team)
  {
    inFirstRegion = true;
    ++team;
  }
  std::atomic<int> chunks{0};
  auto count = [&](std::size_t, std::size_t, int) { ++chunks; };
  seams::team::detail::Call<decltype(count)> call;
  call.fn = &count;
  // Not through run(), which leaves a busy machine to linkcell's pool.
  seams::team::detail::ompRun({1, 2, 3}, call);
  int kept = 0;
#pragma omp parallel reduction(+ : kept)
  {
    kept += inFirstRegion ? 1 : 0;
    inFirstRegion = false;
  }
  omp_set_num_threads(saved);
  omp_set_dynamic(dynamic);
  CHECK(chunks.load() == 6);
  CHECK(kept == team);
}

// A caller that waits for a worker far longer than it has worked has found two of
// its threads on one cpu. When these waits cost more than half the time of the runs,
// the next ones leave the OpenMP team alone for a while. A long stage that the whole
// team works on is no such wait, and a single time slice is no reason.
TEST_CASE("long waits for the team send the next runs to the pool", "[thread]") {
  const char *fair = std::getenv("SEAMS_FAIR_WIDTH");
  const bool looks = fair == nullptr || std::string(fair) != "0";
  const int saved = omp_get_max_threads();
  const int dynamic = omp_get_dynamic();
  omp_set_dynamic(0);
  omp_set_num_threads(2);
  const auto runFor = [](int first, int second) {
    auto sleep = [&](std::size_t, std::size_t chunk, int) {
      std::this_thread::sleep_for(std::chrono::milliseconds(chunk == 0 ? first : second));
    };
    seams::team::detail::Call<decltype(sleep)> call;
    call.fn = &sleep;
    // Not through run(), which goes to the pool after a stall of another test.
    seams::team::detail::ompRun({2}, call);
  };
  // Beside other tests a worker can start so late that the caller has stalled. One
  // run without that is enough, after the pause of any stall before it.
  const auto deadline = std::chrono::steady_clock::now() + std::chrono::seconds(20);
  const auto left = [&] { return std::chrono::steady_clock::now() < deadline; };
  bool together = true;
  while (together && left()) {
    while (seams::stalled() && left()) {
      std::this_thread::sleep_for(std::chrono::milliseconds(20));
    }
    runFor(30, 30);
    runFor(0, 3);
    together = seams::stalled();
  }
  runFor(0, 100);
  const bool apart = seams::stalled();
  const bool pooled = seams::team::pooled();
  omp_set_num_threads(saved);
  omp_set_dynamic(dynamic);
  CHECK_FALSE(together);
  CHECK(apart == looks);
  CHECK(pooled == looks);
}
#endif

TEST_CASE("one, two and four threads match the serial CHILL+, q6 and rings",
          "[thread]") {
  // Above the threaded cell-list threshold, so two and four threads take
  // that walk and must still match the one-thread linkcell rows.
  const auto base = jitteredIce(8);
  const Snapshot serial = runOnce(base, 1);
  REQUIRE(lc_num_threads() == 1);
  for (const int threads : {2, 4}) {
    const Snapshot got = runOnce(base, threads);
#ifdef SEAMS_HAS_OPENMP
    REQUIRE(lc_num_threads() == threads);
#else
    // runOnce cannot widen a build without OpenMP, which runs on one thread.
    REQUIRE(lc_num_threads() == 1);
#endif
    REQUIRE(got.neighbours == serial.neighbours);
    REQUIRE(got.published == serial.published);
    REQUIRE(got.ovito == serial.ovito);
    REQUIRE(got.rings == serial.rings);
    REQUIRE(got.ringList == serial.ringList);
    REQUIRE(got.q6.size() == serial.q6.size());
    for (std::size_t i = 0; i < serial.q6.size(); i++) {
      REQUIRE_THAT(got.q6[i], Catch::Matchers::WithinAbs(serial.q6[i], 1e-15));
      REQUIRE_THAT(got.q6bar[i], Catch::Matchers::WithinAbs(serial.q6bar[i], 1e-15));
    }
  }
}

TEST_CASE("one, two and four ranks list the same rings as one rank", "[thread]") {
  const auto base = jitteredIce(8);
  const auto whole = nneigh::getNewNeighbourListByIndex(base, 3.5);
  const auto serial = primitive::ringNetwork(whole, 6);
  for (const int nRanks : {1, 2, 4, 8}) {
    std::vector<std::vector<int>> joined;
    for (int rank = 0; rank < nRanks; rank++) {
      const auto share = seams::domain::decompose(base, rank, nRanks, 3.5 * 4);
      const auto nbrs = seams::domain::haloRanks(share);
      for (const int other : nbrs) {
        REQUIRE(other != rank);
        REQUIRE(other >= 0);
        REQUIRE(other < nRanks);
      }
      const auto mine = seams::domain::rings(base, 3.5, 6, rank, nRanks);
      joined.insert(joined.end(), mine.begin(), mine.end());
    }
    std::stable_sort(joined.begin(), joined.end(),
                     [](const auto &a, const auto &b) { return a[0] < b[0]; });
    auto expect = serial;
    std::stable_sort(expect.begin(), expect.end(),
                     [](const auto &a, const auto &b) { return a[0] < b[0]; });
    REQUIRE(joined == expect);
  }
}

TEST_CASE("spatial ranks match the serial neighbour list, CHILL+ labels and q6",
          "[thread]") {
  const auto base = jitteredIce(8);
  const double cutoff = 3.5;
  const auto serialRows = nneigh::neighListO(cutoff, base, 1);
  auto serialCloud = base;
  chill::applyChillPlus(serialCloud, serialRows, chill::ChillPlusRule::Published);
  auto serialOvito = base;
  chill::applyChillPlus(serialOvito, serialRows, chill::ChillPlusRule::Ovito);
  const auto serialQ = chill::steinhardtQl(base, serialRows, 6);
  for (const int nRanks : {1, 2, 4, 8}) {
    for (const double halo : {cutoff, 2.0 * cutoff}) {
      for (int rank = 0; rank < nRanks; rank++) {
        const auto share = seams::domain::decompose(base, rank, nRanks, halo);
        const auto local = seams::domain::subCloud(base, share.local);
        const auto rows = nneigh::neighListO(cutoff, local, 1);
        std::vector<std::vector<int>> window;
        const bool blocked =
            nneigh::blockWindowRows(local, cutoff, &share.owned, window);
        if (nRanks > 1) {
          REQUIRE(blocked);
        }
        for (std::size_t k = 0; k < share.local.size(); k++) {
          if (!share.owned[k]) {
            continue;
          }
          const int frame = share.local[k];
          if (halo == cutoff) {
            REQUIRE(rows[k] == serialRows[static_cast<std::size_t>(frame)]);
            if (blocked) {
              REQUIRE(window[k] == serialRows[static_cast<std::size_t>(frame)]);
            }
          }
        }
        // q and c_ij at a neighbour need that neighbour's shell, one
        // cutoff further out. One cutoff is not enough; two is.
        if (halo != 2.0 * cutoff) {
          continue;
        }
        auto published = local;
        chill::applyChillPlus(published, rows, chill::ChillPlusRule::Published);
        auto ovito = local;
        chill::applyChillPlus(ovito, rows, chill::ChillPlusRule::Ovito);
        const auto q = chill::steinhardtQl(local, rows, 6);
        for (std::size_t k = 0; k < share.local.size(); k++) {
          if (!share.owned[k]) {
            continue;
          }
          const int frame = share.local[k];
          REQUIRE(published.pts[k].iceType ==
                  serialCloud.pts[static_cast<std::size_t>(frame)].iceType);
          REQUIRE(ovito.pts[k].iceType ==
                  serialOvito.pts[static_cast<std::size_t>(frame)].iceType);
          REQUIRE_THAT(q.ql[k], Catch::Matchers::WithinAbs(
                                    serialQ.ql[static_cast<std::size_t>(frame)], 1e-15));
          REQUIRE_THAT(q.qlBar[k],
                       Catch::Matchers::WithinAbs(
                           serialQ.qlBar[static_cast<std::size_t>(frame)], 1e-15));
        }
      }
    }
  }
}
