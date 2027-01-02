// Copyright (c) d-SEAMS developers
// A frame that one thread is done with before a team would be at work stays on
// the calling thread, in the C++ library and in its three C interfaces. From
// the size on that the library names (team_sizes.hpp), the same call has a
// team. Every case is a process of its own, so the threads counted there are
// those the call started. After a stall of the team the searches of linkcell, the
// bond orders, CHILL and CHILL+ keep frames of that size on the calling thread too.
#include "ice_ic.hpp"

#include <bop.hpp>
#include <franzblau.hpp>
#include <neighbours.hpp>
#include <order_parameter.hpp>
#include <radical_cells.hpp>
#include <seams_c_api.h>
#include <team_sizes.hpp>
#include <thread_team.hpp>

#include <seams.h>
// Two former names of the language interface are names of seams.h as well.
#define SEAMS_LANG_DISABLE_DEPRECATED
#include <seams_lang.h>

#include <omp.h>
#include <sys/wait.h>
#include <unistd.h>

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <functional>
#include <iterator>
#include <limits>
#include <map>
#include <memory>
#include <string>
#include <utility>
#include <vector>

namespace {

namespace solo = seams::solo;
using Cloud = molSys::PointCloud<molSys::Point<double>, double>;
using Numbers = std::vector<int>;
using Rows = std::vector<Numbers>;
using seams::product::Mode;
using seams::product::Reduction;

constexpr double kCutoff = 3.5;
constexpr double kSkin = 2.0;

struct Frame {
  Cloud cloud;
  std::vector<double> xyz;
  Numbers types;
  std::array<double, 9> box9{};
  std::size_t size() const { return types.size(); }
  int atoms() const { return cloud.nop; }
};

// The first `atoms` sites of an ice Ic lattice, in the box of the whole
// lattice. The first `searched` of them are type 1, the others type 2.
Frame iceFrame(int atoms, int searched) {
  Frame frame;
  frame.cloud = iceIcSites(atoms);
  for (int i = 0; i < atoms; ++i) {
    auto &point = frame.cloud.pts[static_cast<std::size_t>(i)];
    point.type = i < searched ? 1 : 2;
    frame.types.push_back(point.type);
    frame.xyz.insert(frame.xyz.end(), {point.x, point.y, point.z});
  }
  const std::vector<double> &box = frame.cloud.box;
  frame.box9 = {0.0, 0.0, 0.0, box[0], box[1], box[2], 0.0, 0.0, 0.0};
  return frame;
}

// `count` atoms of type 1 among more sites than any size here.
constexpr int kSites = 8 * 8 * 8 * 8;
Frame mixedFrame(int count) { return iceFrame(kSites, count); }

// `count` atoms of type 1, and as many of two types.
Frame wholeFrame(int count) { return iceFrame(count, count); }
Frame halvesFrame(int count) { return iceFrame(count, count / 2); }

// The second edge leans over by a quarter of the first.
Frame tiltedFrame(int count) {
  Frame frame = wholeFrame(count);
  std::array<double, 9> &box = frame.box9;
  box[6] = box[3] / 4.0;
  nneigh::setBoxFromLammpsEdges(frame.cloud, 0.0, 0.0, 0.0, box[3], box[4], box[5], box[6],
                                0.0, 0.0);
  return frame;
}

// The atoms of a call for type 1, and of a call for every atom.
constexpr std::array<int, 1> kOne = {1};
solo::Atoms ones(const Frame &frame) { return {frame.cloud, kOne}; }
solo::Atoms all(const Frame &frame) { return {frame.cloud}; }

// Bonds within the cutoff between atoms of type 1. Rows have the atom first,
// the CSR has its neighbours alone.
struct Graph {
  Rows ids;
  Rows rows;
  Numbers offsets = {0};
  Numbers cols;
};

Graph graphOf(const Frame &frame) {
  Graph graph;
  graph.ids = nneigh::neighListO(kCutoff, frame.cloud, 1);
  graph.rows = nneigh::neighbourListByIndex(frame.cloud, graph.ids);
  for (const Numbers &row : graph.rows) {
    if (!row.empty()) {
      graph.cols.insert(graph.cols.end(), row.begin() + 1, row.end());
    }
    graph.offsets.push_back(static_cast<int>(graph.cols.size()));
  }
  return graph;
}

// What shows that a call has done its work. Atoms at the cut may have no
// neighbour, no positive order parameter and another label.
bool some(const std::vector<double> &values) {
  return std::any_of(values.begin(), values.end(), [](double value) { return value > 0.0; });
}
bool bonded(const Rows &rows) {
  return std::any_of(rows.begin(), rows.end(), [](const Numbers &row) { return row.size() > 1; });
}
bool cubic(const Numbers &labels) {
  return std::find(labels.begin(), labels.end(), SEAMS_LABEL_CUBIC) != labels.end();
}
Numbers unlabelled(std::size_t n) { return Numbers(n, SEAMS_LABEL_UNCLASSIFIED); }

using Rule = std::function<bool(const Frame &)>;
using Run = std::function<bool()>;

struct Call {
  std::string name;
  // A frame with that many atoms for the call.
  Frame (*make)(int);
  // Whether the library keeps the call for the frame on the calling thread.
  Rule stays;
  // The call. Its input is ready when this returns.
  std::function<Run(Frame)> ready;
  Mode mode = Mode::Fp64;
  Reduction sum = Reduction::Left;
};

Call onFrame(std::string name, Frame (*make)(int), Rule stays,
             std::function<bool(Frame &)> call) {
  return {std::move(name), make, std::move(stays), [act = std::move(call)](Frame frame) -> Run {
            return [act, held = std::move(frame)]() mutable { return act(held); };
          }};
}

Call onGraph(std::string name, Frame (*make)(int), Rule stays,
             std::function<bool(const Cloud &, const Graph &)> call) {
  return {std::move(name), make, std::move(stays), [act = std::move(call)](Frame frame) -> Run {
            return [act, cloud = frame.cloud, graph = graphOf(frame)] {
              return act(cloud, graph);
            };
          }};
}

Call onSystem(std::string name, Frame (*make)(int), Rule stays,
              std::function<bool(seams_system *, std::size_t)> call) {
  return {std::move(name), make, std::move(stays), [act = std::move(call)](Frame frame) -> Run {
            const std::shared_ptr<seams_system> sys(seams_system_create(), seams_system_destroy);
            const bool set = sys && seams_system_set_frame(sys.get(), frame.xyz.data(),
                                                           frame.atoms(), frame.box9.data(),
                                                           frame.types.data(),
                                                           nullptr) == SEAMS_OK;
            return [act, set, sys, n = frame.size()] { return set && act(sys.get(), n); };
          }};
}

Call onLang(std::string name, Frame (*make)(int), Rule stays,
            std::function<bool(seams_frame *, std::size_t)> call) {
  return {std::move(name), make, std::move(stays), [act = std::move(call)](Frame frame) -> Run {
            const std::shared_ptr<seams_frame> held(
                seams_frame_from_arrays(frame.xyz.data(), frame.atoms(), frame.box9.data(),
                                        frame.types.data(), nullptr),
                seams_frame_free);
            return [act, held, n = frame.size()] { return held && act(held.get(), n); };
          }};
}

std::vector<Call> nearestCalls() {
  const Numbers set = {1};
  const Rule four = [](const Frame &f) { return solo::nearest(ones(f), 4); };
  const Rule twelve = [](const Frame &f) { return solo::nearest(ones(f), 12); };
  const auto built = [](const char *graph) {
    return [graph](seams_frame *held, std::size_t) {
      return seams_frame_neighbours(held, kCutoff, 1, graph) == 0 &&
             seams_frame_neighbour_pairs(held) > 0;
    };
  };
  return {
      onFrame("kNearestNeighbourList, one type", mixedFrame, four,
              [](Frame &f) {
                return bonded(nneigh::kNearestNeighbourList(f.cloud, 4, 5.0, 1, true));
              }),
      onFrame("kNearestNeighbourList, one type, 12 neighbours", mixedFrame, twelve,
              [](Frame &f) {
                return bonded(nneigh::kNearestNeighbourList(f.cloud, 12, 5.0, 1, true));
              }),
      onFrame("kNearestNeighbourList, one type, tilted cell", tiltedFrame, four,
              [](Frame &f) {
                return bonded(nneigh::kNearestNeighbourList(f.cloud, 4, 5.0, 1, true));
              }),
      onFrame("kNearestNeighbourList, a set of types", mixedFrame, four,
              [set](Frame &f) {
                return bonded(nneigh::kNearestNeighbourList(f.cloud, 4, 5.0, set, false));
              }),
      onFrame("kNearestNeighbourPair, one type", mixedFrame, four,
              [](Frame &f) {
                return bonded(nneigh::kNearestNeighbourPair(f.cloud, 4, 5.0, 1).second);
              }),
      onFrame("kNearestNeighbourPair, a set of types", mixedFrame, four,
              [set](Frame &f) {
                return bonded(nneigh::kNearestNeighbourPair(f.cloud, 4, 5.0, set).second);
              }),
      onFrame("kNearestPacked", mixedFrame, four,
              [](Frame &f) {
                std::vector<double> xyz;
                Numbers nominated;
                nneigh::kNearestPacked(f.cloud, 4, 5.0, 1, xyz, nominated);
                return nominated.size() == 4 * f.size();
              }),
      onFrame("kNearestCsr", mixedFrame, four,
              [](Frame &f) {
                Graph graph;
                nneigh::kNearestCsr(f.cloud, 4, 5.0, 1, true, graph.offsets, graph.cols);
                return !graph.cols.empty();
              }),
      onFrame("kNearestCsr, the team left running", mixedFrame, four,
              [](Frame &f) {
                Graph graph;
                nneigh::kNearestCsr(f.cloud, 4, 5.0, 1, true, graph.offsets, graph.cols, false);
                return !graph.cols.empty();
              }),
      onFrame("directedKNearestCsr", mixedFrame, four,
              [](Frame &f) {
                Graph graph;
                return nneigh::directedKNearestCsr(f.cloud, 4, 5.0, graph.offsets, graph.cols) &&
                       !graph.cols.empty();
              }),
      onFrame("localWaterOrder", wholeFrame, four,
              [](Frame &f) {
                std::vector<double> order(f.size());
                topoparam::localWaterOrder(f.xyz, f.box9, topoparam::WaterOrder::Tetrahedral,
                                           std::numeric_limits<double>::infinity(), order);
                return some(order);
              }),
      onSystem("seams_neighbours_knn", mixedFrame, four,
               [](seams_system *sys, std::size_t) {
                 seams_neighbours *rows = nullptr;
                 const bool done = seams_neighbours_knn(sys, 4, kCutoff, 1, 1, &rows) == SEAMS_OK;
                 seams_neighbours_destroy(rows);
                 return done;
               }),
      onSystem("seams_neighbours_build, mutual", mixedFrame, four,
               [](seams_system *sys, std::size_t) {
                 seams_neighbours *rows = nullptr;
                 const bool done =
                     seams_neighbours_build(sys, kCutoff, 1, SEAMS_GRAPH_MUTUAL, &rows) == SEAMS_OK;
                 seams_neighbours_destroy(rows);
                 return done;
               }),
      onLang("seams_frame_neighbours, knn", mixedFrame, four, built("knn")),
      onLang("seams_frame_neighbours, knn-union", mixedFrame, four, built("knn-union")),
  };
}

// Lists whose rows come from linkcell.
std::vector<Call> rowCalls() {
  const Rule rowsOfOne = [](const Frame &f) { return solo::cutoffList(ones(f), kCutoff); };
  const Rule rowsOfAll = [](const Frame &f) { return solo::cutoffList(all(f), kCutoff); };
  // Zero names the type of the first atom in seams_lang.h.
  const auto lang = [](int type, bool select) {
    return [type, select](seams_frame *held, std::size_t) {
      return (!select || seams_frame_select(held, 1, nullptr, 0) == 0) &&
             seams_frame_neighbours(held, kCutoff, type, "cutoff") == 0 &&
             seams_frame_neighbour_pairs(held) > 0;
    };
  };
  return {
      onFrame("neighListO", mixedFrame, rowsOfOne,
              [](Frame &f) { return bonded(nneigh::neighListO(kCutoff, f.cloud, 1)); }),
      onFrame("neighListO, tilted cell", tiltedFrame, rowsOfAll,
              [](Frame &f) { return bonded(nneigh::neighListO(kCutoff, f.cloud, 1)); }),
      onFrame("refillNeighListO", mixedFrame, rowsOfOne,
              [](Frame &f) {
                Rows rows;
                return nneigh::refillNeighListO(kCutoff, f.cloud, 1, rows) && bonded(rows);
              }),
      onFrame("refillIndexRows", halvesFrame, rowsOfAll,
              [](Frame &f) {
                Rows rows;
                return nneigh::refillIndexRows(f.cloud, kCutoff, rows) && bonded(rows);
              }),
      onFrame("getNewNeighbourListByIndex", halvesFrame, rowsOfAll,
              [](Frame &f) {
                return bonded(nneigh::getNewNeighbourListByIndex(f.cloud, kCutoff));
              }),
      onFrame("neighListLinkcell", mixedFrame, rowsOfOne,
              [](Frame &f) { return bonded(nneigh::neighListLinkcell(kCutoff, f.cloud, 1)); }),
      onFrame("neighListPair", halvesFrame, rowsOfAll,
              [](Frame &f) { return bonded(nneigh::neighListPair(kCutoff, f.cloud, 1, 2)); }),
      onFrame("halfNeighList", mixedFrame, rowsOfOne,
              [](Frame &f) { return bonded(nneigh::halfNeighList(kCutoff, f.cloud, 1)); }),
      onFrame("SkinNeighborList", mixedFrame,
              [](const Frame &f) { return solo::cutoffList(ones(f), kCutoff + 0.5); },
              [](Frame &f) {
                nneigh::SkinNeighborList list(kCutoff, 0.5, 1, nneigh::BondGraph::Cutoff);
                return bonded(list.update(f.cloud));
              }),
      onFrame("seams_oxygen_cutoff_degree", mixedFrame, rowsOfOne,
              [](Frame &f) {
                Numbers degree(f.size());
                return seams_oxygen_cutoff_degree(f.xyz.data(), f.atoms(), f.box9.data(),
                                                  f.types.data(), nullptr, 1, 0, nullptr, 0,
                                                  kCutoff, degree.data()) == 0 &&
                       *std::max_element(degree.begin(), degree.end()) > 0;
              }),
      onLang("seams_frame_neighbours, cutoff", mixedFrame, rowsOfOne, lang(1, false)),
      onLang("seams_frame_neighbours, cutoff, first type", mixedFrame, rowsOfOne, lang(0, false)),
      onLang("seams_frame_neighbours, cutoff, selected atoms", mixedFrame, rowsOfOne,
             lang(1, true)),
  };
}

// Lists from the walk of the library.
std::vector<Call> csrCalls() {
  const Rule csrOfOne = [](const Frame &f) { return solo::cutoffCsr(ones(f)); };
  const Rule csrOfAll = [](const Frame &f) { return solo::cutoffCsr(all(f)); };
  // The candidates out to the skin are built and then filtered.
  const Rule filtered = [](const Frame &f) {
    Graph wide;
    nneigh::orthoFullCsr(f.cloud, nullptr, kCutoff + kSkin, wide.offsets, wide.cols);
    return solo::cutoffCsr(all(f)) && solo::candidates(wide.cols.size());
  };
  const auto everyAtom = [](Frame &f) {
    Graph graph;
    return nneigh::orthoFullCsr(f.cloud, nullptr, kCutoff, graph.offsets, graph.cols) &&
           !graph.cols.empty();
  };
  const auto flatCsr = [](Frame &f) {
    Numbers offsets(f.size() + 1);
    Numbers cols(16 * f.size());
    int found = 0;
    return seams_cutoff_csr(f.xyz.data(), f.atoms(), f.box9.data(), kCutoff, offsets.data(),
                            cols.data(), static_cast<int>(cols.size()), &found) == 0 &&
           found > 0;
  };
  // Zero names every atom in seams.h.
  const auto handle = [](int type) {
    return [type](seams_system *sys, std::size_t) {
      seams_neighbours *rows = nullptr;
      const bool done =
          seams_neighbours_build(sys, kCutoff, type, SEAMS_GRAPH_CUTOFF, &rows) == SEAMS_OK;
      seams_neighbours_destroy(rows);
      return done;
    };
  };
  return {
      onFrame("orthoFullCsr, every atom", wholeFrame, csrOfAll, everyAtom),
      onFrame("orthoFullCsr, tilted cell", tiltedFrame, csrOfAll, everyAtom),
      onFrame("orthoFullCsr, a part of the atoms", mixedFrame, csrOfOne,
              [](Frame &f) {
                Numbers part;
                for (int i = 0; i < f.atoms(); ++i) {
                  if (f.types[static_cast<std::size_t>(i)] == 1) {
                    part.push_back(i);
                  }
                }
                Graph graph;
                return nneigh::orthoFullCsr(f.cloud, &part, kCutoff, graph.offsets, graph.cols) &&
                       !graph.cols.empty();
              }),
      onFrame("CutoffSkin", wholeFrame, filtered,
              [](Frame &f) {
                nneigh::CutoffSkin list(kCutoff, kSkin);
                return list.update(f.cloud) && !list.cols().empty();
              }),
      onFrame("seams_cutoff_csr", wholeFrame, csrOfAll, flatCsr),
      onFrame("seams_cutoff_csr, tilted cell", tiltedFrame, csrOfAll, flatCsr),
      onFrame("seams_diamond_cna", wholeFrame, csrOfAll,
              [](Frame &f) {
                Numbers kind(f.size(), -1);
                return seams_diamond_cna(f.xyz.data(), f.atoms(), f.box9.data(), kCutoff,
                                         kind.data()) == 0 &&
                       *std::max_element(kind.begin(), kind.end()) > 0;
              }),
      onSystem("seams_neighbours_build, cutoff", mixedFrame, csrOfOne, handle(1)),
      onSystem("seams_neighbours_build, cutoff, every type", halvesFrame, csrOfAll, handle(0)),
  };
}

// q_l of rows that the caller has.
Call onRows(int orderL, Mode mode, Reduction sum) {
  Call call = onGraph("steinhardtQl, l=" + std::to_string(orderL) + " " +
                          seams::product::modeName(mode) + " " +
                          seams::product::reductionName(sum),
                      wholeFrame,
                      [](const Frame &f) { return solo::orderRows(graphOf(f).ids); },
                      [orderL](const Cloud &cloud, const Graph &graph) {
                        return some(chill::steinhardtQl(cloud, graph.ids, orderL).ql);
                      });
  call.mode = mode;
  call.sum = sum;
  return call;
}

std::vector<Call> orderCalls() {
  std::vector<Call> calls;
  for (const Mode mode : {Mode::Fp64, Mode::Dot2, Mode::OzakiI, Mode::OzakiII, Mode::Repro}) {
    for (const int orderL : {3, 4, 6, 8, 12}) {
      calls.push_back(onRows(orderL, mode, Reduction::Left));
    }
  }
  calls.push_back(onRows(3, Mode::Fp64, Reduction::Pairwise));
  // With `local` the call returns q_l alone, no average and no w_l.
  const auto ofOne = [](int orderL, bool local) -> Rule {
    return [=](const Frame &f) { return solo::orderCutoff(ones(f), kCutoff, orderL, local); };
  };
  const auto ofAll = [](int orderL, bool local) -> Rule {
    return [=](const Frame &f) { return solo::orderCutoff(all(f), kCutoff, orderL, local); };
  };
  const Rule nearest = [](const Frame &f) { return solo::orderNearest(ones(f), 4); };
  const Rule withLabels = [](const Frame &f) { return solo::orderChillCutoff(all(f), kCutoff); };
  const auto cutoffQl = [](int orderL, bool average) {
    return [=](Frame &f) {
      return some(chill::steinhardtQlCutoff(f.cloud, kCutoff, orderL, 1, average).ql);
    };
  };
  const auto flatQl = [](int orderL) {
    return [=](Frame &f) {
      std::vector<double> ql(f.size());
      return seams_ql_cutoff(f.xyz.data(), f.atoms(), f.box9.data(), kCutoff, orderL,
                             ql.data()) == 0 &&
             some(ql);
    };
  };
  const auto handleQl = [](int orderL, int graph, bool average) {
    return [=](seams_system *sys, std::size_t n) {
      std::vector<double> ql(n);
      std::vector<double> qlbar(average ? n : 0);
      return seams_ql(sys, kCutoff, 1, orderL, graph, ql.data(), n,
                      average ? qlbar.data() : nullptr, qlbar.size()) == SEAMS_OK &&
             some(ql);
    };
  };
  const auto flatQ4Q6 = [](decltype(seams_q4_q6) *call, bool average) {
    return [=](Frame &f) {
      std::vector<double> q4(f.size());
      std::vector<double> q6(f.size());
      std::vector<double> q4bar(f.size());
      std::vector<double> q6bar(f.size());
      return call(f.xyz.data(), f.atoms(), f.box9.data(), kCutoff, q4.data(), q6.data(),
                  average ? q4bar.data() : nullptr, average ? q6bar.data() : nullptr) == 0 &&
             some(q6);
    };
  };
  const auto langQl = [](const char *graph, bool average) {
    return [=](seams_frame *held, std::size_t n) {
      std::vector<double> ql(n);
      std::vector<double> qlbar(n);
      return seams_frame_steinhardt_graph(held, kCutoff, 1, 6, graph, ql.data(),
                                          average ? qlbar.data() : nullptr) == 0 &&
             some(ql);
    };
  };
  for (const int orderL : {6, 12}) {
    const std::string degree = ", l=" + std::to_string(orderL);
    calls.push_back(onFrame("steinhardtQlCutoff" + degree, mixedFrame, ofOne(orderL, true),
                            cutoffQl(orderL, false)));
    calls.push_back(onFrame("steinhardtQlCutoff, average" + degree, mixedFrame,
                            ofOne(orderL, false), cutoffQl(orderL, true)));
    calls.push_back(onFrame("steinhardtQlCutoff, one type only" + degree, wholeFrame,
                            ofOne(orderL, true), cutoffQl(orderL, false)));
    calls.push_back(
        onFrame("seams_ql_cutoff" + degree, wholeFrame, ofAll(orderL, true), flatQl(orderL)));
    calls.push_back(onFrame("seams_ql_cutoff, tilted cell" + degree, tiltedFrame,
                            ofAll(orderL, true), flatQl(orderL)));
    calls.push_back(onSystem("seams_ql" + degree, mixedFrame, ofOne(orderL, true),
                             handleQl(orderL, SEAMS_GRAPH_CUTOFF, false)));
    calls.push_back(onSystem("seams_ql, average" + degree, wholeFrame, ofOne(orderL, false),
                             handleQl(orderL, SEAMS_GRAPH_CUTOFF, true)));
  }
  const std::vector<Call> others = {
      onFrame("steinhardtQlMutual", mixedFrame, nearest,
              [](Frame &f) {
                return some(chill::steinhardtQlMutual(f.cloud, 4, 5.0, 1, 6).ql);
              }),
      onFrame("localCutoffQ4Q6", wholeFrame, ofAll(6, true),
              [](Frame &f) {
                std::vector<double> q4;
                std::vector<double> q6;
                return chill::localCutoffQ4Q6(f.cloud, kCutoff, 1, q4, q6) && some(q6);
              }),
      onFrame("steinhardtQ4Q6Cutoff", mixedFrame, ofOne(6, false),
              [](Frame &f) {
                chill::SteinhardtQl q4;
                chill::SteinhardtQl q6;
                return chill::steinhardtQ4Q6Cutoff(f.cloud, kCutoff, 1, true, q4, q6) &&
                       some(q6.ql);
              }),
      onFrame("q4q6ChillPlus", wholeFrame, withLabels,
              [](Frame &f) {
                std::vector<double> q4;
                std::vector<double> q6;
                std::vector<double> q4bar;
                std::vector<double> q6bar;
                return chill::q4q6ChillPlus(f.cloud, kCutoff, 1, q4, q6, q4bar, q6bar) &&
                       some(q6);
              }),
      onFrame("seams_q4_q6", wholeFrame, ofAll(6, true), flatQ4Q6(seams_q4_q6, false)),
      onFrame("seams_q4_q6, average", wholeFrame, ofAll(6, false), flatQ4Q6(seams_q4_q6, true)),
      onFrame("seams_q4_q6_lammps, tilted cell", tiltedFrame, ofAll(6, true),
              flatQ4Q6(seams_q4_q6_lammps, false)),
      onSystem("seams_ql, mutual graph", mixedFrame, nearest,
               handleQl(6, SEAMS_GRAPH_MUTUAL, false)),
      onSystem("seams_q6bar", mixedFrame, ofOne(6, false),
               [](seams_system *sys, std::size_t) {
                 double mean = 0.0;
                 return seams_q6bar(sys, kCutoff, 1, 0.36, nullptr, 0, &mean, nullptr, nullptr) ==
                            SEAMS_OK &&
                        mean > 0.0;
               }),
      onSystem("seams_q4q6", mixedFrame, ofOne(6, true),
               [](seams_system *sys, std::size_t n) {
                 std::vector<double> q4(n);
                 std::vector<double> q6(n);
                 return seams_q4q6(sys, kCutoff, 1, q4.data(), q6.data()) == SEAMS_OK && some(q6);
               }),
      onLang("seams_frame_steinhardt_graph, cutoff", wholeFrame, ofOne(6, true),
             langQl("cutoff", false)),
      onLang("seams_frame_steinhardt_graph, cutoff, average", wholeFrame, ofOne(6, false),
             langQl("cutoff", true)),
      onLang("seams_frame_steinhardt_graph, mutual", mixedFrame, nearest, langQl("mutual", true)),
      onLang("seams_frame_wl", mixedFrame, ofOne(6, false),
             [](seams_frame *held, std::size_t n) {
               std::vector<double> wl(n);
               return seams_frame_wl(held, kCutoff, 1, 6, wl.data()) == 0 &&
                      std::any_of(wl.begin(), wl.end(), [](double w) { return w != 0.0; });
             }),
      onLang("seams_frame_q4_q6", mixedFrame, ofOne(6, true),
             [](seams_frame *held, std::size_t n) {
               std::vector<double> q4(n);
               std::vector<double> q6(n);
               return seams_frame_q4_q6(held, kCutoff, 1, q4.data(), q6.data(), nullptr,
                                        nullptr) == 0 &&
                      some(q6);
             }),
      onLang("seams_frame_q4_q6_chill", wholeFrame, withLabels,
             [](seams_frame *held, std::size_t n) {
               std::vector<double> q4(n);
               std::vector<double> q6(n);
               return seams_frame_q4_q6_chill(held, kCutoff, 1, q4.data(), q6.data(), nullptr,
                                              nullptr, nullptr, nullptr) == 0 &&
                      some(q6);
             }),
  };
  calls.insert(calls.end(), others.begin(), others.end());
  return calls;
}

std::vector<Call> chillCalls() {
  const Rule bonds = [](const Frame &f) { return solo::chillCutoff(ones(f)); };
  const Rule nearest = [](const Frame &f) { return solo::nearest(ones(f), 4); };
  const Rule rowsOfOne = [](const Frame &f) { return solo::cutoffList(ones(f), kCutoff); };
  const auto plus = [](int graph, int rule) {
    return [=](seams_system *sys, std::size_t n) {
      Numbers labels = unlabelled(n);
      return seams_chill_plus(sys, kCutoff, 1, graph, rule, labels.data(), nullptr) == SEAMS_OK &&
             cubic(labels);
    };
  };
  const auto first = [](int graph) {
    return [=](seams_system *sys, std::size_t n) {
      Numbers labels = unlabelled(n);
      return seams_chill(sys, kCutoff, 1, graph, SEAMS_CHILL_PUBLISHED, labels.data(), n,
                         nullptr) == SEAMS_OK &&
             cubic(labels);
    };
  };
  const auto flat = [](const char *graph) {
    return [=](Frame &f) {
      Numbers labels = unlabelled(f.size());
      return seams_chill_plus_graph(f.xyz.data(), f.atoms(), f.box9.data(), kCutoff, graph,
                                    labels.data()) == 0 &&
             cubic(labels);
    };
  };
  const auto langPlus = [](const char *graph, const char *rule) {
    return [=](seams_frame *held, std::size_t n) {
      Numbers labels = unlabelled(n);
      Numbers counts(9);
      return seams_frame_chill_plus_rule(held, kCutoff, 1, graph, rule, labels.data(),
                                         counts.data()) == 0 &&
             cubic(labels);
    };
  };
  return {
      onFrame("chillPlusPublishedCutoff", mixedFrame, bonds,
              [](Frame &f) { return chill::chillPlusPublishedCutoff(f.cloud, kCutoff, 1); }),
      onSystem("seams_chill_plus, cutoff", mixedFrame, bonds,
               plus(SEAMS_GRAPH_CUTOFF, SEAMS_CHILL_PUBLISHED)),
      onSystem("seams_chill_plus, cutoff, OVITO's edges", mixedFrame, bonds,
               plus(SEAMS_GRAPH_CUTOFF, SEAMS_CHILL_OVITO)),
      onSystem("seams_chill_plus, mutual", mixedFrame, nearest,
               plus(SEAMS_GRAPH_MUTUAL, SEAMS_CHILL_PUBLISHED)),
      onSystem("seams_chill, cutoff", mixedFrame, bonds, first(SEAMS_GRAPH_CUTOFF)),
      onSystem("seams_chill, mutual", mixedFrame, nearest, first(SEAMS_GRAPH_MUTUAL)),
      onFrame("seams_chill_plus_graph, cutoff", wholeFrame, rowsOfOne, flat("cutoff")),
      onFrame("seams_chill_plus_graph, mutual", wholeFrame, nearest, flat("mutual")),
      onLang("seams_frame_chill_plus, cutoff", mixedFrame, bonds, langPlus("cutoff", nullptr)),
      onLang("seams_frame_chill_plus, cutoff, OVITO's edges", mixedFrame, rowsOfOne,
             langPlus("cutoff", "ovito-chill+")),
      onLang("seams_frame_chill_plus, mutual", mixedFrame, nearest, langPlus("mutual", nullptr)),
      onLang("seams_frame_chill, cutoff", mixedFrame, rowsOfOne,
             [](seams_frame *held, std::size_t n) {
               Numbers labels = unlabelled(n);
               Numbers counts(9);
               return seams_frame_chill(held, kCutoff, 1, "cutoff", labels.data(),
                                        counts.data()) == 0 &&
                      cubic(labels);
             }),
  };
}

std::vector<Call> ringCalls() {
  const Rule graph = [](const Frame &f) { return solo::rings(graphOf(f).offsets); };
  const Rule within = [](const Frame &f) { return solo::ringCutoff(ones(f), kCutoff); };
  const Rule nearest = [](const Frame &f) { return solo::ringNearest(ones(f), 4); };
  const auto found = [](int bonds) {
    return [bonds](seams_system *sys, std::size_t) {
      seams_rings *rings = nullptr;
      const bool done = seams_rings_find(sys, kCutoff, 1, bonds, 6, &rings) == SEAMS_OK &&
                        seams_rings_count(rings) > 0;
      seams_rings_destroy(rings);
      return done;
    };
  };
  const auto lang = [](const char *bonds) {
    return [bonds](seams_frame *held, std::size_t) {
      Numbers counts(7);
      return seams_frame_rings(held, kCutoff, 1, bonds, 6, counts.data(), 7) == 0 &&
             counts[6] > 0;
    };
  };
  const auto langBoth = [](const char *bonds) {
    return [bonds](seams_frame *held, std::size_t n) {
      Numbers labels = unlabelled(n);
      Numbers states(9);
      Numbers counts(7);
      return seams_frame_chill_rings(held, kCutoff, 1, bonds, 6, 0.0, labels.data(),
                                     states.data(), counts.data(), 7, nullptr) == 0 &&
             counts[6] > 0;
    };
  };
  return {
      onGraph("ringNetwork, rows", mixedFrame, graph,
              [](const Cloud &, const Graph &g) {
                return !primitive::ringNetwork(g.rows, 6).empty();
              }),
      onGraph("ringNetwork, CSR", mixedFrame, graph,
              [](const Cloud &, const Graph &g) {
                return !primitive::ringNetwork(g.offsets, g.cols, 6).empty();
              }),
      onGraph("ringSizeCounts", mixedFrame, graph,
              [](const Cloud &, const Graph &g) {
                Numbers counts(7);
                primitive::ringSizeCounts(g.offsets, g.cols, 6, counts.data(), 7);
                return counts[6] > 0;
              }),
      onGraph("seams_rings_from_csr", mixedFrame, graph,
              [](const Cloud &, const Graph &g) {
                seams_rings *rings = nullptr;
                const bool done =
                    seams_rings_from_csr(g.offsets.data(), g.offsets.size(), g.cols.data(),
                                         g.cols.size(), 6, nullptr, &rings) == SEAMS_OK &&
                    seams_rings_count(rings) > 0;
                seams_rings_destroy(rings);
                return done;
              }),
      onFrame("seams_primitive_rings", wholeFrame, within,
              [](Frame &f) {
                Numbers counts(7);
                return seams_primitive_rings(f.xyz.data(), f.atoms(), f.box9.data(), kCutoff, 6,
                                             counts.data(), 7) == 0 &&
                       counts[6] > 0;
              }),
      onSystem("seams_rings_find, cutoff", mixedFrame, within, found(SEAMS_GRAPH_CUTOFF)),
      onSystem("seams_rings_find, mutual", mixedFrame, nearest, found(SEAMS_GRAPH_MUTUAL)),
      onLang("seams_frame_rings, cutoff", mixedFrame, within, lang("cutoff")),
      onLang("seams_frame_rings, mutual", mixedFrame, nearest, lang("mutual")),
      onLang("seams_frame_chill_rings, cutoff", mixedFrame, within, langBoth("cutoff")),
      onLang("seams_frame_chill_rings, mutual", mixedFrame, nearest, langBoth("mutual")),
  };
}

std::vector<Call> cellCalls() {
  const Rule few = [](const Frame &f) { return solo::cells(f.size()); };
  const auto found = [](Frame &f) {
    return some(chill::radicalCells(f.cloud, std::vector<double>(f.size(), 1.4)).volumes);
  };
  return {
      onFrame("radicalCells", wholeFrame, few, found),
      onFrame("radicalCells, tilted cell", tiltedFrame, few, found),
      onSystem("seams_voronoi_find_radical", wholeFrame, few,
               [](seams_system *sys, std::size_t n) {
                 const std::vector<double> radii(n, 1.4);
                 seams_voronoi *cells = nullptr;
                 const bool done =
                     seams_voronoi_find_radical(sys, radii.data(), n, 0.0, &cells) == SEAMS_OK;
                 seams_voronoi_destroy(cells);
                 return done;
               }),
  };
}

// The number that a new process answers, or -1 when it ends without one.
int inProcess(const std::function<int()> &body) {
  std::array<int, 2> ends{};
  if (::pipe(ends.data()) != 0) {
    return -1;
  }
  std::fflush(nullptr);
  const pid_t child = ::fork();
  if (child == 0) {
    const int answer = body();
    std::exit(::write(ends[1], &answer, sizeof answer) == sizeof answer ? 0 : 1);
  }
  ::close(ends[1]);
  int answer = -1;
  const bool got = child > 0 && ::read(ends[0], &answer, sizeof answer) == sizeof answer;
  ::close(ends[0]);
  int status = 0;
  const bool ended = child > 0 && ::waitpid(child, &status, 0) == child && WIFEXITED(status) &&
                     WEXITSTATUS(status) == 0;
  return got && ended ? answer : -1;
}

// The team a call may have. Without placement it has its full width on any
// machine and beside any other process.
struct Team {
  int width;
  bool placed;
  bool stalled = false;
};

// One thread, and the arithmetic of the call. A team that is not placed does not
// look at other processes either, so the sizes are those of an idle machine.
void prepare(const Call &call, const Team &team) {
  if (!team.placed) {
    ::setenv("SEAMS_PIN", "0", 1);
    ::setenv("SEAMS_FAIR_WIDTH", "0", 1);
  }
  omp_set_num_threads(1);
  seams::product::setMode(call.mode);
  seams::product::setReduction(call.sum);
}

// The fewest atoms with which the library gives the call that team, when it keeps
// the frame with one atom less on the calling thread. Zero when it names no such
// size.
int teamFrom(const Call &call, const Team &team) {
  prepare(call, {team.width, false});
  omp_set_num_threads(team.width);
  int few = 8;
  int many = kSites;
  if (!call.stays(call.make(few)) || call.stays(call.make(many))) {
    return 0;
  }
  while (many - few > 1) {
    const int middle = few + (many - few) / 2;
    (call.stays(call.make(middle)) ? few : many) = middle;
  }
  return many;
}

int threads() {
  return static_cast<int>(std::distance(std::filesystem::directory_iterator("/proc/self/task"),
                                        std::filesystem::directory_iterator()));
}

// Whether the call for `count` atoms starts threads just when it should, and
// leaves the caller's team as wide as it was.
bool holds(const Call &call, int count, const Team &team, bool wanted) {
  prepare(call, team);
  const Run run = call.ready(call.make(count));
  omp_set_num_threads(team.width);
  if (team.stalled) {
    seams::noteRun(0.0, 1.0);
  }
  const int before = threads();
  const bool answered = run();
  const int started = threads() - before;
  const int left = omp_get_max_threads();
  if (answered && (started > 0) == wanted && left == team.width) {
    return true;
  }
  std::printf("FAILED: %s, %d atoms, team of %d%s: %s, %d threads started, a team of %d left\n",
              call.name.c_str(), count, team.width, team.placed ? ", placed" : "",
              answered ? "answered" : "no answer", started, left);
  return false;
}

} // namespace

int main() {
  const Team whole{omp_get_num_procs(), true};
  const Team four{4, false};
  std::vector<Call> calls;
  for (const auto &group : {nearestCalls(), rowCalls(), csrCalls(), orderCalls(), chillCalls(),
                            ringCalls(), cellCalls()}) {
    calls.insert(calls.end(), group.begin(), group.end());
  }
  int cases = 0;
  int failed = 0;
  const auto fromFor = [](const Call &call, const Team &team) {
    return inProcess([&] { return teamFrom(call, team); });
  };
  const auto check = [&](const Call &call, int count, const Team &team, bool wanted) {
    ++cases;
    const bool held = inProcess([&] { return holds(call, count, team, wanted) ? 1 : 0; }) == 1;
    failed += held ? 0 : 1;
    return held;
  };
  // The size for a team of four by the name of the call.
  std::map<std::string, int> sizes;
  for (const Call &call : calls) {
    const int from = fromFor(call, four);
    const bool other = whole.width > 1 && whole.width != four.width;
    const int fromWhole = other ? fromFor(call, whole) : from;
    std::printf("%5d atoms, %5d on every cpu: %s\n", from, fromWhole, call.name.c_str());
    if (from <= 0 || fromWhole <= 0 || !sizes.emplace(call.name, from).second) {
      ++failed;
    } else if (!check(call, fromWhole - 1, whole, false) || !check(call, from - 1, four, false) ||
               !check(call, from, four, true)) {
      std::printf("FAILED: %s\n", call.name.c_str());
    }
  }
  for (const auto &group : {nearestCalls(), rowCalls(), orderCalls(), chillCalls()}) {
    for (const Call &call : group) {
      const auto size = sizes.find(call.name);
      if (size == sizes.end() || !check(call, size->second, {four.width, true, true}, false)) {
        std::printf("FAILED after a stall: %s\n", call.name.c_str());
      }
    }
  }
  std::printf("%zu calls, %d cases, %d failed\n", calls.size(), cases, failed);
  return failed == 0 ? 0 : 1;
}
