/* Copyright (c) d-SEAMS developers
 * The SOAP spectra of libseams, with the backend this build has.
 */
#include <catch2/catch_test_macros.hpp>

#include "fresh_temp.hpp"
#include "seams.hpp"

#include <algorithm>
#include <array>
#include <climits>
#include <cmath>
#include <cstddef>
#include <fstream>
#include <memory>
#include <vector>

namespace {

#ifdef SEAMS_HAS_RGDESC
constexpr bool kRgdesc = true;
#else
constexpr bool kRgdesc = false;
#endif

struct Frame {
  std::vector<double> xyz;
  std::vector<int> types;
  std::array<double, 9> cell{}; // Origin, edges, tilts.
};

// The lattice vectors, one per row.
std::array<std::array<double, 3>, 3> vectorsOf(const Frame &frame) {
  const auto &c = frame.cell;
  return {{{c[3], 0.0, 0.0}, {c[6], c[4], 0.0}, {c[7], c[8], c[5]}}};
}

// Eight atoms of two types without symmetry. The smallest width of the
// tilted cell is 6.
Frame tilted() {
  constexpr double kPlaces[8][3] = {{0.07, 0.11, 0.05}, {0.52, 0.18, 0.31},
                                    {0.23, 0.61, 0.44}, {0.81, 0.47, 0.73},
                                    {0.35, 0.83, 0.88}, {0.66, 0.92, 0.15},
                                    {0.12, 0.29, 0.69}, {0.44, 0.38, 0.97}};
  Frame out;
  out.cell = {-0.3, 0.4, 0.2, 7.0, 6.5, 6.0, 1.5, -0.8, 1.1};
  out.types = {1, 2, 1, 2, 2, 1, 1, 2};
  const auto edges = vectorsOf(out);
  for (const auto &place : kPlaces) {
    for (std::size_t k = 0; k < 3; ++k) {
      out.xyz.push_back(out.cell[k] + place[0] * edges[0][k] +
                        place[1] * edges[1][k] + place[2] * edges[2][k]);
    }
  }
  return out;
}

// The same crystal in a cell of twice the edges. Atom i of the small cell
// has the places i, n + i, 2 n + i and so on.
Frame doubled(const Frame &one) {
  Frame out;
  out.cell = one.cell;
  std::transform(out.cell.begin() + 3, out.cell.end(), out.cell.begin() + 3,
                 [](double edge) { return 2.0 * edge; });
  const auto edges = vectorsOf(one);
  for (int copy = 0; copy < 8; ++copy) {
    const double along[3] = {copy & 1 ? 1.0 : 0.0, copy & 2 ? 1.0 : 0.0,
                             copy & 4 ? 1.0 : 0.0};
    for (std::size_t i = 0; i < one.xyz.size(); ++i) {
      const std::size_t k = i % 3;
      out.xyz.push_back(one.xyz[i] + along[0] * edges[0][k] +
                        along[1] * edges[1][k] + along[2] * edges[2][k]);
    }
    out.types.insert(out.types.end(), one.types.begin(), one.types.end());
  }
  return out;
}

seams::Soap spectra(const Frame &frame, const seams::SoapOptions &options) {
  seams::System system;
  system.set_frame(frame.xyz, frame.cell, frame.types);
  return system.soap(options);
}

struct Destroy {
  void operator()(seams_system *system) const { seams_system_destroy(system); }
};

// The C handle of a frame, for calls with arrays of a chosen length.
std::unique_ptr<seams_system, Destroy> handleOf(const Frame &frame) {
  std::unique_ptr<seams_system, Destroy> system(seams_system_create());
  REQUIRE(seams_system_set_frame(system.get(), frame.xyz.data(),
                                 static_cast<int>(frame.types.size()),
                                 frame.cell.data(), frame.types.data(),
                                 nullptr) == SEAMS_OK);
  return system;
}

// True when every number is within `part` of the largest one.
bool alike(const std::vector<double> &got, const std::vector<double> &want,
          double part) {
  double largest = 0.0;
  for (const double value : want) {
    largest = std::max(largest, std::abs(value));
  }
  return largest > 0.0 && got.size() == want.size() &&
         std::equal(got.begin(), got.end(), want.begin(),
                    [&](double a, double b) {
                      return std::abs(a - b) <= part * largest;
                    });
}

// The entries of one atom for K channels.
std::size_t entries(std::size_t channels, std::size_t degrees) {
  return channels * (channels + 1) / 2 * degrees;
}

} // namespace

TEST_CASE("SOAP spectra belong to the crystal and not to its cell", "[soap]") {
  const Frame one = tilted();
  const std::size_t n = one.types.size();
  // Within half the smallest width, and past the whole cell for the backend
  // that counts every image.
  const std::vector<double> cutoffs =
      kRgdesc ? std::vector<double>{2.9, 7.4} : std::vector<double>{2.9};
  for (const double cutoff : cutoffs) {
    CAPTURE(cutoff);
    const seams::SoapOptions options{3, 2, cutoff, 0.5, false};
    const auto want = spectra(one, options);
    REQUIRE(want.values.size() == n * want.width);

    const auto many = spectra(doubled(one), options);
    REQUIRE(many.width == want.width);
    for (std::size_t copy = 0; copy < 8; ++copy) {
      CAPTURE(copy);
      const auto from =
          many.values.begin() + static_cast<std::ptrdiff_t>(copy * want.values.size());
      const std::vector<double> rows(
          from, from + static_cast<std::ptrdiff_t>(want.values.size()));
      REQUIRE(alike(rows, want.values, 1e-10));
    }

    Frame moved = one;
    const auto edges = vectorsOf(one);
    for (std::size_t k = 0; k < 3; ++k) {
      moved.xyz[k] += edges[0][k];
      moved.xyz[9 + k] += edges[1][k] - edges[2][k];
    }
    REQUIRE(alike(spectra(moved, options).values, want.values, 1e-10));
  }
}

TEST_CASE("SOAP channels depend on the order of the atom types", "[soap]") {
  Frame frame = tilted();
  const std::vector<int> given = frame.types;
  const seams::SoapOptions options{3, 2, 2.9, 0.5, false};
  const auto want = spectra(frame, options);
  REQUIRE(want.width == entries(kRgdesc ? 6 : 3, 3));
  for (const auto &named : {std::array{3, 9}, std::array{0, 1}, std::array{-3, 0}}) {
    CAPTURE(named);
    std::transform(given.begin(), given.end(), frame.types.begin(),
                   [&](int type) { return type == 1 ? named[0] : named[1]; });
    const auto got = spectra(frame, options);
    REQUIRE(got.width == want.width);
    REQUIRE(alike(got.values, want.values, 1e-13));
  }
  std::fill(frame.types.begin(), frame.types.end(), 4);
  REQUIRE(spectra(frame, options).width == entries(3, 3));
}

TEST_CASE("the SOAP route is an option of the C and C++ calls", "[soap]") {
  const Frame frame = tilted();
  seams::SoapOptions options{3, 4, 2.9, 0.5, false};
  const auto usual = spectra(frame, options);
  const auto system = handleOf(frame);
  std::size_t width = 0;
  if (kRgdesc) {
    for (const int route : {SEAMS_SOAP_COMPONENT, SEAMS_SOAP_ANGLE}) {
      REQUIRE(seams_soap_spectrum_route(system.get(), 3, 4, 2.9, 0.5, route, nullptr, 0, nullptr, 0,
                                        &width) == SEAMS_ERR_ARG);
    }
    return;
  }
  for (const auto route : {seams::SoapRoute::Component, seams::SoapRoute::Angle}) {
    options.route = route;
    const auto got = spectra(frame, options);
    REQUIRE(alike(got.values, usual.values, 1e-13));
    std::vector<double> values(got.values.size());
    REQUIRE(seams_soap_spectrum_route(system.get(), 3, 4, 2.9, 0.5, static_cast<int>(route),
                                      values.data(), values.size(), nullptr, 0,
                                      &width) == SEAMS_OK);
    REQUIRE(width == got.width);
    REQUIRE(values == got.values);
  }
  for (const int route : {-1, 3}) {
    REQUIRE(seams_soap_spectrum_route(system.get(), 3, 4, 2.9, 0.5, route, nullptr, 0, nullptr, 0,
                                      &width) == SEAMS_ERR_ARG);
  }
}

TEST_CASE("the width of SOAP spectra is known without a plan", "[soap]") {
  const auto system = handleOf(tilted());
  const auto width = [&](int nMax, std::size_t *out) {
    return seams_soap_spectrum(system.get(), nMax, 1, 2.9, 0.5, nullptr, 0,
                               nullptr, 0, out);
  };
  // The radial functions of a plan need a matrix of 40000 rows and columns.
  std::size_t got = 0;
  REQUIRE(width(40000, &got) == SEAMS_OK);
  REQUIRE(got == entries(kRgdesc ? 80000 : 40000, 2));
  REQUIRE(width(INT_MAX, &got) == SEAMS_ERR_RANGE);
}

TEST_CASE("SOAP arrays that are too short stay as they are", "[soap]") {
  const Frame frame = tilted();
  const auto system = handleOf(frame);
  const auto call = [&](std::vector<double> *values, std::size_t room,
                        std::vector<double> *jacobian, std::size_t jacobianRoom,
                        std::size_t *width) {
    return seams_soap_spectrum(system.get(), 2, 1, 2.9, 0.5,
                               values == nullptr ? nullptr : values->data(), room,
                               jacobian == nullptr ? nullptr : jacobian->data(),
                               jacobianRoom, width);
  };
  std::size_t width = 0;
  REQUIRE(call(nullptr, 0, nullptr, 0, &width) == SEAMS_OK);
  const std::size_t total = frame.types.size() * width;
  const std::vector<double> marked(total, -7.0);
  std::vector<double> values = marked;
  REQUIRE(call(&values, total - 1, nullptr, 0, &width) == SEAMS_ERR_RANGE);
  REQUIRE(values == marked);

  const std::vector<double> markedJacobian(total * frame.xyz.size(), -7.0);
  std::vector<double> jacobian = markedJacobian;
  REQUIRE(call(&values, total, &jacobian, jacobian.size() - 1, &width) ==
          (kRgdesc ? SEAMS_ERR_RANGE : SEAMS_ERR_ARG));
  REQUIRE(values == marked);
  REQUIRE(jacobian == markedJacobian);

  REQUIRE(call(&values, total, nullptr, 0, &width) == SEAMS_OK);
  REQUIRE(alike(values, spectra(frame, {2, 1, 2.9, 0.5, false}).values, 1e-13));
}

TEST_CASE("the SOAP Jacobian is the derivative of the spectra", "[soap]") {
  const Frame frame = tilted();
  if (!kRgdesc) {
    try {
      static_cast<void>(spectra(frame, {2, 2, 2.9, 0.5, true}));
      FAIL("the built-in backend has no derivatives");
    } catch (const seams::Error &error) {
      REQUIRE(error.code() == SEAMS_ERR_ARG);
    }
    return;
  }
  constexpr double kStep = 1e-5;
  const std::size_t coordinates = frame.xyz.size();
  for (const double cutoff : {2.9, 7.4}) {
    CAPTURE(cutoff);
    const seams::SoapOptions plain{2, 2, cutoff, 0.5, false};
    const auto got = spectra(frame, {2, 2, cutoff, 0.5, true});
    REQUIRE(alike(got.values, spectra(frame, plain).values, 1e-13));

    std::vector<double> want(got.values.size() * coordinates);
    Frame moved = frame;
    for (std::size_t x = 0; x < coordinates; ++x) {
      moved.xyz[x] = frame.xyz[x] + kStep;
      const auto above = spectra(moved, plain).values;
      moved.xyz[x] = frame.xyz[x] - kStep;
      const auto below = spectra(moved, plain).values;
      moved.xyz[x] = frame.xyz[x];
      for (std::size_t v = 0; v < got.values.size(); ++v) {
        want[v * coordinates + x] = (above[v] - below[v]) / (2.0 * kStep);
      }
    }
    REQUIRE(alike(got.jacobian, want, 1e-6));
  }
}

TEST_CASE("a cell without a volume has no SOAP images", "[soap]") {
  // The cell of an XYZ file without a lattice is the extent of its atoms,
  // and atoms in one plane have none across it.
  const auto path = dseams_test::freshFile("plane.xyz");
  std::ofstream(path) << "3\none plane\nAr 0.0 0.0 1.0\nAr 3.1 0.4 1.0\n"
                         "Ar 1.2 2.9 1.0\n";
  const seams::SoapOptions options{3, 2, 5.0, 0.5, false};
  seams::System plane;
  plane.read(path.string(), 1, -1);
  REQUIRE(plane.count() == 3);
  if (!kRgdesc) {
    try {
      static_cast<void>(plane.soap(options));
      FAIL("the built-in backend needs a cell");
    } catch (const seams::Error &error) {
      REQUIRE(error.code() == SEAMS_ERR_BOX);
    }
    return;
  }
  Frame wide;
  wide.xyz = {0.0, 0.0, 1.0, 3.1, 0.4, 1.0, 1.2, 2.9, 1.0};
  wide.types = {1, 1, 1};
  wide.cell = {-20.0, -20.0, -20.0, 40.0, 40.0, 40.0, 0.0, 0.0, 0.0};
  REQUIRE(alike(plane.soap(options).values, spectra(wide, options).values, 1e-10));
}
