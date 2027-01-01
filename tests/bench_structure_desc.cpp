//-----------------------------------------------------------------------------------
// d-SEAMS - Deferred Structural Elucidation Analysis for Molecular Simulations
// SPDX-License-Identifier: MIT
//-----------------------------------------------------------------------------------

/*
** Wall time of classifyTemplates, soapSpectrumAll and voronoiFeatures on
** an FCC supercell.  Not in the regular test suite.
**
**   bench_structure_desc [n]
**
** n is the number of FCC conventional-cell repeats (default 4).  OpenMP
** is pinned to one thread so the printed times are a serial baseline.
*/

#include "crystal_lattice.hpp"

#include <neighbours.hpp>
#include <structure_desc.hpp>

#include <algorithm>
#include <chrono>
#include <cstdlib>
#include <iomanip>
#include <iostream>

#ifdef SEAMS_HAS_OPENMP
#include <omp.h>
#endif

namespace {

template <typename Fn> double millis(Fn &&fn) {
  const auto t0 = std::chrono::steady_clock::now();
  fn();
  const auto t1 = std::chrono::steady_clock::now();
  return std::chrono::duration<double, std::milli>(t1 - t0).count();
}

} // namespace

int main(int argc, char **argv) {
  const int n = argc > 1 ? std::atoi(argv[1]) : 4;
#ifdef SEAMS_HAS_OPENMP
  omp_set_dynamic(0);
  if (std::getenv("OMP_NUM_THREADS") == nullptr) {
    omp_set_num_threads(1);
  }
#endif

  auto cloud = dseams_test::fcc(n);
  auto nList = nneigh::neighListO(3.2, cloud, 1);

  const double tClassify =
      millis([&]() { (void)chill::classifyTemplates(cloud, nList, 12); });
  const double tSoap =
      millis([&]() { (void)chill::soapSpectrumAll(cloud, nList, 3, 6, 3.2); });
  const double tVoronoi =
      millis([&]() { (void)chill::voronoiFeatures(cloud, 4.8); });

  int correct = 0;
  double largest = 0.0;
  for (const auto &hit : chill::classifyTemplates(cloud, nList, 12)) {
    correct += hit.kind == chill::CrystalKind::fcc;
    largest = std::max(largest, hit.rmsd);
  }
  std::cout << "n                       " << n << "\n"
            << "nop                     " << cloud.nop << "\n"
            << "FCC                     " << correct << "\n"
            << "max_rmsd                " << std::setprecision(17) << largest << "\n"
            << "classifyTemplates/ms    " << std::fixed << std::setprecision(3)
            << tClassify << "\n"
            << "soapSpectrumAll/ms      " << tSoap << "\n"
            << "voronoiFeatures/ms      " << tVoronoi << "\n";
  return 0;
}
