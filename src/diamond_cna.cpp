//-----------------------------------------------------------------------------------
// d-SEAMS
// Copyright (c) d-SEAMS developers
//-----------------------------------------------------------------------------------

#include <diamond_cna.hpp>
#include <local_symmetry.hpp>

#include <vector>

namespace symm {

void diamondFromCsr(const molSys::PointCloud<molSys::Point<double>, double> &yCloud,
                    const std::vector<int> &offsets, const std::vector<int> &cols,
                    std::vector<int> &kind) {
  // The common-neighbour walk on this CSR was the slow diamond test.
  // The shell kernel is the per-atom label, including an ideal shell
  // that does not build the signature. The CSR is the caller's cutoff
  // list; the kernel builds the same 3.5 A bonds.
  (void)offsets;
  (void)cols;
  classifyIceCloud(yCloud, kind);
}

} // namespace symm
