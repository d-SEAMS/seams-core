//-----------------------------------------------------------------------------------
// d-SEAMS - Deferred Structural Elucidation Analysis for Molecular Simulations
// SPDX-License-Identifier: MIT
//-----------------------------------------------------------------------------------

#ifndef SEAMS_STRUCTURE_DESC_H_
#define SEAMS_STRUCTURE_DESC_H_

#include <mol_sys.hpp>

#include <cstddef>
#include <string>
#include <vector>

/** @file structure_desc.hpp
 *  @brief Voronoi-weighted order, IRA template overlay, SOAP, and a
 *   linear prototype classifier.
 */

namespace chill {

enum class CrystalKind { other = 0, sc, fcc, hcp, bcc };

struct TemplateHit {
  CrystalKind kind = CrystalKind::other;
  double rmsd = 1e300;
  const char *name = "other";
};

//! Each row lists the centre and its neighbours by atom ID.
//! Overlay the k nearest neighbours of each particle onto FCC, HCP, BCC and
//! SC shells. Horn fits a bond-preserving correspondence, with sorted
//! rows as a fallback. Compare the IRA fit when linked.
[[nodiscard]] std::vector<TemplateHit> classifyTemplates(
    const molSys::PointCloud<molSys::Point<double>, double> &yCloud,
    const std::vector<std::vector<int>> &nList, int kNeigh = 12);

//! Same overlay, reading a CSR of cloud indices without the centre.
[[nodiscard]] std::vector<TemplateHit> classifyTemplates(
    const molSys::PointCloud<molSys::Point<double>, double> &yCloud,
    const std::vector<int> &offsets, const std::vector<int> &cols, int kNeigh = 12);

//! How a SOAP spectrum evaluates its harmonics and radial weights.
enum class SoapRoute {
  process = 0, //!< The route of soapRoute().
  component,   //!< From the components of each bond, several bonds at a time.
  angle        //!< From the angles of each bond, with the bits of sph::spheriHarmo.
};

//! The route of the process. SEAMS_SOAP names it, component or angle, and an
//! unset or unknown value is component. It is read on first use.
[[nodiscard]] SoapRoute soapRoute();

//! Set the route of the process. SoapRoute::process reads SEAMS_SOAP again.
void setSoapRoute(SoapRoute route);

//! The name of a route as SEAMS_SOAP spells it.
[[nodiscard]] const char *soapRouteName(SoapRoute route);

//! Bartok SOAP power spectrum for one particle (nMax radial Gaussians,
//! spherical harmonics through lMax). Length is nMax*nMax*(lMax+1).
[[nodiscard]] std::vector<double> soapSpectrum(
    const molSys::PointCloud<molSys::Point<double>, double> &yCloud, int iatom,
    const std::vector<std::vector<int>> &nList, int nMax, int lMax,
    double rcut);

//! Bartok SOAP power spectrum for every particle. Length is nop; each
//! row is nMax*nMax*(lMax+1).
[[nodiscard]] std::vector<std::vector<double>> soapSpectrumAll(
    const molSys::PointCloud<molSys::Point<double>, double> &yCloud,
    const std::vector<std::vector<int>> &nList, int nMax, int lMax,
    double rcut);

//! soapSpectrum and soapSpectrumAll on a named route.
[[nodiscard]] std::vector<double>
soapSpectrumBy(SoapRoute route, const molSys::PointCloud<molSys::Point<double>, double> &yCloud,
               int iatom, const std::vector<std::vector<int>> &nList, int nMax, int lMax,
               double rcut);
[[nodiscard]] std::vector<std::vector<double>>
soapSpectrumAllBy(SoapRoute route, const molSys::PointCloud<molSys::Point<double>, double> &yCloud,
                  const std::vector<std::vector<int>> &nList, int nMax, int lMax, double rcut);

//! Number of distinct (n, n', l) entries per atom for n <= n'.
[[nodiscard]] std::size_t packedSoapWidth(int nMax, int lMax);

//! One species channel over all atoms. The caller supplies nop * packedSoapWidth
//! doubles. Each atom's row enumerates n, then n' >= n, then l.
void writePackedSoap(const molSys::PointCloud<molSys::Point<double>, double> &cloud, int nMax,
                     int lMax, double cutoff, double sigma, double *values,
                     SoapRoute route = SoapRoute::process);

//! One-versus-rest ridge classifier on a dense feature matrix.
struct LinearClassifier {
  int nClasses = 0;
  int nFeat = 0;
  double ridge = 1e-6;
  std::vector<double> weights; // nClasses * nFeat, row-major
  std::vector<std::string> labels;

  void fit(const std::vector<std::vector<double>> &X,
           const std::vector<int> &y);
  [[nodiscard]] int predict(const std::vector<double> &x) const;
};

//! [q4, q6, q8] from the Voronoi-weighted Steinhardt path (Mickel).
[[nodiscard]] std::vector<double> voronoiFeature(
    const molSys::PointCloud<molSys::Point<double>, double> &yCloud, int iatom,
    double candidateCutoff);

//! [q4, q6, q8] for every particle. One tessellation per order (l = 4, 6, 8).
[[nodiscard]] std::vector<std::vector<double>> voronoiFeatures(
    const molSys::PointCloud<molSys::Point<double>, double> &yCloud,
    double candidateCutoff);

} // namespace chill

#endif // SEAMS_STRUCTURE_DESC_H_
