// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#include <boost/test/unit_test.hpp>

#include "Acts/Definitions/Tolerance.hpp"
#include "Acts/Definitions/Units.hpp"
#include "Acts/Geometry/GeometryContext.hpp"
#include "Acts/Seeding/GlobalPatternFinder.hpp"
#include "Acts/Seeding/GlobalPatternFinder2.hpp"
#include "Acts/Utilities/AngleHelpers.hpp"
#include "Acts/Utilities/Enumerate.hpp"
#include "Acts/Utilities/Helpers.hpp"
#include "Acts/Utilities/Logger.hpp"
#include "Acts/Utilities/MathHelpers.hpp"
#include "Acts/Utilities/StringHelpers.hpp"
#include "Acts/Utilities/UnitVectors.hpp"
#include "Acts/Utilities/VectorHelpers.hpp"
#include "Acts/Utilities/detail/periodic.hpp"

#include <algorithm>
#include <array>
#include <bitset>
#include <chrono>
#include <cmath>
#include <compare>
#include <map>
#include <memory>
#include <numbers>
#include <optional>
#include <span>
#include <string>
#include <tuple>
#include <vector>

#include <TFile.h>
#include <TTree.h>

#include "StrawHitGeneratorHelper.hpp"

/// Unit test of the Global Pattern Finder (GPF) on a toy muon spectrometer
///  with a barrel and two endcaps. In each event, a few muons, with energies
///  sampled in a range, are propagated from the origin through an ideal
///  toroidal field. In each crossed chamber, the space points are created by
///  the MeasurementGenerator of the straw line fitter tests, using the tangent
///  to the muon trajectory at the station. The GPF runs on the space points of
///  all the muons and the found patterns are compared to the truth. All the GPF
///  ingredients (hit, sector, topology, seed selector and phi-only hit
///  provider) are mocked here, mirroring the ATLAS implementation in
///  MuonFastRecoHelpers/GlobalPatternFinderDefs.h

constexpr auto logLvl = Acts::Logging::Level::INFO;
constexpr auto gpfLogLvl = Acts::Logging::Level::INFO;
/// Number of events of the test
constexpr std::size_t nEvents = 10;

ACTS_LOCAL_LOGGER(getDefaultLogger("GlobalPatternFinderTest", logLvl));

namespace ActsTests {
using namespace Acts::UnitLiterals;
using TimePoint_t = std::chrono::system_clock::time_point;
///////////////////////////////////////////////////////////////////////////////
/// Toy detector description
///////////////////////////////////////////////////////////////////////////////
/// @brief Muon stations. Each station is one group of the pattern topology.
///  There is no transition region: barrel and endcap muons cross only
///  the barrel and only the endcap stations, respectively.
constexpr std::uint8_t s_nStations = 6u;
enum class Station : std::uint8_t { BI = 0, BM, BO, EI, EM, EO };
/// @brief Barrel or endcap region
enum class Region : std::uint8_t { Barrel, Endcap };
/// @brief Station layer
enum class StationLayer : std::uint8_t { Inner, Middle, Outer };
/// @brief Distance of the first tube layer of each station from the beam
///  axis (barrel) or from the transverse plane through the origin
///  (endcap). Each station is about 2.3 m thick.
constexpr std::array<double, s_nStations> s_firstTubeDist{
    4.65_m, 7.0_m, 9.3_m, 7.0_m, 13.0_m, 20.0_m};
/// @brief Station extension along |z| (barrel) or along rho (endcap)
constexpr std::array<double, s_nStations> s_extMin{0._m, 0._m, 0._m,
                                                   1._m, 1._m, 1._m};
constexpr std::array<double, s_nStations> s_extMax{6.5_m, 9.5_m, 12.5_m,
                                                   5._m,  12._m, 12.5_m};
/// @brief Barrel toroid: rhoMin < rho < rhoMax and |z| < endcap zMin
constexpr double s_barrelToroidRhoMin{5.1_m};
constexpr double s_barrelToroidRhoMax{10.5_m};
constexpr double s_barrelToroidField{0.5_T};
/// @brief Endcap toroids: zMin < |z| < zMax and rho < barrel rhoMax
constexpr double s_endcapToroidZMin{9.2_m};
constexpr double s_endcapToroidZMax{12.4_m};
constexpr double s_endcapToroidField{0.5_T};

/// @brief Whether the station is in the barrel or endcap region
constexpr Region toRegion(const Station st) {
  return (st == Station::BI || st == Station::BM || st == Station::BO)
             ? Region::Barrel
             : Region::Endcap;
}
/// @brief Return the station layer (Inner, Middle, Outer) of a station
constexpr StationLayer toStationLayer(const Station st) {
  return static_cast<StationLayer>(toUnderlying(st) % 3);
}
/// @brief Field strength (along phi) at a given position
double field(const double rho, const double z) {
  const double absZ{std::abs(z)};
  if (rho > s_barrelToroidRhoMax) {
    return 0.;
  }
  if (absZ >= s_endcapToroidZMin) {
    return absZ < s_endcapToroidZMax ? s_endcapToroidField : 0.;
  }
  return rho > s_barrelToroidRhoMin ? s_barrelToroidField : 0.;
}
/// @brief Offset between the local z of the MeasurementGenerator and the
///  distance from the beam axis (barrel) or from the transverse plane
///  through the origin (endcap)
double chamberOffset(const Station st) {
  return s_firstTubeDist[toUnderlying(st)] -
         MeasurementGenerator::chamberDistance;
}
/// @brief Distance of the centre plane of a station from the beam axis
///  (barrel) or from the transverse plane through the origin (endcap)
double stationCentreDist(const Station station) {
  return chamberOffset(station) + MeasurementGenerator::tubeLayersCentreZ();
}
/// @brief Azimuthal sectorization: 2pi is divided into 16 equal sectors,
///         without overlaps. Sector 0 is centred at phi = 0.
class TestSector {
 public:
  using Index_t = std::uint8_t;
  static constexpr Index_t s_nSectors{16};
  static constexpr double s_sectorSize{360._degree / s_nSectors};

  /// @brief Constructor from the sector index
  explicit TestSector(const Index_t idx)
      : m_idx{static_cast<Index_t>(idx % s_nSectors)} {}
  /// @brief Constructor of the sector containing a given phi.
  explicit TestSector(const double phi)
      : m_idx{static_cast<Index_t>(
            std::lround(Acts::detail::radian_pos(phi) / s_sectorSize) %
            s_nSectors)} {}

  Index_t sector() const { return m_idx; }
  double sectorSize() const { return s_sectorSize; }
  /// @brief Phi of the sector centre, in [-pi, pi)
  double phi() const {
    return Acts::detail::radian_sym(sector() * sectorSize());
  }
  bool isNeighbour(const TestSector& other) const {
    const int diff{(sector() + s_nSectors - other.sector()) % s_nSectors};
    return diff <= 1 || diff == s_nSectors - 1;
  }
  bool insideSector(const double testPhi) const {
    const double deltaPhi{
        Acts::detail::difference_periodic(testPhi, phi(), 360._degree)};
    return std::abs(deltaPhi) <= 0.5 * sectorSize();
  }
  /// @brief Direction from the beam axis to the sector centre
  Vector3 radialDir() const {
    return Acts::makeDirectionFromPhiTheta(phi(), 90._degree);
  }
  /// @brief Direction orthogonal to the sector plane (tube direction)
  Vector3 normalDir() const {
    return Acts::makeDirectionFromPhiTheta(phi() + 90._degree, 90._degree);
  }

 private:
  Index_t m_idx{0};
};
static_assert(SectorType<TestSector>);

///////////////////////////////////////////////////////////////////////////////
/// Muon & track generator
///////////////////////////////////////////////////////////////////////////////
/// @brief Truth information of the generated muon.
struct MuonTruth {
  Region region{Region::Barrel};
  double energy{0.};
  double eta{0.};
  double phi{0.};
  int charge{1};
  /// @brief z of the production vertex, on the beam axis
  double z0{0.};
};
/// @brief Trajectory of a muon from its production vertex on the beam axis,
///         in the half plane at constant phi. The toroidal field is along phi,
///         so the muon bends in the (rho, z) plane and phi stays constant. The
///         direction is parametrized by the angle alpha w.r.t. the transverse
///         plane. Along the path s: d(alpha)/ds = q * B / p,
///         d(rho)/ds = cos(alpha), dz/ds = sin(alpha). The trajectory is
///         stepped with exact arcs of constant curvature.
class ToroidTrajectory {
 public:
  struct Point {
    double rho{0.};
    double z{0.};
    double alpha{0.};
  };
  /// @brief Step size of the trajectory stepping
  static constexpr double s_stepSize{1._cm};
  /// @brief Maximum path length of the trajectory stepping
  static constexpr double s_envelopeMaxPath{40._m};
  /// @brief Detector envelope extension in rho
  static constexpr double s_envelopeMaxRho{14._m};
  /// @brief Detector envelope extension in |z|
  static constexpr double s_envelopeMaxAbsZ{24._m};
  /// @brief Constructor from the muon truth. The trajectory
  ///  is stepped until it leaves the spectrometer or curls back.
  explicit ToroidTrajectory(const MuonTruth& muon) : m_phi{muon.phi} {
    /// The angle w.r.t. the transverse plane is pi/2 - theta
    Point point{0., muon.z0, 90._degree - AngleHelpers::thetaFromEta(muon.eta)};
    m_points.push_back(point);
    for (double s = 0.; s < s_envelopeMaxPath; s += s_stepSize) {
      const double kappa{muon.charge * field(point.rho, point.z) / muon.energy};
      const double alpha1{point.alpha + kappa * s_stepSize};
      if (std::abs(kappa) < s_epsilon) {
        point.rho += s_stepSize * std::cos(point.alpha);
        point.z += s_stepSize * std::sin(point.alpha);
      } else {
        point.rho += (std::sin(alpha1) - std::sin(point.alpha)) / kappa;
        point.z -= (std::cos(alpha1) - std::cos(point.alpha)) / kappa;
      }
      point.alpha = alpha1;
      /// Stop if the muon leaves the spectrometer or curls back
      if (point.rho < 0. || point.rho > s_envelopeMaxRho ||
          std::abs(point.z) > s_envelopeMaxAbsZ || std::cos(point.alpha) < 0.) {
        break;
      }
      m_points.push_back(point);
    }
  }
  /// @brief Point and tangent of the muon trajectory at the centre plane of each
  ///  station of its sector (nullopt if the station is not crossed)
  using StationCrossings =
      std::array<std::optional<std::pair<Vector3, Vector3>>, s_nStations>;
  /// @brief Compute the crossings of the trajectry with the stations
  StationCrossings stationCrossings() const {
    StationCrossings crossings{};
    for (std::size_t st = 0; st < s_nStations; ++st) {
      const auto station{static_cast<Station>(st)};
      /// Station planes as in chamberFrame: orthogonal to the sector radial
      /// direction (barrel) or to the z axis on the muon side (endcap)
      const auto point{surfaceCrossing(
          toRegion(station) == Region::Barrel
              ? TestSector{m_phi}.radialDir()
              : copySign(1., m_points.front().alpha) * Vector3::UnitZ(),
          stationCentreDist(station))};
      if (point) {
        crossings[st] =
            std::make_pair(globalPosition(*point),
                           std::cos(point->alpha) * m_radialDir +
                               std::sin(point->alpha) * Vector3::UnitZ());
      }
    }
    return crossings;
  }

 private:
  /// @brief Global position of a trajectory point
  Vector3 globalPosition(const Point& p) const {
    return p.rho * m_radialDir + p.z * Vector3::UnitZ();
  }
  /// @brief Return the first point where the trajectory crosses a given
  ///  plane. The point is linearly interpolated between the two closest steps.
  std::optional<Point> surfaceCrossing(const Vector3& normal,
                                       const double offset) const {
    for (std::size_t i = 1; i < m_points.size(); ++i) {
      const double d0{normal.dot(globalPosition(m_points[i - 1])) - offset};
      const double d1{normal.dot(globalPosition(m_points[i])) - offset};
      if (d0 < 0. && d1 >= 0.) {
        const double w{d0 / (d0 - d1)};
        const Point& p0{m_points[i - 1]};
        const Point& p1{m_points[i]};
        return Point{p0.rho + w * (p1.rho - p0.rho), p0.z + w * (p1.z - p0.z),
                     p0.alpha + w * (p1.alpha - p0.alpha)};
      }
    }
    return std::nullopt;
  }
  /// @brief Phi of the muon trajectory
  double m_phi{0.};
  /// @brief Cached radial direction along the bending plane
  const Vector3 m_radialDir{Acts::makeDirectionFromPhiTheta(m_phi, 90._degree)};
  /// @brief Points of the muon trajectory, stepped in the bending plane
  std::vector<Point> m_points{};
};

///////////////////////////////////////////////////////////////////////////////
/// Hit generator
///////////////////////////////////////////////////////////////////////////////
class TestHit;
/// @brief Bucket of space-points: all the space points of one chamber section (station, sector,
///        side and section of Config::bucketLength along the chamber), of every
///        muon and background line crossing it, with their global-frame hits.
///        The TestHit pointers and spans handed to the GPF are taken only after
///        the generation of the event.
struct TestBucket_t : public std::vector<std::shared_ptr<FitTestSpacePoint>> {
  /// @brief Transform from local to global coordinates.
  Transform3 localToGlobal{Transform3::Identity()};
  /// @brief Sector of this bucket.
  TestSector sector{TestSector::Index_t{0}};
  /// @brief Group index (station) of this bucket.
  Station station{Station::BI};
  /// @brief Eta hits (measuring the bending coordinate), in the global frame.
  std::vector<TestHit> etaHits{};
  /// @brief Phi-only hits, in the global frame.
  std::vector<TestHit> phiOnlyHits{};
};
static_assert(CompositeSpacePointContainer<TestBucket_t>);

/// @brief Hit of the GPF: a space point of a bucket expressed in the global
///  frame. The hit carries its truth (the generating muon).
class TestHit : public FitTestSpacePoint {
 public:
  static constexpr bool isGlobalFrame = true;
  /// @brief Constructor: the space point moved to the global frame
  ///        (position and directions transformed, everything else copied).
  TestHit(const FitTestSpacePoint& sp, const TestBucket_t& bucket,
          const std::uint8_t layerIdx, const int muonIdx)
      : FitTestSpacePoint{sp},
        m_sp{std::addressof(sp)},
        m_bucket{std::addressof(bucket)},
        m_layerIdx{layerIdx},
        m_muonIdx{muonIdx} {
    const Transform3& trf{bucket.localToGlobal};
    m_position = trf * m_position;
    m_sensorDir = trf.linear() * m_sensorDir;
    m_toNextSen = trf.linear() * m_toNextSen;
    m_planeNorm = trf.linear() * m_planeNorm;
  }
  /// @brief Original space point in the local frame
  const FitTestSpacePoint& localSpacePoint() const { return *m_sp; }
  /// @brief Bucket of the space point
  const TestBucket_t& parentBucket() const { return *m_bucket; }
  /// @brief Layer index in the local frame
  std::uint8_t layerIdx() const { return m_layerIdx; }
  /// @brief Index of the muon that generated the hit, -1 for background
  int muonIdx() const { return m_muonIdx; }

 private:
  const FitTestSpacePoint* m_sp{nullptr};
  const TestBucket_t* m_bucket{nullptr};
  std::uint8_t m_layerIdx{0u};
  int m_muonIdx{-1};
};
static_assert(CompositeSpacePoint<TestHit>);

/// @brief Generator of the muons and of their hits in the toy spectrometer.
///  It owns the random engine and the space points of the current event.
class GlobalPatternFinderHitGen {
 public:
  /// @brief Configuration of the measurement generator
  using StrawGenCfg_t = ActsTests::MeasurementGenerator::Config;
  /// @brief Configuration of the hit generation in each chamber.
  struct Config : StrawGenCfg_t {
    /// @brief MDT + combined trigger strips (RPC/TGC like): 2 gas gaps below
    ///  and above the tubes. Here the options relevant for this test:
    Config() {
      createStraws = true;
      twinStraw = false;
      createStrips = true;
      combineSpacePoints = true;
      smearStrips = false;
      discretizeStrips = true;
      stripDirLoc1 = std::vector<Vector3>(2, Vector3::UnitX());
    }
    /// @brief |eta| range of the muons in the barrel
    std::array<double, 2> barrelEta{0., 0.9};
    /// @brief |eta| range of the muons in the endcap
    std::array<double, 2> endcapEta{1.5, 2.3};
    /// @brief Energy range of the muons, sampled uniformly for each muon
    std::array<double, 2> energyRange{5._GeV, 300._GeV};
    /// @brief Maximum |z| of the muon production vertex, sampled uniformly on
    ///  the beam axis (the transverse spread is negligible)
    double vertexMaxAbsZ{15._cm};
    /// @brief Number of phi-only strip layers on each side of the tubes (phi
    ///  strips without an eta partner), outside the combined strip layers
    std::size_t nPhiOnlyLayers{1};
    /// @brief Background: in a few stations crossed by each muon, add an
    ///  independent straight line crossing the muon trajectory.
    std::size_t nBkgStationsPerMuon{2};
    /// @brief Minimum angle between a background line and the
    ///  muon in the bending plane
    double bkgMinAngle{5._degree};
    /// @brief Maximum angle between a background line and the
    ///  muon in the bending plane
    double bkgMaxAngle{40._degree};
    /// @brief Maximum distance of a background line from the muon in the
    ///  crossed station, measured at the station center, in the bending and
    ///  (independently) in the non-bending direction.
    double bkgMaxOffset{30._cm};
    /// @brief Maximum inclination of a background line and the muon in
    ///  the non-bending plane. Keep it small to stress eta-only separation.
    double bkgMaxTilt{5._degree};
    /// @brief Length of a bucket along the chamber (z in the barrel, the
    ///  radius in the endcap): lines crossing the same station, sector and
    ///  side further apart than this go to different buckets.
    double bucketLength{2._m};
  };
  /// @brief Constructor from the hit generation configuration and the random
  ///  engine seed.
  GlobalPatternFinderHitGen(Config&& cfg, const RandomEngine::result_type seed)
      : m_cfg{std::move(cfg)}, m_engine{seed} {
    m_cfg.stripDirLoc0.resize(m_cfg.stripDirLoc1.size() + m_cfg.nPhiOnlyLayers,
                              Vector3::UnitY());
  }
  /// @brief Clear the space points of the previous event
  void newEvent() {
    m_buckets.clear();
    m_sectionBuckets.clear();
  }
  /// @brief Generate a muon with random energy, eta and phi. |eta| is uniform
  ///  over the barrel and the endcap ranges together, so the region of
  ///  the muon is sampled as well.
  MuonTruth generateMuon() {
    MuonTruth muon{};
    muon.energy = uniform{m_cfg.energyRange[0], m_cfg.energyRange[1]}(m_engine);
    const double barrelWidth{m_cfg.barrelEta[1] - m_cfg.barrelEta[0]};
    const double endcapWidth{m_cfg.endcapEta[1] - m_cfg.endcapEta[0]};
    const double u{uniform{0., barrelWidth + endcapWidth}(m_engine)};
    muon.region = u < barrelWidth ? Region::Barrel : Region::Endcap;
    const double absEta{muon.region == Region::Barrel
                            ? m_cfg.barrelEta[0] + u
                            : m_cfg.endcapEta[0] + u - barrelWidth};
    muon.eta = randomSign() * absEta;
    muon.phi = uniform{-std::numbers::pi, std::numbers::pi}(m_engine);
    muon.charge = static_cast<int>(randomSign());
    muon.z0 = uniform{-m_cfg.vertexMaxAbsZ, m_cfg.vertexMaxAbsZ}(m_engine);
    return muon;
  }
  /// @brief Create the space points of the muon in the chambers of its sector.
  ///  In each station, the MeasurementGenerator is run on the tangent to
  ///  the trajectory at the station centre plane.
  void spawnHits(const MuonTruth& muon, const int muonIdx) {
    const TestSector sector{muon.phi};
    using StationCrossings = ToroidTrajectory::StationCrossings;
    const StationCrossings crossings{ToroidTrajectory{muon}.stationCrossings()};
    std::vector<TestBucket_t*> muonBuckets{};
    for (const auto [stIdx, crossing] : enumerate(crossings)) {
      if (crossing) {
        const auto& [muonPos, muonDir] = *crossing;
        TestBucket_t& bucket{
            stationBucket(static_cast<Station>(stIdx), sector, muonPos)};
        spawnInBucket(muonPos, muonDir, muonIdx, bucket);
        muonBuckets.push_back(&bucket);
      }
    }
    /// Create the background space points crossing the pattern of the
    /// muon. A few random stations crossed by the muon are picked and, in
    /// each of them, an independent straight line is generated: different
    /// stations get uncorrelated lines. Each line passes close to the point
    /// where the muon crosses the station, with a random inclination w.r.t.
    /// the muon in the bending plane and a small one in the non-bending plane.
    std::ranges::shuffle(muonBuckets, m_engine);
    muonBuckets.resize(std::min(muonBuckets.size(), m_cfg.nBkgStationsPerMuon));

    for (TestBucket_t* bucket : muonBuckets) {
      const auto stIdx = toUnderlying(bucket->station);
      const auto& [muonPos, muonDir] = *crossings[stIdx];
      /// Directions in the bending plane orthogonal to the muon and tangent to
      /// the sector
      const Vector3 normDir{(Vector3::UnitZ().cross(muonPos)).normalized()};
      const Vector3 bendDir{normDir.cross(muonDir)};

      const double bendAngle{
          randomSign() *
          uniform{m_cfg.bkgMinAngle, m_cfg.bkgMaxAngle}(m_engine)};
      const double bendOffset{
          uniform{-m_cfg.bkgMaxOffset, m_cfg.bkgMaxOffset}(m_engine)};
      const double nonBendAngle{
          uniform{-m_cfg.bkgMaxTilt, m_cfg.bkgMaxTilt}(m_engine)};
      const double nonBendOffset{
          uniform{-m_cfg.bkgMaxOffset, m_cfg.bkgMaxOffset}(m_engine)};
      const Vector3 bkgPos{muonPos + bendOffset * bendDir +
                           nonBendOffset * normDir};
      const Vector3 bkgDir{(std::cos(bendAngle) * muonDir +
                            std::sin(bendAngle) * bendDir +
                            std::tan(nonBendAngle) * normDir)
                               .normalized()};
      spawnInBucket(bkgPos, bkgDir, -1, *bucket);
    }
  }
  /// @brief Buckets of the current event (one per chamber), with their hits
  const std::vector<std::unique_ptr<TestBucket_t>>& buckets() const {
    return m_buckets;
  }
  /// @brief Define the local layer index for the test spacepoints
  std::uint8_t localLayerIdx(const FitTestSpacePoint& hit) const {
    /// Distance of the hit from the chamber centre plane
    const double layerDistance{hit.localPosition().z() -
                               MeasurementGenerator::tubeLayersCentreZ()};
    /// Whether the hit is above or below the chamber centre plane
    const bool upperSide{layerDistance > 0.};
    /// Thickness of each tube layer
    constexpr double tubeLayerThickness{MeasurementGenerator::tubeRadius *
                                        std::numbers::sqrt3};
    /// Distance of the outermost tube layer from the chamber centre plane
    constexpr double lastTubeDist{MeasurementGenerator::tubeLayersCentreZ() -
                                  MeasurementGenerator::chamberDistance};
    /// Distance of the innermost tube layer from the chamber centre plane
    constexpr double firstTubeDist{lastTubeDist -
                                   (MeasurementGenerator::nLayersPerMl - 1) *
                                       tubeLayerThickness};
    /// Distance of the first strip layer from the chamber centre plane
    constexpr double firstStripDist{lastTubeDist +
                                    MeasurementGenerator::tubeStripDist};
    /// Number of strip layers per side
    const std::size_t nStripLayers =
        m_cfg.stripDirLoc1.size() + m_cfg.nPhiOnlyLayers;
    /// Thickness of the strip layers
    const double stripLayerThickness{MeasurementGenerator::stripLayDist};

    if (hit.isStraw()) {
      /// Tube layers counted outwards from the chamber centre (0 = innermost)
      const auto nTubes = static_cast<std::size_t>(std::lround(
          (std::abs(layerDistance) - firstTubeDist) / tubeLayerThickness));
      /// Below the centre, outwards is along -z: mirror the count inside the
      /// multilayer
      return nStripLayers +
             (upperSide ? MeasurementGenerator::nLayersPerMl + nTubes
                        : MeasurementGenerator::nLayersPerMl - 1 - nTubes);
    }
    /// Strip layers counted outwards from the tubes (0 = closest to the tubes)
    const auto nStrips = static_cast<std::size_t>(std::lround(
        (std::abs(layerDistance) - firstStripDist) / stripLayerThickness));
    /// Above: after the lower strips and all the tube layers. Below: mirrored.
    return upperSide
               ? nStripLayers + 2 * MeasurementGenerator::nLayersPerMl + nStrips
               : nStripLayers - 1 - nStrips;
  }

 private:
  /// @brief Random sign, -1 or +1 with equal probability
  double randomSign() { return uniform{0., 1.}(m_engine) < 0.5 ? -1. : 1.; }
  /// @brief Local frame of a chamber of the MeasurementGenerator
  static Transform3 chamberFrame(const Station st, const TestSector& sector,
                                 const double zSign) {
    const double offset{chamberOffset(st)};
    Transform3 localToGlobal{Transform3::Identity()};
    if (toRegion(st) == Region::Barrel) {
      localToGlobal.linear().col(ePos0) = sector.normalDir();
      localToGlobal.linear().col(ePos1) = Vector3::UnitZ();
      localToGlobal.linear().col(ePos2) = sector.radialDir();
      localToGlobal.translation() = offset * sector.radialDir();
    } else {
      const Vector3 normal{zSign * Vector3::UnitZ()};
      localToGlobal.linear().col(ePos0) = sector.radialDir().cross(normal);
      localToGlobal.linear().col(ePos1) = sector.radialDir();
      localToGlobal.linear().col(ePos2) = normal;
      localToGlobal.translation() = offset * normal;
    }
    return localToGlobal;
  }
  /// @brief Bucket of the chamber section crossed at the global position pos.
  TestBucket_t& stationBucket(const Station station, const TestSector& sector,
                              const Vector3& pos) {
    const int side{static_cast<int>(copySign(1., pos.z()))};
    const double alongChamber{toRegion(station) == Region::Barrel
                                  ? pos.z()
                                  : VectorHelpers::perp(pos)};
    const auto section{
        static_cast<int>(std::floor(alongChamber / m_cfg.bucketLength))};
    TestBucket_t*& bucket{m_sectionBuckets[{toUnderlying(station),
                                            sector.sector(), side, section}]};
    if (bucket == nullptr) {
      bucket = m_buckets.emplace_back(std::make_unique<TestBucket_t>()).get();
      bucket->station = station;
      bucket->sector = sector;
      bucket->localToGlobal = chamberFrame(station, sector, side);
    }
    return *bucket;
  }
  /// @brief Create the space points of a straight line crossing the chamber of
  ///  a bucket.
  void spawnInBucket(const Vector3& globLinePos, const Vector3& globLineDir,
                     const int muonIdx, TestBucket_t& bucket) {
    const Station station{bucket.station};
    const auto st{toUnderlying(station)};
    const Transform3& localToGlobal{bucket.localToGlobal};
    const Vector3 locLinePos{localToGlobal.inverse() * globLinePos};
    const Vector3 locLineDir{localToGlobal.linear().transpose() * globLineDir};

    /// Line parameters are defined at the local z = 0 plane
    const Vector3 lineIntercept{
        PlanarHelper::intersectPlane(locLinePos, locLineDir, Vector3::UnitZ(),
                                     0.)
            .position()};
    Line_t::ParamVector linePars{};
    using ParIndex = Line_t::ParIndex;
    linePars[toUnderlying(ParIndex::x0)] = lineIntercept.x();
    linePars[toUnderlying(ParIndex::y0)] = lineIntercept.y();
    linePars[toUnderlying(ParIndex::theta)] = VectorHelpers::theta(locLineDir);
    linePars[toUnderlying(ParIndex::phi)] = VectorHelpers::phi(locLineDir);
    const Line_t line{linePars};

    /// The MeasurementGenerator only takes its own configuration: the phi-only
    /// strips are the loc0 strip layers beyond the loc1 ones
    StrawGenCfg_t genCfg{m_cfg};
    genCfg.localToGlobal = localToGlobal;

    for (auto& sp :
         MeasurementGenerator::spawn(line, 0., m_engine, genCfg, logger())) {
      /// Phi-only strips are created at the local y = 0: the strip covers the
      /// whole chamber along the bending direction, so place it at the chamber
      /// centre and store its half length. The chamber is on the side of the
      /// track in local y: the z hemisphere for barrel chambers, while for
      /// endcap chambers the local y is the radial distance, always positive.
      const bool isPhiOnly{!sp->measuresLoc1()};
      const Vector3 locTrackPos{
          PlanarHelper::intersectPlane(locLinePos, locLineDir, Vector3::UnitZ(),
                                       sp->localPosition().z())
              .position()};
      if (isPhiOnly) {
        sp->updatePosition(Vector3{
            sp->localPosition().x(),
            copySign(0.5 * (s_extMin[st] + s_extMax[st]), locTrackPos.y()),
            sp->localPosition().z()});
        sp->setStripHalfLength(0.5 * (s_extMax[st] - s_extMin[st]));
      }
      /// The generated chambers are unbounded: apply the station extension. For
      /// phi-only strips, the track position on the strip plane is checked.
      const Vector3 extPos{isPhiOnly ? Vector3{localToGlobal * locTrackPos}
                                     : localToGlobal * sp->localPosition()};
      const double ext{toRegion(station) == Region::Barrel
                           ? std::abs(extPos.z())
                           : VectorHelpers::perp(extPos)};
      if (ext < s_extMin[st] || ext > s_extMax[st]) {
        continue;
      }
      (isPhiOnly ? bucket.phiOnlyHits : bucket.etaHits)
          .emplace_back(*sp, bucket, localLayerIdx(*sp), muonIdx);
      bucket.push_back(std::move(sp));
    }
  }
  /// @brief Configuration of the hit generator
  Config m_cfg{};
  /// @brief Random engine for the hit generation
  RandomEngine m_engine;
  /// @brief Buckets of space points of the current event, owned by the hit
  ///        generator. Heap allocated, since the hits keep their address.
  std::vector<std::unique_ptr<TestBucket_t>> m_buckets{};
  /// @brief Bucket of each chamber section of the current event, by (station,
  ///        sector, side, section along the chamber)
  std::map<std::tuple<std::uint8_t, TestSector::Index_t, int, int>,
           TestBucket_t*>
      m_sectionBuckets{};
};
/// @brief Type alias for the configuration of the hit generator
using genCfg_t = GlobalPatternFinderHitGen::Config;

///////////////////////////////////////////////////////////////////////////////
/// Mocked GPF ingredients - global pattern finder hit, topology, seed selector
/// and phi-only hit provider
///////////////////////////////////////////////////////////////////////////////
/// @brief Global pattern finder class
using GlobalPatternFinder_t =
    GlobalPatternFinder<TestHit, TestSector, s_nStations>;
/// @brief Type alias for the configuration of the GPF
using PatternFinderCfg_t = GlobalPatternFinder_t::Config;
/// @brief Type alias for the search entries of the hits
using SearchEntries_t = GlobalPatternFinder_t::SearchEntries_t;
/// @brief Fixed ordering of two different stations along the trajectory: by
///        station layer, and barrel before endcap in the same station layer
static std::partial_ordering stationOrder(const std::uint8_t stIdx1,
                                          const std::uint8_t stIdx2) {
  const auto st1{static_cast<Station>(stIdx1)};
  const auto st2{static_cast<Station>(stIdx2)};
  const StationLayer stLayer1{toStationLayer(st1)};
  const StationLayer stLayer2{toStationLayer(st2)};
  return stLayer1 != stLayer2 ? stLayer1 <=> stLayer2 : st1 <=> st2;
}
/// @brief Order of two hits by their measurement layer (Config::layerOrder): in the same bucket by
///        the layer index, in different stations by the station order,
///        otherwise (same station, different buckets) by the depth along the
///        outward direction of the two frames
std::weak_ordering layerOrder(const TestHit& a, const TestHit& b) {
  if (std::addressof(a.parentBucket()) == std::addressof(b.parentBucket())) {
    return a.layerIdx() <=> b.layerIdx();
  }
  if (a.parentBucket().station != b.parentBucket().station) {
    return std::is_lt(stationOrder(toUnderlying(a.parentBucket().station),
                                   toUnderlying(b.parentBucket().station)))
               ? std::weak_ordering::less
               : std::weak_ordering::greater;
  }
  const Vector3 outward{a.parentBucket().localToGlobal.linear().col(2) +
                        b.parentBucket().localToGlobal.linear().col(2)};
  const double delta{(a.localPosition() - b.localPosition()).dot(outward)};
  if (std::abs(delta) <= 1._um) {
    return std::weak_ordering::equivalent;
  }
  return delta < 0. ? std::weak_ordering::less : std::weak_ordering::greater;
}
/// @brief Overlap of two hits (Config::hitOverlap): the same space point, or the same layer of the
///        same bucket with bending coordinates compatible within the
///        measurement uncertainty
bool hitOverlap(const TestHit& a, const TestHit& b) {
  if (std::addressof(a.localSpacePoint()) ==
      std::addressof(b.localSpacePoint())) {
    return true;
  }
  if (std::addressof(a.parentBucket()) != std::addressof(b.parentBucket()) ||
      a.layerIdx() != b.layerIdx()) {
    return false;
  }
  using ResidualIdx = CompSpacePointAuxiliaries::ResidualIdx;
  const double dLocY{std::abs(a.localSpacePoint().localPosition().y() -
                              b.localSpacePoint().localPosition().y())};
  const double dSigY{
      std::sqrt(a.covariance()[toUnderlying(ResidualIdx::bending)] +
                b.covariance()[toUnderlying(ResidualIdx::bending)])};
  return dLocY < dSigY;
}
/// @brief Group index, precision flag and phi-only hits of a hit (Config delegates)
std::uint8_t hitGroup(const TestHit& hit) {
  return toUnderlying(hit.parentBucket().station);
}
bool hitIsPrecision(const TestHit& hit) {
  return hit.isStraw();
}
/// The phi-only hits of the region of a hit are those of its bucket, in the
/// global frame: the storage is owned by the bucket, so all the hits of a
/// bucket return the same region
std::span<const TestHit> hitPhiOnlyHits(const TestHit& hit) {
  return hit.parentBucket().phiOnlyHits;
}
/// @brief Seed selector: seeds from middle & outer strip hits. A single,
///         large theta window is used for all the station pairs, since the
///         test probes the pattern building and not the CPU performance.
class TestSeedSelector {
 public:
  /// @brief Default constructor
  explicit TestSeedSelector(const double thetaWindow)
      : m_thetaWindows{filledArray<double, s_nStations>(thetaWindow)} {};
  /// @brief Whether the hit is good for seeding a pattern: strip hits of the
  ///        Middle and Outer stations
  bool goodForSeeding(const TestHit& hit) const {
    return !hit.isStraw() &&
           toStationLayer(hit.parentBucket().station) != StationLayer::Inner;
  }
  /// @brief Return the theta search window(s) for a given hit.
  const std::array<double, s_nStations>& thetaSearchWindow(
      const TestHit& /*hit*/) const {
    return m_thetaWindows;
  }

 private:
  std::array<double, s_nStations> m_thetaWindows{};
};
/// @brief Fill the search entries with the eta hits of all the buckets.
SearchEntries_t buildSearchEntries(
    const std::vector<std::unique_ptr<TestBucket_t>>& buckets) {
  SearchEntries_t entries{};
  for (const auto& bucket : buckets) {
    for (const TestHit& hit : bucket->etaHits) {
      entries.push_back({bucket->sector.sector(),
                         VectorHelpers::theta(hit.localPosition()), &hit});
    }
  }
  return entries;
}
/// @brief Whether two hits are on the same layer of the same bucket
bool sameLayer(const TestHit& a, const TestHit& b) {
  return std::addressof(a.parentBucket()) == std::addressof(b.parentBucket()) &&
         a.layerIdx() == b.layerIdx();
}
/// @brief Check the consistency of a pattern returned by the GPF
///  @return: the broken invariants, empty if the pattern is consistent
std::vector<std::string> brokenInvariants(
    const GlobalPatternFinder_t::OutputPattern& pattern) {
  std::vector<std::string> broken{};
  std::vector<const TestHit*> etaHits{}, phiOnlyHits{};
  for (const auto [group, groupHits] : enumerate(pattern.hitsPerGroup)) {
    for (const TestHit* hit : groupHits) {
      if (toUnderlying(hit->parentBucket().station) != group) {
        broken.emplace_back("hit stored in the wrong group");
      }
      (hit->measuresLoc1() ? etaHits : phiOnlyHits).push_back(hit);
    }
  }
  const auto nPrecision{static_cast<std::size_t>(std::ranges::count_if(
      etaHits, [](const TestHit* hit) { return hit->isStraw(); }))};
  if (nPrecision != pattern.nPrecisionLayers ||
      etaHits.size() - nPrecision != pattern.nTriggerLayers) {
    broken.emplace_back("precision/trigger layer counts differ from the hits");
  }
  for (const auto [i, hitA] : enumerate(etaHits)) {
    for (const TestHit* hitB : std::span{etaHits}.subspan(i + 1)) {
      if (hitA == hitB) {
        broken.emplace_back("eta hit added twice");
      } else if (sameLayer(*hitA, *hitB)) {
        broken.emplace_back("two eta hits on the same layer");
      }
    }
  }
  for (const auto [i, hitA] : enumerate(phiOnlyHits)) {
    if (std::ranges::any_of(etaHits, [hitA](const TestHit* etaHit) {
          return etaHit->measuresLoc0() && sameLayer(*etaHit, *hitA);
        })) {
      broken.emplace_back(
          "phi-only hit on a layer with an eta hit measuring phi");
    }
    for (const TestHit* hitB : std::span{phiOnlyHits}.subspan(i + 1)) {
      if (sameLayer(*hitA, *hitB)) {
        broken.emplace_back("two phi-only hits on the same layer");
      }
    }
  }
  return broken;
}

///////////////////////////////////////////////////////////////////////////////
/// The test
///////////////////////////////////////////////////////////////////////////////
struct TestConfig {
  /// @brief Number of muons per event
  std::size_t nMuonsPerEvent{2};
  /// @brief Beamspot passed to the GPF
  GlobalPatternFinder_t::BeamspotInfo beamSpot{Vector3::Zero(), 20._cm, 1._m};
  /// @brief Half width of the theta search window of the seed selector
  double thetaSearchWindow{3._degree};
  /// @brief A pattern is matched to the muon contributing at least this
  ///  fraction of its hits
  double patternMatchFraction{0.5};
  /// @brief A muon is found if the hit efficiency and the purity of its best
  ///  pattern are at least these values
  double minFoundEfficiency{0.5};
  double minFoundPurity{0.5};
  /// @brief Required fraction of found muons
  double minFoundFraction{0.99};
  /// @brief Required fraction of the muon phi-only hits attached to their
  ///        pattern (the phi-only strips of the other lines crossing the
  ///        chamber compete with them)
  double minPhiOnlyFraction{0.95};
  /// @brief Whether to check the invariants of the found patterns
  bool checkInvariants{true};
  /// @brief Seed of the random number generator
  RandomEngine::result_type seed{1602};
  /// @brief Configuration of the hit generator
  genCfg_t genCfg{};
  /// @brief Configuration of the global pattern finder.
  PatternFinderCfg_t gpfCfg{};
};
struct TestResult {
  /// @brief Fraction of the muons whose pattern was found
  double foundFraction{0.};
  /// @brief Number of patterns not matched to any muon
  std::size_t nFakes{0};
  /// @brief Wall-clock time spent in the test [ms]
  long int time{0};
  /// @brief Mean time spent in the pattern finding per event [us]
  double gpfTime{0.};
  /// @brief Fraction of the phi-only hits of the muons attached to their
  ///        best pattern
  double phiOnlyFraction{0.};
  /// @brief Number of patterns breaking at least one invariant
  std::size_t nBrokenPatterns{0};
};

#define DECLARE_BRANCH(dType, bName) \
  dType bName{};                     \
  outTree->Branch(#bName, &bName);
TestResult runPatternTest(const TestConfig& testCfg, TFile& outFile) {
  auto outTree =
      std::make_unique<TTree>("GlobalPatternFinderTree", "MonitorTree");
  outTree->SetDirectory(nullptr);

  DECLARE_BRANCH(unsigned, event);
  DECLARE_BRANCH(unsigned, nPatterns);
  DECLARE_BRANCH(unsigned, nFakePatterns);
  DECLARE_BRANCH(unsigned, nBkgEtaHits);
  DECLARE_BRANCH(double, gpfTime);

  DECLARE_BRANCH(double, trueE);
  DECLARE_BRANCH(double, trueEta);
  DECLARE_BRANCH(double, truePhi);
  DECLARE_BRANCH(int, trueQ);
  DECLARE_BRANCH(double, trueZ0);
  DECLARE_BRANCH(int, trueSector);
  DECLARE_BRANCH(unsigned, nTrueEtaHits);
  DECLARE_BRANCH(unsigned, nTruePhiOnlyHits);
  DECLARE_BRANCH(unsigned, nTrueStations);

  DECLARE_BRANCH(char, found);
  DECLARE_BRANCH(unsigned, nMatchedPatterns);
  DECLARE_BRANCH(double, efficiency);
  DECLARE_BRANCH(double, purity);
  DECLARE_BRANCH(unsigned, nPatHits);
  DECLARE_BRANCH(unsigned, nPatPrecision);
  DECLARE_BRANCH(unsigned, nPatTrigger);
  DECLARE_BRANCH(unsigned, nPatPhi);
  DECLARE_BRANCH(unsigned, nPatPhiOnly);
  DECLARE_BRANCH(unsigned, nPatPhiOnlyMatched);
  DECLARE_BRANCH(int, patSector);
  DECLARE_BRANCH(double, patTheta);
  DECLARE_BRANCH(double, patPhi);
  DECLARE_BRANCH(double, meanNormRes2);

  genCfg_t genCfgCopy{testCfg.genCfg};
  GlobalPatternFinderHitGen hitGenerator{std::move(genCfgCopy), testCfg.seed};

  const TestSeedSelector selector{testCfg.thetaSearchWindow};
  PatternFinderCfg_t gpfCfgCopy{testCfg.gpfCfg};
  gpfCfgCopy.layerOrder.connect<&layerOrder>();
  gpfCfgCopy.hitOverlap.connect<&hitOverlap>();
  gpfCfgCopy.groupIndex.connect<&hitGroup>();
  gpfCfgCopy.isPrecision.connect<&hitIsPrecision>();
  gpfCfgCopy.phiOnlyHits.connect<&hitPhiOnlyHits>();
  gpfCfgCopy.goodForSeeding.connect<&TestSeedSelector::goodForSeeding>(
      &selector);
  gpfCfgCopy.thetaSearchWindow.connect<&TestSeedSelector::thetaSearchWindow>(
      &selector);
  const GlobalPatternFinder_t finder{
      std::move(gpfCfgCopy),
      getDefaultLogger("GlobalPatternFinder", gpfLogLvl)};

  std::size_t nFound{0}, nFakes{0}, nTruePhiOnly{0}, nMatchedPhiOnly{0},
      nBrokenPatterns{0};
  double totGpfTime{0.};
  const TimePoint_t start = std::chrono::system_clock::now();
  const std::size_t nMuons{testCfg.nMuonsPerEvent};
  ACTS_INFO("Start GlobalPatternFinder test.");

  for (std::size_t evt = 0; evt < nEvents; ++evt) {
    hitGenerator.newEvent();
    event = evt;
    std::vector<MuonTruth> muons{};
    std::vector<unsigned> nEtaHitsPerMuon(nMuons, 0),
        nPhiHitsPerMuon(nMuons, 0);
    std::vector<std::bitset<s_nStations>> stationsPerMuon(nMuons);
    nBkgEtaHits = 0;
    for (std::size_t iMuon = 0; iMuon < nMuons; ++iMuon) {
      hitGenerator.spawnHits(muons.emplace_back(hitGenerator.generateMuon()),
                             static_cast<int>(iMuon));
    }
    /// Truth counts from the hits of all the buckets
    for (const auto& bucket : hitGenerator.buckets()) {
      for (const TestHit& hit : bucket->etaHits) {
        if (hit.muonIdx() >= 0) {
          ++nEtaHitsPerMuon[hit.muonIdx()];
          stationsPerMuon[hit.muonIdx()].set(
              toUnderlying(hit.parentBucket().station));
        } else {
          ++nBkgEtaHits;
        }
      }
      for (const TestHit& hit : bucket->phiOnlyHits) {
        if (hit.muonIdx() >= 0) {
          ++nPhiHitsPerMuon[hit.muonIdx()];
        }
      }
    }
    for (const auto [iMuon, muon] : enumerate(muons)) {
      ACTS_DEBUG("Event " << evt << ", muon " << iMuon << ": E = "
                          << muon.energy / 1._GeV << " GeV, eta = " << muon.eta
                          << ", phi = " << muon.phi / 1._degree
                          << ", q = " << muon.charge << " -> "
                          << nEtaHitsPerMuon[iMuon] << " eta hits, "
                          << nPhiHitsPerMuon[iMuon] << " phi hits.");
    }
    std::vector<GlobalPatternFinder_t::OutputPattern> patterns{};
    SearchEntries_t entries{buildSearchEntries(hitGenerator.buckets())};
    if (!entries.empty()) {
      const TimePoint_t gpfStart = std::chrono::system_clock::now();
      patterns = finder.findPatterns(std::move(entries), testCfg.beamSpot);
      gpfTime = std::chrono::duration<double, std::micro>(
                    std::chrono::system_clock::now() - gpfStart)
                    .count();
      totGpfTime += gpfTime;
    } else {
      ACTS_DEBUG("Event " << evt << ": no eta hits, skipping pattern finding.");
      gpfTime = 0.;
    }
    nPatterns = patterns.size();

    /// Count the hits of each muon in each pattern.
    std::vector<std::vector<unsigned>> nMatched(
        patterns.size(), std::vector<unsigned>(nMuons, 0));
    std::vector<unsigned> nHits(patterns.size(), 0);
    std::vector<int> patternMuon(patterns.size(), -1);
    for (const auto [iPat, pattern] : enumerate(patterns)) {
      if (testCfg.checkInvariants) {
        if (const std::vector<std::string> broken{brokenInvariants(pattern)};
            !broken.empty()) {
          ++nBrokenPatterns;
          for (const std::string& msg : broken) {
            ACTS_ERROR("Event " << evt << ", pattern " << iPat << ": " << msg);
          }
        }
      }
      for (const auto& groupHits : pattern.hitsPerGroup) {
        for (const TestHit* hit : groupHits) {
          /// Only the eta hits: the phi-only hits are counted apart
          if (!hit->measuresLoc1()) {
            continue;
          }
          ++nHits[iPat];
          if (hit->muonIdx() >= 0) {
            ++nMatched[iPat][hit->muonIdx()];
          }
        }
      }
      const auto maxIt{std::ranges::max_element(nMatched[iPat])};
      if (maxIt != nMatched[iPat].end() &&
          *maxIt >= testCfg.patternMatchFraction * nHits[iPat]) {
        patternMuon[iPat] = static_cast<int>(maxIt - nMatched[iPat].begin());
      }
    }
    nFakePatterns = std::ranges::count(patternMuon, -1);
    nFakes += nFakePatterns;

    for (const auto [iMuon, muon] : enumerate(muons)) {
      trueE = muon.energy / 1._GeV;
      trueEta = muon.eta;
      truePhi = muon.phi / 1._degree;
      trueQ = muon.charge;
      trueZ0 = muon.z0;
      trueSector = TestSector{muon.phi}.sector();
      nTrueEtaHits = nEtaHitsPerMuon[iMuon];
      nTruePhiOnlyHits = nPhiHitsPerMuon[iMuon];
      nTrueStations = stationsPerMuon[iMuon].count();
      nMatchedPatterns = std::ranges::count(patternMuon, iMuon);

      /// Select the pattern with the most hits of the muon
      std::optional<std::size_t> bestPattern{};
      for (std::size_t iPat = 0; iPat < patterns.size(); ++iPat) {
        if (nMatched[iPat][iMuon] > 0 &&
            (!bestPattern ||
             nMatched[iPat][iMuon] > nMatched[*bestPattern][iMuon])) {
          bestPattern = iPat;
        }
      }

      if (bestPattern) {
        const unsigned bestMatched{nMatched[*bestPattern][iMuon]};
        nPatHits = nHits[*bestPattern];
        efficiency = nTrueEtaHits > 0 ? 1. * bestMatched / nTrueEtaHits : 0.;
        purity = nPatHits > 0 ? 1. * bestMatched / nPatHits : 0.;
        found = static_cast<char>(efficiency >= testCfg.minFoundEfficiency &&
                                  purity >= testCfg.minFoundPurity);
        nFound += found;

        const auto& pattern{patterns[*bestPattern]};
        nPatPrecision = pattern.nPrecisionLayers;
        nPatTrigger = pattern.nTriggerLayers;
        nPatPhi = pattern.nPhiLayers;
        nPatPhiOnly = 0;
        nPatPhiOnlyMatched = 0;
        for (const auto& groupHits : pattern.hitsPerGroup) {
          for (const TestHit* hit : groupHits) {
            if (hit->measuresLoc1()) {
              continue;
            }
            ++nPatPhiOnly;
            nPatPhiOnlyMatched += hit->muonIdx() == static_cast<int>(iMuon);
          }
        }
        patSector = pattern.sector.sector();
        patTheta = pattern.patTheta / 1._degree;
        patPhi = pattern.patPhi / 1._degree;
        meanNormRes2 = pattern.meanNormResidual2;
      } else {
        nPatHits = 0u;
        efficiency = 0.;
        purity = 0.;
        found = 0;

        nPatPrecision = nPatTrigger = nPatPhi = nPatPhiOnly = 0;
        nPatPhiOnlyMatched = 0;
        patSector = -1;
        patTheta = patPhi = meanNormRes2 = -999.;
      }
      if (!static_cast<bool>(found)) {
        ACTS_DEBUG("Event " << evt << ": muon " << iMuon << " with eta "
                            << trueEta << " and " << nTrueEtaHits
                            << " eta hits not found. Efficiency: " << efficiency
                            << ", purity: " << purity);
      }
      nTruePhiOnly += nTruePhiOnlyHits;
      nMatchedPhiOnly += nPatPhiOnlyMatched;
      outTree->Fill();
    }
  }

  const TimePoint_t end = std::chrono::system_clock::now();
  TestResult result{};
  result.time =
      std::chrono::duration_cast<std::chrono::milliseconds>(end - start)
          .count();
  result.foundFraction = static_cast<double>(nFound) / (nEvents * nMuons);
  result.nFakes = nFakes;
  result.gpfTime = totGpfTime / nEvents;
  result.phiOnlyFraction =
      nTruePhiOnly > 0 ? static_cast<double>(nMatchedPhiOnly) / nTruePhiOnly
                       : 0.;
  result.nBrokenPatterns = nBrokenPatterns;
  outFile.WriteObject(outTree.get(), outTree->GetName());
  ACTS_INFO("Test finished. Found "
            << nFound << "/" << nEvents * nMuons << " muons, " << nFakes
            << " patterns not matched to any muon. Attached " << nMatchedPhiOnly
            << "/" << nTruePhiOnly << " phi-only hits of the muons. It took "
            << result.time << " ms, pattern finding: " << result.gpfTime
            << " us/event.");
  return result;
}
#undef DECLARE_BRANCH


BOOST_AUTO_TEST_SUITE(GlobalPatternFinderTestSuite)

BOOST_AUTO_TEST_CASE(MuonPatternFinding) {
  auto outFile =
      std::make_unique<TFile>("GlobalPatternFinderTest.root", "RECREATE");
  const TestConfig testCfg{};
  const TestResult result{runPatternTest(testCfg, *outFile)};
  BOOST_CHECK_GE(result.foundFraction, testCfg.minFoundFraction);
  BOOST_CHECK_GE(result.phiOnlyFraction, testCfg.minPhiOnlyFraction);
  BOOST_CHECK_EQUAL(result.nBrokenPatterns, 0u);
}

/// @brief The GPF assumes that the layer index of the hits increases strictly
///        along the local z-axis and is the same for all the hits of a layer
BOOST_AUTO_TEST_CASE(HitGeneratorLayerIndex) {
  GlobalPatternFinderHitGen hitGenerator{genCfg_t{}, 1602};
  std::size_t nPairs{0}, nBadPairs{0};
  for (int iMuon = 0; iMuon < 100; ++iMuon) {
    hitGenerator.newEvent();
    hitGenerator.spawnHits(hitGenerator.generateMuon(), iMuon);
    for (const auto& bucket : hitGenerator.buckets()) {
      std::vector<const TestHit*> hits{};
      for (const TestHit& hit : bucket->etaHits) {
        hits.push_back(&hit);
      }
      for (const TestHit& hit : bucket->phiOnlyHits) {
        hits.push_back(&hit);
      }
      for (const TestHit* hitAPtr : hits) {
        for (const TestHit* hitBPtr : hits) {
          if (hitAPtr == hitBPtr) {
            continue;
          }
          const TestHit& hitA{*hitAPtr};
          const TestHit& hitB{*hitBPtr};
          ++nPairs;
          const double dZ{hitB.localSpacePoint().localPosition().z() -
                          hitA.localSpacePoint().localPosition().z()};
          const bool good{std::abs(dZ) < 1._um
                              ? hitA.layerIdx() == hitB.layerIdx()
                              : (dZ > 0.) ==
                                    (hitA.layerIdx() < hitB.layerIdx())};
          if (!good) {
            ++nBadPairs;
            ACTS_ERROR("Layer indices "
                       << static_cast<int>(hitA.layerIdx()) << " and "
                       << static_cast<int>(hitB.layerIdx())
                       << " for hits at a local distance " << dZ << " along z");
          }
        }
      }
    }
  }
  BOOST_CHECK_GT(nPairs, 0u);
  BOOST_CHECK_EQUAL(nBadPairs, 0u);
}

/// @brief The GPF constructor rejects configurations without the required delegates
BOOST_AUTO_TEST_CASE(ConfigValidation) {
  auto makeFinder = [](PatternFinderCfg_t cfg) {
    return GlobalPatternFinder_t{
        std::move(cfg), getDefaultLogger("GlobalPatternFinder", gpfLogLvl)};
  };
  const TestSeedSelector selector{3._degree};
  PatternFinderCfg_t cfg{};
  BOOST_CHECK_THROW(makeFinder(cfg), std::invalid_argument);
  cfg.layerOrder.connect<&layerOrder>();
  BOOST_CHECK_THROW(makeFinder(cfg), std::invalid_argument);
  cfg.groupIndex.connect<&hitGroup>();
  cfg.isPrecision.connect<&hitIsPrecision>();
  BOOST_CHECK_THROW(makeFinder(cfg), std::invalid_argument);
  cfg.goodForSeeding.connect<&TestSeedSelector::goodForSeeding>(&selector);
  BOOST_CHECK_THROW(makeFinder(cfg), std::invalid_argument);
  cfg.thetaSearchWindow.connect<&TestSeedSelector::thetaSearchWindow>(
      &selector);
  /// The hit overlap and the phi-only hits are optional
  BOOST_CHECK_NO_THROW(makeFinder(cfg));
  cfg.phiOnlyHits.connect<&hitPhiOnlyHits>();
  BOOST_CHECK_NO_THROW(makeFinder(cfg));
}

/// GlobalHit: the four vectors transformed with the bucket transform, the space point and its bucket kept
BOOST_AUTO_TEST_CASE(GlobalHitConversion) {
  TestBucket_t bucket{};
  bucket.push_back(std::make_shared<FitTestSpacePoint>(
      Vector3{10._mm, 20._mm, 30._mm}, 5._mm, 0.1_mm));
  const FitTestSpacePoint& local{*bucket.front()};
  Transform3 trf{Transform3::Identity()};
  trf.rotate(AngleAxis3{30._degree, Vector3::UnitZ()});
  trf.pretranslate(Vector3{1._m, 2._m, 3._m});
  const v2::GlobalHit<TestBucket_t> hit{local, bucket, trf, 4u, 2u};
  BOOST_CHECK(hit.position.isApprox(trf * local.localPosition()));
  BOOST_CHECK(hit.sensorDirection.isApprox(trf.linear() * local.sensorDirection()));
  BOOST_CHECK(hit.toNextSensor.isApprox(trf.linear() * local.toNextSensor()));
  BOOST_CHECK(hit.planeNormal.isApprox(trf.linear() * local.planeNormal()));
  BOOST_CHECK(hit.hit == &local);
  BOOST_CHECK(hit.bucket == &bucket);
  BOOST_CHECK_EQUAL(hit.group, 4u);
  BOOST_CHECK_EQUAL(hit.layer, 2u);
}

BOOST_AUTO_TEST_SUITE_END()

}  // namespace ActsTests
