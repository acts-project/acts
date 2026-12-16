// This file is part of the ACTS project.
//
// Copyright (C) 2016 CERN for the benefit of the ACTS project
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#pragma once

#include "Acts/EventData/BoundTrackParameters.hpp"
#include "Acts/EventData/SubspaceHelpers.hpp"
#include "Acts/Geometry/GeometryContext.hpp"
#include "Acts/Utilities/Histogram.hpp"
#include "Acts/Utilities/Logger.hpp"
#include "ActsExamples/EventData/SimParticle.hpp"

#include <map>
#include <memory>
#include <string>
#include <vector>

namespace ActsExamples {

/// Tools to make hists to show residual, i.e. smoothed_parameter -
/// truth_parameter, and pull, i.e. (smoothed_parameter -
/// truth_parameter)/smoothed_paramter_error, of bound track parameters
class ResPlotTool {
 public:
  using AxisVariant = Acts::Experimental::AxisVariant;
  using BoostRegularAxis = Acts::Experimental::BoostRegularAxis;
  using Histogram1 = Acts::Experimental::Histogram1;
  using Histogram2 = Acts::Experimental::Histogram2;
  using Histogram3 = Acts::Experimental::Histogram3;

  /// @brief Nested configuration struct
  struct Config {
    /// Track parameter names, one per bound parameter.
    ///
    /// Empty by default because the first two depend on the surface the
    /// parameters are expressed on: `d0`/`z0` on a perigee, `loc0`/`loc1` on
    /// a sensor. The caller has to fill them in.
    std::vector<std::string> paramNames;

    std::string qOverPtName = "qopt";
    std::string relQoverPtName = "qopt_rel";

    /// Binning info for variables
    std::map<std::string, AxisVariant> varBinning = {
        {"Eta", BoostRegularAxis(40, -4, 4, "#eta")},
        {"Phi", BoostRegularAxis(40, -std::numbers::pi, std::numbers::pi,
                                 "#phi [rad]")},
        {"Pt", BoostRegularAxis(40, 0, 100, "pT [GeV/c]")},
        {"Pull", BoostRegularAxis(100, -5, 5, "pull")},
        {"Residual_d0", BoostRegularAxis(100, -0.5, 0.5, "r_{d0} [mm]")},
        {"Residual_z0", BoostRegularAxis(100, -0.5, 0.5, "r_{z0} [mm]")},
        {"Residual_loc0", BoostRegularAxis(100, -0.5, 0.5, "r_{loc0} [mm]")},
        {"Residual_loc1", BoostRegularAxis(100, -0.5, 0.5, "r_{loc1} [mm]")},
        {"Residual_phi", BoostRegularAxis(100, -0.01, 0.01, "r_{#phi} [rad]")},
        {"Residual_theta",
         BoostRegularAxis(100, -0.01, 0.01, "r_{#theta} [rad]")},
        {"Residual_qop", BoostRegularAxis(100, -0.1, 0.1, "r_{q/p} [c/GeV]")},
        {"Residual_t", BoostRegularAxis(100, -100, 100, "r_{t} [mm/c]")},
        {"Residual_qopt", BoostRegularAxis(100, -0.1, 0.1, "r_{q/pT} [c/GeV]")},
        {"Residual_qopt_rel",
         BoostRegularAxis(100, -0.1, 0.1, "r_{rel q/pT} [%]")}};
  };

  /// Quantities the histograms are binned in. Each `fill` overload derives
  /// them from its own inputs to avoid lossy conversions.
  struct Binning {
    double eta;
    double phi;
    double pt;
  };

  /// @param cfg Configuration struct
  /// @param level Message level declaration
  ResPlotTool(const Config& cfg, Acts::Logging::Level lvl);

  /// @param gctx the geometry context
  /// @param truthParticle the truth particle
  /// @param fittedParamters the fitted parameters at perigee surface
  void fill(const Acts::GeometryContext& gctx,
            const SimParticleState& truthParticle,
            const Acts::BoundTrackParameters& fittedParamters);

  /// Use the canonical global-spherical interpretation.
  void fill(const Acts::BoundTrackParameters& truthParameters,
            const Acts::BoundTrackParameters& fittedParameters) {
    fill(Acts::BoundParametrization::globalSpherical(), truthParameters,
         fittedParameters);
  }

  /// Fill from truth parameters on the same surface as the fitted ones.
  ///
  /// @param gctx the geometry context of the parameters
  /// @param truthParameters the truth bound parameters
  /// @param fittedParameters the fitted parameters
  void fill(const Acts::GeometryContext& gctx,
            const Acts::BoundTrackParameters& truthParameters,
            const Acts::BoundTrackParameters& fittedParameters);

  /// Fill the residual and pull of a subset of the bound parameters.
  ///
  /// For references that constrain only part of the parameters, e.g. a
  /// measurement. Parameters outside @p subspace are left untouched, and the
  /// derived `q/pT` histograms are never filled since they need theta and
  /// q/p.
  ///
  /// @param binning the quantities to bin the histograms in
  /// @param subspace the bound parameters to fill
  /// @param residuals the residual per bound index; only @p subspace is read
  /// @param residualCovariance the covariance of @p residuals; only the
  ///        diagonal entries of @p subspace are read
  void fill(const Binning& binning,
            const Acts::VariableBoundSubspaceHelper& subspace,
            const Acts::BoundVector& residuals,
            const Acts::BoundMatrix& residualCovariance);

  const std::map<std::string, Histogram1>& res() const { return m_res; }
  const std::map<std::string, Histogram2>& resVsEta() const {
    return m_resVsEta;
  }
  const std::map<std::string, Histogram2>& resVsPt() const { return m_resVsPt; }
  const std::map<std::string, Histogram3>& resVsEtaPhi() const {
    return m_resVsEtaPhi;
  }
  const std::map<std::string, Histogram3>& resVsEtaPt() const {
    return m_resVsEtaPt;
  }
  const std::map<std::string, Histogram1>& pull() const { return m_pull; }
  const std::map<std::string, Histogram2>& pullVsEta() const {
    return m_pullVsEta;
  }
  const std::map<std::string, Histogram2>& pullVsPt() const {
    return m_pullVsPt;
  }
  const std::map<std::string, Histogram3>& pullVsEtaPhi() const {
    return m_pullVsEtaPhi;
  }
  const std::map<std::string, Histogram3>& pullVsEtaPt() const {
    return m_pullVsEtaPt;
  }

 private:
  void fill(const Acts::BoundParametrization& parametrization,
            const Acts::BoundTrackParameters& truthParameters,
            const Acts::BoundTrackParameters& fittedParameters);

  Config m_cfg;

  std::unique_ptr<const Acts::Logger> m_logger;

  /// Residual distribution
  std::map<std::string, Histogram1> m_res;
  /// Residual vs eta scatter plot
  std::map<std::string, Histogram2> m_resVsEta;
  /// Residual vs pT scatter plot
  std::map<std::string, Histogram2> m_resVsPt;
  /// Residual vs eta-phi scatter plot
  std::map<std::string, Histogram3> m_resVsEtaPhi;
  /// Residual vs eta-pT scatter plot
  std::map<std::string, Histogram3> m_resVsEtaPt;

  /// Pull distribution
  std::map<std::string, Histogram1> m_pull;
  /// Pull vs eta scatter plot
  std::map<std::string, Histogram2> m_pullVsEta;
  /// Pull vs pT scatter plot
  std::map<std::string, Histogram2> m_pullVsPt;
  /// Pull vs eta-phi scatter plot
  std::map<std::string, Histogram3> m_pullVsEtaPhi;
  /// Pull vs eta-pT scatter plot
  std::map<std::string, Histogram3> m_pullVsEtaPt;

  void fill(const Acts::BoundVector& truthVector, const Binning& binning,
            double truthCharge, double truthAbsCharge,
            const Acts::BoundTrackParameters& fittedParameters);

  void fillResidual(const std::string& paramName, double residual,
                    double truthEta, double truthPhi, double truthPt);
  void fillPull(const std::string& paramName, double pull, double truthEta,
                double truthPhi, double truthPt);

  const Acts::Logger& logger() const { return *m_logger; }
};

}  // namespace ActsExamples
