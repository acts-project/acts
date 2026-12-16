@page bound_track_parametrization Bound track parametrization

# Canonical direction Jacobians {#canonical-direction-jacobians}

The canonical direction coordinates @f$(\phi,\theta)@f$ give the global unit
vector @f$\vec d=(\cos\phi\sin\theta,\,\sin\phi\sin\theta,\,\cos\theta)@f$.
Differentiating each component gives the forward Jacobian. Its columns
correspond to azimuth and polar angle, respectively.

@f[
J = \frac{\partial \vec d}{\partial(\phi,\theta)} =
\begin{bmatrix}
-\sin\phi\sin\theta & \cos\phi\cos\theta \\
 \cos\phi\sin\theta & \sin\phi\cos\theta \\
 0 & -\sin\theta
\end{bmatrix}.
@f]

Away from the poles, the two columns are orthogonal tangent vectors of lengths
@f$\sin\theta@f$ and @f$1@f$. Projecting a Cartesian displacement onto each
column and dividing by its squared length recovers the angular displacement.
This gives the inverse direction Jacobian evaluated at a unit vector,

@f[
K = (J^T J)^{-1}J^T =
\begin{bmatrix}
-\sin\phi/\sin\theta & \cos\phi/\sin\theta & 0 \\
 \cos\phi\cos\theta & \sin\phi\cos\theta & -\sin\theta
\end{bmatrix}.
@f]

For a nonzero Cartesian input @f$\vec v@f$, evaluate @f$K@f$ at
@f$\vec d=\vec v/\|\vec v\|@f$. Normalization projects the displacement
onto the tangent plane and divides it by @f$\|\vec v\|@f$. Since
@f$K\vec d=0@f$, the derivative with respect to @f$\vec v@f$ is simply
@f$K/\|\vec v\|@f$.

At either pole, changing azimuth leaves the direction fixed. The first column
of @f$J@f$ vanishes and @f$K@f$ is undefined. The unit-direction inverse
@ref Acts::BoundParametrization::directionCoordinatesJacobianFromUnitDirection returns @ref Acts::BoundParametrizationError::SingularDirection
when the transverse fraction @f$\sin\theta@f$ is at or below the configured threshold.

When folding angles back into their canonical ranges, use the
@ref Acts::BoundParametrization::canonicalizationJacobian "canonicalization Jacobian"
to express the covariance in the new basis.

At an exact pole with already-canonical angles, state-and-covariance
canonicalization preserves the stored basis, including all covariance cross
terms. The canonicalization Jacobian is still undefined there. If the input
angles require wrapping or folding onto a pole, covariance canonicalization
returns @ref Acts::BoundParametrizationError::UndefinedCanonicalization.

# Telescope coordinates

By default, `dir0` is global phi and `dir1` is global theta. A plane can
instead select @ref Acts::BoundParametrization::telescope. Its spherical axes
point along global `(Y, Z, X)`, so a track along global +Z has stored angles
`(π/2, π/2)` and physical polar angle zero. The chart poles lie along global ±X.
In the telescope example, set `TelescopeDetector.Config.useTelescopeChart` to
`True` for the sensitive planes and the detector's seed/target reference planes.
To seed an axial track with covariance from Python, obtain its plane with
`detector.getReferenceSurface(...)` and call
`acts.BoundTrackParameters.create(gctx, plane, pos4, direction, qOverP, cov, particleHypothesis)`.
Supply `cov` in that plane's bound coordinates.

# Surface Jacobians and transport

Surface Jacobians use the direction coordinates selected by
@ref Acts::Surface::boundParametrization. Covariance transport maps the source
basis through free coordinates into the destination basis and accounts for
the change in path length.
Both direction frames stay fixed
in global space under alignment. Curvilinear transport in the Cartesian steppers inherits the last
bound anchor's chart and attaches it to the synthesized reference plane.

The telescope option currently applies to in-memory reconstruction. Persisting a
rotated bound vector or covariance requires recording its chart separately.
The example truth smearing algorithm and ROOT track summary/state writers
require global spherical angles for their fitted angular resolutions or pulls.
They report an error when given telescope parameters for those calculations.

@ref Acts::Surface::freeToBoundJacobian "Surface inverse Jacobians" and
@ref Acts::Surface::alignmentToBoundDerivative "alignment derivatives" return
@ref Acts::Result "Result" for chart-domain failures. The covariance engines,
steppers (including curvilinear transport), material interactions and final
propagation results propagate those errors. Exactly axial canonical directions
return @ref Acts::BoundParametrizationError::SingularDirection when an inverse
derivative is required. Value-only transport remains available without a
covariance. The transport path introduces no additional conditioning cutoff;
use @ref Acts::BoundParametrization::directionCoordinatesJacobianFromUnitDirection for an
explicit threshold. Normalized-direction Jacobians avoid normalization and
angle reconstruction in the propagation path.

Callers of `freeToBoundJacobian`, `alignmentToBoundDerivative`, and
`transportToCurvilinear` must check `.ok()` before accessing the returned
matrix. The covariance engines return `Result<void>` and preserve their inputs
on chart-domain failure. Sympy also retains its scaled Jacobian and accumulated
material effects on failure. Multi-component transport reports a component
failure immediately; earlier components may already have been transported.

The public extension API consists of the mathematical operations on
@ref Acts::BoundParametrization, the surface Jacobians, and the operations
required by @ref Acts::Concepts::CommonStepper and the other stepper concepts.
Custom surface Jacobians must agree with
@ref Acts::Surface::boundParametrization and propagate inverse-derivative
failures through @ref Acts::Result. The unit-direction derivative methods are
supported primitives for custom surfaces and steppers; their normalized-input
preconditions avoid redundant work in transport.

The covariance and Jacobian engines in `Acts::detail`, including their Sympy
implementations, are internal helpers under the @ref versioning "API policy".
Their installed headers allow use by template implementations but do not make
them public API. Custom steppers can implement the public contract without
using these engines. Parametrization storage and dispatch are also private.

# Reference trajectories

@ref Acts::Experimental::ReferenceTrajectoryBuilder::filter uses each surface's
parametrization to form the filtered correction relative to the original
reference prediction. Transported predictions are canonicalized together with
their covariance; the stored transport Jacobian is transformed into that same
prediction basis for smoothing. Phi wrapping therefore does not introduce a
spurious full-turn correction into subsequent transport. Undefined
canonicalization at an exact pole returns an error before replacing that
prediction. Earlier states may already have been filtered.
The filter consumes the stored reference predictions, so rebuild the reference
trajectory before filtering again. It remains a local linear approximation:
large direction changes require rebuilding the reference transport Jacobians.

# Gaussian mixtures

Mixture merging remains explicitly canonical-only. GSF, bremsstrahlung CKF,
@ref Acts::MultiComponentBoundTrackParameters::merge and the KL-distance reducers
pass the geometry context through to the surface's bound parametrization.
The existing circular global-phi mean, linear theta mean, periodic local
coordinates on discs/cylinders, and mixture covariance calculation are unchanged.
Selecting the largest-weight component also retains the existing mean-based
mixture covariance. Weight-only pruning and q/p-only KL distances do not interpret
direction coordinates.

The circular-mean implementation checks for global-spherical support before
interpreting the direction slots. An unsupported parametrization throws a
`std::system_error` with @ref Acts::GsfError::UnsupportedBoundParametrization and
the surface identifier. The multi-stepper also checks the chart when it
consumes a bound state. Custom mixture-reducer callbacks now take
`const GeometryContext&` as their first argument; parameter merging takes
`merge(gctx, method)`.

# Global chi-square fitting

@ref Acts::Experimental::Gx2Fitter explicitly requires canonical
global-spherical bound coordinates. It checks the initial state and each bound
state it creates for measurements, valid scattering material, or stored holes.
Surfaces merely traversed without creating a bound state are not checked.
Standalone equation assembly checks the stored states it consumes as well.
Unsupported interpretation throws `std::system_error` with
@ref Acts::Experimental::GlobalChiSquareFitterError::UnsupportedBoundParametrization
and the surface identifier; it is not treated as a missing measurement.

GX2F measurement residuals use the surface parametrization before projection
into the measurement basis. Its scattering model remains canonical-specific:
linear phi/theta kicks, inverse phi variance weighted by `sin(theta)^2`, and explicit
phi/theta derivative columns are a coupled model. These operations and the
raw fit-parameter updates have not been generalized or given covariance-aware
branch changes. Supporting alternative coordinates requires
updating that model consistently, rather than just replacing its angle addition.

# Steppers

@ref Acts::AtlasStepper also remains explicitly canonical-only because its
internal direction derivatives are written in phi/theta coordinates. It checks
the surface before initialization, bound updates, bound parameter extraction,
and bound covariance transport, including the path without covariance.
An unsupported parametrization throws `std::system_error` with
@ref Acts::AtlasStepperError::UnsupportedBoundParametrization and the surface
identifier before modifying the stepper state. Free Cartesian updates and
canonical curvilinear output do not consume a configurable bound interpretation.
These checks concern requested bound operations, not surfaces merely traversed
by navigation.

@ref Acts::Experimental::RiddersStepper forms its numerical transport residuals
using the destination surface's parametrization, including periodic direction
differences. Its perturbation generation and finite-difference algorithm are
unchanged.

# Measurement selection

@ref Acts::MeasurementSelector::select now takes the bound parametrization of
the candidates' common surface as its first argument, i.e.
`select(parametrization, candidates, isOutlier, logger)`. The caller resolves
it with `surface.boundParametrization(gctx)`; the selector does not look it up
itself. The measurement-selector delegate in @ref Acts::TrackStateCreator
resolves it once per surface from the bound state's reference surface and
passes it on; custom selector callbacks must accept a
`const BoundParametrization&` in place of the geometry context. Selection uses
this parametrization for physical theta and measurement residuals, including
direction measurements across the phi seam. Non-finite candidates are rejected before evaluating these residuals.

# Nonlinear free-to-bound correction

The optional nonlinear free-to-bound correction averages sigma-point offsets
relative to the nominal bound point using the surface parametrization. It uses
periodic residuals for covariance and canonicalizes the resulting mean and
covariance together. This avoids artificial spreads at the phi seam while
retaining the existing local sigma-point approximation and weights. If the
corrected covariance basis is undefined, correction falls back to nominal
transport through its existing optional-result interface. Broad distributions
spanning direction singularities remain outside this local approximation.

# Algorithm support

The telescope proof of concept exercises plane-to-plane and curvilinear
transport, Kalman filtering, RTS smoothing, and pointwise material noise.

| Path | Current status |
| --- | --- |
| Kalman update, RTS and MBF smoothing | Surface-selected residuals and covariance-aware canonicalization |
| Reference-trajectory filtering | Surface-selected reference residuals and consistent prediction covariance/Jacobians |
| Eigen, straight-line, helix and Sympy steppers | Surface conversions and shared/generated transport engines |
| Multi-stepper transport | Explicit canonical-only checks for component states |
| Ridders | Surface-selected numerical residuals; existing perturbation algorithm |
| GSF and bremsstrahlung CKF merging | Context-aware entry points with explicit canonical-only checks |
| GX2F | Surface-selected measurement residuals; explicitly canonical scattering model and raw fit updates |
| AtlasStepper | Explicit canonical-only checks at bound entry points |
| CKF measurement selection | Uses the surface parametrization for physical theta and periodic measurement residuals |
| Optional nonlinear free-to-bound correction | Surface-selected local sigma-point residuals and covariance-aware canonicalization |

The explicit unsupported-configuration exceptions from mixture merging, GX2F,
and AtlasStepper escape the fitting and component-discard paths. The example
framework logs the exception message and rethrows it. Existing numerical domain
failures retain their `Result` handling; these are distinct from unsupported
configurations. The telescope tests exercise AtlasStepper rejection on binding,
mixed-chart covariance transport and filtering, and a rigidly rotated canonical
control for the axial telescope fit.

# Material effects

Pointwise material physics computes a projected scattering variance independently
of the direction coordinates. A separate mapping produces the direction-noise
block, with a direct diagonal calculation for the canonical spherical convention.
Reference-trajectory rebuilding uses the reference surface's parametrization for
this mapping. Pointwise material updates require callers to supply the active
covariance anchor's parametrization separately from the material surface.
Generic material interaction uses the curvilinear interpretation. KF and GSF
use the bound surface interpretation. CKF retains the curvilinear interpretation
for skipped scattering-only states. In telescope geometry, recorded states
and energy-loss updates use the physical slab plane as their covariance anchor.
At a skipped plane's direction pole, the stepper uses the incident chart
with the slab's position axes. The material helper neither selects an interpretation nor performs
an additional covariance transport. Noise addition updates the full direction block and q/p variance directly.
Noise removal subtracts the requested increment in full and checks the complete
covariance, including correlations with other coordinates. An invalid result
returns @ref Acts::MaterialInteractionError::InvalidCovarianceAfterNoiseRemoval
without changing momentum or covariance; no variances are clamped. Only removal
checks positivity: an unscaled in-place Cholesky factorization of a scratch matrix handles
positive-definite results first. Difficult cases retain the diagonally scaled
Cholesky check and eigenvalue fallback using a relative tolerance of
64 machine epsilons for semidefinite boundaries. Addition stays inline.
The `ActsBenchmarkMaterialCovariance` target compares these paths with the
legacy diagonal update and includes material-physics and noise-mapping work. Legacy
@ref Acts::MaterialInteraction::sigmaPhi2 and
@ref Acts::MaterialInteraction::sigmaTheta2 remain global angular diagnostics;
nonzero scattering at a global pole has infinite phi variance.

# Kalman updates and smoothing

The updater delegates of the Kalman fitter and CKF
(`KalmanFitterExtensions::Updater`), the GSF (`GsfExtensions::Updater`),
GX2F (`Experimental::Gx2FitterExtensions::Updater`) and
`Experimental::ReferenceTrajectoryBuilder::Updater` take the bound
parametrization of the track state's reference surface after the geometry
context:
`Result<void>(const GeometryContext&, const BoundParametrization&,
TrackStateProxy, const Logger&)`. The fitter, which knows the surface, resolves
it once per surface and passes it on. Custom updaters must accept the extra
parameter; the geometry context is still passed.

@ref Acts::GainMatrixUpdater uses the passed bound parametrization; debug
builds assert that it matches the track state's reference surface in the
supplied geometry context. It forms the
measurement innovation using coordinate differences and evaluates chi2 in the
original measurement basis. Parameters and covariance are canonicalized together,
so folding theta also changes its covariance cross terms. Both the standard
and Joseph covariance updates use this transformation.

@ref Acts::GainMatrixSmoother uses the destination state's parametrization for
the smoothed-minus-predicted residual and the source state's parametrization
for the corrected values and covariance. Its single-step `calculate` API now
requires a geometry context. States without a reference surface retain the
canonical global-spherical interpretation. Undefined canonicalization at an
exact pole returns a failed Result. The updater preserves filtered values,
covariance and chi2 on failure; the smoother preserves the failing state's
values, but later states may already have been smoothed.

@ref Acts::MbfSmoother also uses surface-resolved residuals and canonicalizes
smoothed parameters and covariance together. Its backward information recursion
includes the forward update's canonicalization Jacobian, since backward
information is expressed in the filtered basis while measurement residuals and
the transport Jacobian use the predicted basis. Singular canonicalization and
nonfinite recursion results stop smoothing with an error. States already
processed may retain their smoothed results; earlier states are not visited.
