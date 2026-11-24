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
Only canonical global-spherical coordinates are currently supported.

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
by navigation. Alternative-parametrization rejection tests remain deferred.

@ref Acts::Experimental::RiddersStepper forms its numerical transport residuals
using the destination surface's parametrization, including periodic direction
differences. Its perturbation generation and finite-difference algorithm are
unchanged.

# Nonlinear free-to-bound correction

The optional nonlinear free-to-bound correction averages sigma-point offsets
relative to the nominal bound point using the surface parametrization. It uses
periodic residuals for covariance and canonicalizes the resulting mean and
covariance together. This avoids artificial spreads at the phi seam while
retaining the existing local sigma-point approximation and weights. If the
corrected covariance basis is undefined, correction falls back to nominal
transport through its existing optional-result interface. Broad distributions
spanning direction singularities remain outside this local approximation.

# Material effects

Pointwise material physics computes a projected scattering variance independently
of the direction coordinates. A separate mapping produces the direction-noise
block, with a direct diagonal calculation for the canonical spherical convention.
Reference-trajectory rebuilding uses the reference surface's parametrization for
this mapping. Pointwise material updates require callers to supply the active
covariance anchor's parametrization separately from the material surface.
Generic material interaction uses the curvilinear interpretation. KF and GSF
use the bound surface interpretation. CKF retains the curvilinear interpretation
for material-only transport until rebinding or a filtered-state update changes
the anchor. The material helper neither selects an interpretation nor performs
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

@ref Acts::MbfSmoother also uses surface-resolved residuals and canonicalizes
smoothed parameters and covariance together. Its backward information recursion
includes the forward update's canonicalization Jacobian, since backward
information is expressed in the filtered basis while measurement residuals and
the transport Jacobian use the predicted basis. Singular canonicalization and
nonfinite recursion results stop smoothing with an error. States already
processed may retain their smoothed results; earlier states are not visited.
The supported interpretation remains canonical global spherical coordinates.
