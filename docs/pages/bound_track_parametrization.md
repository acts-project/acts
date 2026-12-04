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
