@defgroup vertexing Vertexing
@brief Algorithms and data structures for vertex reconstruction

@ref Acts::IVertexFinder accepts a per-call @ref Acts::VertexingOptions object.
Set @ref Acts::VertexingOptions::seedReference to supply a reference position
and covariance for finding vertex candidates. For example, the beam spot can
guide seeding while the tracks determine the fitted position.
@ref Acts::ZScanVertexFinder::Config::useReferenceForImpactParameters controls
whether ZScan calculates track impact parameters relative to that reference.

Set @ref Acts::VertexingOptions::fitConstraint to supply an external position
and covariance prior for the fit. The prior can differ from the seeding
reference. For a seed-derived prior with @ref Acts::AdaptiveMultiVertexFinder,
enable @ref Acts::AdaptiveMultiVertexFinder::Config::useSeedPrior when
constructing the finder. Each call then uses the covariance supplied by each
seed and requires an empty external prior.

When calling @ref Acts::AdaptiveMultiVertexFitter directly, put each prior in
@ref Acts::VertexFitCandidate::constraint in the @ref Acts::VertexFitProblem.
Pass the geometry context, magnetic field context, and fitter cache to the fit.
