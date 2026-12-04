@defgroup vertexing Vertexing
@brief Algorithms and data structures for vertex reconstruction

@section vertexing_seeder_migration Migrating vertex seeders

Custom seeders implement Acts::IVertexSeeder. Implement `seed()` with
Acts::VertexSeedingOptions and keep per-event data in the state returned by
`makeState()`. Cached seeders use `setTracksToRemove()` to update that state
between calls. Pass a `std::shared_ptr<const Acts::IVertexSeeder>` to the
iterative or adaptive multi-vertex finder configuration.

To migrate an existing direct seeder call and preserve its reference, pass the
contexts and reference vertex from the finder options.

@code{.cpp}
auto state = seeder->makeState(options.magFieldContext);
Acts::VertexSeedingOptions seedOptions{
    options.geoContext, options.magFieldContext, &options.constraint};
auto seeds = seeder->seed(tracks, seedOptions, state);
@endcode

Each seed carries a four-position and optional covariance. Omit the reference
to seed relative to the origin. For ZScan, set
`ZScanVertexFinder::Config::useReferenceForImpactParameters` to select whether
track impact parameters are evaluated relative to the reference. The contexts
and any reference vertex must outlive the call.
