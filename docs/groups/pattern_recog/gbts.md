@defgroup gbts Graph-Based Track Seeding
@ingroup seeding
@brief Seeding by building and filtering a graph of hit doublets

> [!tip]
> This page documents @ref Acts::Experimental::GraphBasedTrackSeeder "GBTS" as
> implemented in ACTS today. GBTS is an alternative to the classical
> triplet-based @ref seeding, not a layer on top of it — the two are independent
> entry points producing the same @ref Acts::SeedContainer.

## Why a graph?

Classical ACTS seeding (@ref seeding) enumerates *triplets* of space points from
a binned grid and cuts on the helix they describe. The combinatorics of that
enumeration grow steeply with occupancy, and every triplet is judged in
isolation.

GBTS inverts the order. It first builds a *graph*: nodes are space points, and a
directed edge joins two space points on connected detector layers whenever the
pair passes a set of cheap two-point cuts. Only then does it look for structure
in that graph — long chains of mutually compatible edges — and turn the best
chains into seeds. The expensive per-candidate work is therefore done once per
*edge* rather than once per triplet, and the chain length itself becomes a
quality signal.

The workflow has four stages, each documented below:

1. @ref gbts-nodes — sort the space points into eta/phi-ordered graph nodes.
2. @ref gbts-graph — create edges between compatible node pairs and link
   compatible edges to each other.
3. @ref gbts-levels — give every edge a "level", the length of the longest
   chain of linked edges going outwards from it.
4. @ref gbts-extraction — follow the best fitted path from every edge through a
   Kalman-like filter and emit seeds.

## Geometry and bin connections {#gbts-geometry}

GBTS does not use the ACTS tracking geometry. It works on its own lightweight
description: a flat list of `GbtsLayer` logical layers, each subdivided into
**eta bins**.

@ref Acts::Experimental::GbtsLayerDescription gives a layer its ID, its type
(barrel or endcap), its sensor technology and its extent. For a barrel layer
`refCoord` is the radius and the bounds are in @f$z@f$; for an endcap it is the
other way round. The ID is the caller's own numbering, and the algorithm never
decodes it.

A ring of inclined modules is described by its `slope` in @f$r@f$-@f$z@f$,
along which its eta bins are cut. `ActsExamples::GraphBasedSeedingAlgorithm`
takes the slope from the module planes of the tracking geometry when the
connection table's `useLayerTilt` is set.

A pixel barrel layer carries one more field, `barrelOrder`: the position of the
layer in the inside-out ordering of the pixel barrel. Every other layer keeps
the default `-1`, so the sign of the field also says whether a layer is a pixel
barrel layer. If the caller leaves the field unset,
@ref Acts::Experimental::GbtsGeometry sorts the pixel barrel layers by
`refCoord` and fills it in. Set it on every pixel barrel layer or on none of
them, because the constructor rejects a partial ordering.

The cuts that were tuned on the pixel barrel read `barrelOrder` and nothing
else: the two innermost-layer cuts of @ref gbts-graph ask how deep a layer sits.
The @f$\tau@f$ ratio tolerance comes from the bin pairs instead, see below.
GBTS therefore runs on any layer numbering.

Which *eta bin* pairs may be joined by an edge is a list of
@ref Acts::Experimental::GbtsBinConnection, each naming an outer and an inner
@ref Acts::Experimental::GbtsLayerBin, a layer ID together with the index of the bin inside that layer, counted from the layer's first bin
rather than in the global numbering. A side given as a layer ID alone, without
a bin index, stands for all bins of its layer.
@ref Acts::Experimental::GbtsGeometry cuts the layers into their eta bins, keeps the connected bin pairs that are
geometrically compatible with the allowed @f$z_0@f$ range and drops the ones a
layer does not have. The result is a **bin group** list — one inner bin
together with all outer bins it may connect to — which serves as the graph
builder's iteration schedule, ordered so that outer bins are processed before
the inner bins that depend on them. There is no such order if the connections
lead from a layer back to it through another one, which the geometry rejects.

Every layer id and every bin pair should be given once, which is not checked. No
connection can reach the second layer of an id, and a repeated pair gives the
same seeds from twice the edges.

The bins only mean something together with the layers, the eta bin width and
the layer tilt they were cut with, so a connection table has to be used with the
same ones it was trained on. The table carries its eta bin width and layer
tilt, which the seeding takes from it.
@ref Acts::Experimental::GbtsGeometry::etaBin gives the bin a hit falls into, as
an index inside its layer.

The binning it worked out is readable back off the geometry, so a consumer that
runs the same algorithm elsewhere does not have to recompute or pre-generate it:
@ref Acts::Experimental::GbtsGeometry::layerBinning gives a layer's
@ref Acts::Experimental::GbtsLayerBinning, the eta bins it owns in the global
numbering, and @ref Acts::Experimental::GbtsGeometry::binGroups the schedule
itself. Eta bins are numbered globally and a layer's are contiguous, so the
layers tile the numbering in order. This is what the GPU implementation is
configured from.

> [!note]
> The bin connections are trained offline rather than written by hand.
> @ref Acts::Experimental::GbtsBinConnectionTool accumulates bin-pair
> statistics from simulated tracks; the
> `Examples/Scripts/Python/gbts_layer_connection_training_itk.py` and
> `gbts_layer_connection_training_odd.py` scripts drive it for the ITk and the
> Open Data Detector. The training cuts the layers into eta bins the way the
> seeding does, and writes its `etaBinWidth` and `useLayerTilt` into the
> table.
> `ActsExamples::GraphBasedSeedingAlgorithm` reads the resulting table, from a
> JSON file, and hands the pairs it lists to the geometry.
> The training also writes each pair's field (`magneticField`, @f$B_z@f$ and
> @f$B_r@f$ in tesla), from its field map, and radiation lengths (`radLen`),
> from the tracking geometry, for the tracking filter
> (`Acts::Experimental::GbtsGeometry::fillLinkFieldAndMaterial` on a geometry
> of the trained pairs, written with `GbtsGeometry::binConnections`). The
> seeding fills every bin link the same way when it is set up, over the
> table's values; with `fillLinkFieldAndMaterial` off the links keep the
> table's values. A connection without a field bends with `bFieldInZ` of the seeder
> options, and one without radiation lengths takes the `GbtsBinConnection`
> default.
> The Open Data Detector table kept in the repository,
> `Examples/Configs/odd-gbts-connection-table.json`, connects whole layers and
> is the default of `full_chain_odd.py` and of the physics performance
> monitoring. A table trained with `gbts_layer_connection_training_odd.py` is
> loaded with `--gbts-connection-table` instead.
>
> Each connection also carries `minEdges`, the chain length a seed
> candidate whose innermost edge is on it must reach, the key `minSeedLevel` of
> the table; an entry without it gets 3, a triplet plus one confirmation. The
> graph builder copies it onto every edge of the connection.

## Graph nodes {#gbts-nodes}

`createSeeds` takes the space points as a span of plain structs rather than an
ACTS container, for an experiment to fill straight from its own space point EDM:

@snippet{trimleft} include/Acts/Seeding/GbtsSpacePoint.hpp gbts space point

Two different layer numbers meet here, and they are separate types:

| Type | What it is |
| --- | --- |
| `GbtsExperimentLayerId` | the layer id the experiment assign. Sparse and structured -- the layer descriptions and connections are written in terms of it. The algorithm treats it as an opaque key. |
| `GbtsLayerIndex` | where that layer sits in one @ref Acts::Experimental::GbtsGeometry, dense from zero. It indexes the geometry, and it is what a node carries. |

A space point takes the **index**, because it is on the per-space-point path.
@ref Acts::Experimental::GbtsGeometry::layerIndex hands it out. It is the
geometry's own numbering and is not derivable from the id.

The seeder assigns every space point to an eta bin of its layer, sorts each bin
by @f$\phi@f$ and lays the nodes out in plain per-node arrays ordered by eta bin
and then by @f$\phi@f$, so that every eta bin is **one contiguous range of node
indices**. A node index is therefore all that the rest of the algorithm needs to
pass around.

The per-node data the graph builder reads is one record per node rather than one
array per field, because the innermost loop reads all of it together:

@snippet{trimleft} include/Acts/Seeding/detail/GbtsGraphTypes.hpp gbts node params

@f$\tau = \cot\theta@f$. The infinite defaults disable the @f$\tau@f$ cut
entirely; only the optional cluster-width lookup table narrows them (see
@ref gbts-cluster-width). Alongside it sits the bookkeeping the graph builder writes:

@snippet{trimleft} include/Acts/Seeding/detail/GbtsGraphTypes.hpp gbts node edge info

Each eta bin carries its node range and its radial and @f$z@f$ extent:

@snippet{trimleft} include/Acts/Seeding/detail/GbtsGraphTypes.hpp gbts eta bin info

## Building the graph {#gbts-graph}

The builder walks the bin pairs from @ref gbts-geometry. For each inner bin it
prepares one **sliding window** in @f$\phi@f$ per connected outer bin, whose
half-width grows with the radial separation of the two bins — the further apart
they are, the more a low-@f$p_T@f$ track can bend between them. It is an offset
plus a slope times the separation, with one pair of numbers below
`phiWindowSplitDeltaRadius` and one above. It then loops
over the inner nodes, and for each one scans only the outer nodes inside the
window. The @f$\phi@f$ index a window slides over repeats the nodes near the
wrap-around shifted by @f$\pm 2\pi@f$, as far as the widest window of the bin
reaches, so the window never has to handle wrapping.

A candidate pair @f$(n_1, n_2)@f$ becomes an edge if it survives, in order:

| Cut | Meaning |
| --- | --- |
| @f$\Delta r > @f$ `minDeltaRadius` | the two hits are radially separated enough for @f$\tau@f$ to be meaningful |
| @f$\lvert\tau\rvert < @f$ `maxAbsTau` | within the detector's angular acceptance |
| @f$\tau@f$ inside both nodes' windows | per-node acceptance from the cluster-width lookup table |
| @f$z_0@f$ inside the geometry's `GbtsZ0Range` | the pair points back to the luminous region |
| @f$\lvert\kappa\rvert@f$ below an @f$\eta@f$-dependent bound | consistent with the @f$p_T@f$ threshold |

with @f$\tau = \Delta z/\Delta r@f$, @f$z_0 = z_1 - r_1\tau@f$ and the curvature
proxy @f$\kappa = (\phi_2-\phi_1)/\Delta r \approx 1/(2R)@f$, half the curvature.
The curvature cuts of the configuration are on @f$1/R@f$, and the builder halves
them.

The curvature cuts and the slopes of the @f$\phi@f$ window are tuned for tracks of
`tuningPt` in a field of `tuningField`, 0.9 GeV and 2 T. The builder scales them
by `tuningPt / minPt` and by the field of the event over `tuningField`, that is
with the curvature of a track at `minPt`. The offsets of the window are not
scaled, so away from the tuning point its two parts do not meet at the split,
and for a larger scale the far part is the tightest cut on @f$p_T@f$: tracks just
above `minPt` are lost between layers more than about 130 mm over the scale
apart.

Without a field there is no @f$p_T@f$ to cut on. The cuts are then as wide as at
`tuningField`, and the filter fits straight lines.

Surviving pairs are appended to a flat edge array:

@snippet{trimleft} include/Acts/Seeding/detail/GbtsEdge.hpp gbts edge

The three fit parameters `p` are @f$\{\exp(-\eta),\ \kappa,\ \phi_1 + \kappa
r_1\}@f$.

Because the inner node's edges are written contiguously, the edges *incoming* to
a node form a contiguous range, recorded in that node's `GbtsNodeEdgeInfo`.
Immediately after creating an edge @f$(n_1, n_2)@f$, the builder scans the edges
incoming to @f$n_2@f$ — that is, edges @f$(n_2, n_3)@f$ — and links the two
whenever the implied triplet is consistent: the @f$\tau@f$ ratio, the @f$\phi@f$
continuation and the curvature difference must all agree within tolerance. The
@f$\tau@f$ ratio tolerance comes from the bin pairs: a triplet is held to
the looser of `tauRatioCutInner` of its inner pair and `tauRatioCutOuter` of
its outer pair, see @ref Acts::Experimental::GbtsBinConnection.
@ref Acts::Experimental::assignAdaptiveTauRatioCuts fills them from the
layers: wider for a pair that skips a pixel barrel layer or, as the outer
pair, leaves the pixel barrel, and wider again for a pair with a strip layer.
With a `sumRatioCutMax` the three differences, each divided by its own cut, may
not add up to more than that, which rejects a pair that is marginal
in all three at once. The @f$\tau@f$ ratio is the difference in @f$\eta@f$ of the
two edges, for a small one. For
pixel-barrel triplets an optional
@ref Acts::Experimental::GbtsGraphConfig::validateTriplets "validateTriplets" step also fits
a circle through the three points and cuts on @f$d_0@f$ and @f$p_T@f$.

The seeds are for prompt tracks, and `d0Max` is not what limits their @f$d_0@f$. A
track with an impact parameter differs in the @f$\phi@f$ of its two edges by
@f$d_0 (1/r_1 - 1/r_3)@f$, with the radii of the inner and the outer space point,
and that has to stay below `maxDeltaPhi`. With the default of 0.012 this is
@f$\lvert d_0\rvert@f$ below 0.5 mm for layers at 34, 99 and 160 mm, and about 2 mm
for the three after the innermost one. A larger `d0Max` alone gains no particles.

Two further cuts apply on the innermost pixel barrel layers, where the
combinatorics are worst. Each cut has its own depth limit on the `barrelOrder`
of the inner layer, and a negative limit switches the cut off:

- `matchBeforeCreate` (off by default, limited by
  `matchBeforeCreateMaxBarrelOrder`) demands the @f$\tau@f$ half of the
  triplet test *before* the edge exists: @f$n_2@f$ must already carry an
  incoming edge whose @f$\tau@f$ agrees with the candidate's within
  `tauRatioPrecut`. A node with two or fewer incoming edges passes
  unconditionally, there being too little evidence to reject it.
- Every inner node accumulates a 16-bit @f$z_0@f$ **histogram bitmask** of its
  confirmed edges. On the layers down to `z0HistogramMaxBarrelOrder` that mask
  rejects candidates whose @f$z_0@f$ falls in an empty bin, and nodes with no
  connections at all are skipped outright.

The graph builder leaves out the edges that cannot be on a chain long enough
for a seed. A chain needs the `minEdges` of the connection its innermost
edge is on. An edge of a bin needs the lowest of the connections leaving the
bin outwards, and of every bin a chain can still reach @f$k@f$ connection steps
further in, @f$k@f$ less, and at most one more than the connections of the bins
it links to. An edge below its bin's minimum is dropped when it is created, and
outer nodes whose highest edge level cannot reach it are not tried.

## Chain levels {#gbts-levels}

With the edge graph built, every edge gets a **level**: the length of the
longest chain of linked edges going outwards from it, so an edge that nothing
further out links to is at level 1. An edge only links to edges further in,
which are always created after it, so a single pass over the edges in creation
order settles every level. Chains longer than `maxChainLength` edges are left
unsettled and take no part in the extraction.

An edge with no settled edge further in exactly one level up is a **root**, the
innermost edge of a chain. An edge further in that is more than one level up
belongs to a longer chain outwards elsewhere and does not continue the chain. A
longer wrong chain can cut off a true one this way, which is rare.

## Seed extraction {#gbts-extraction}

Up to `maxHeadsPerChain` edges of a chain yield at most one seed candidate each:
the best fitted path from the edge inwards to a root, each step going to an edge one level up, i.e. along the
longest chain outwards of that root. The paths are found by a depth first
search from each of these edges, fitted on the way by the tracking filter, and edges and branches that cannot
reach a root far enough in are skipped. A path is complete when it has the
`minEdges` of the connection of its root edge.

With `headsFromOutside` these are the outermost edges, so that the seeds keep
their outer hits. Otherwise they are the innermost ones that can make a seed,
and a long chain is seeded from its inner hits only. The outer hits beyond then
count twice as lost in the clone removal below, so that a shorter chain through
them is dropped.

The filter is a small Kalman filter over the chain,
@ref Acts::Experimental::SpacePointKalmanFilter, which can also be used on its own.
It carries a state of two
independent parts — a circle in the bending plane, as a position, the sine of
the direction @f$\sin\phi@f$ and @f$q/p_T@f$, and @f$z@f$ with @f$\cot\theta@f$, linear in the
arc length along the circle — and at each step extrapolates to the next node, forms a
@f$\chi^2@f$ residual for each part and rejects the branch if either exceeds its
threshold (`maxDChi2Transverse`, `maxDChi2Longitudinal`). The first step has no
residual, since the direction it starts with comes from the node it goes to.

The third variable of the circle is @f$q/p_T@f$, so a step bends with
@f$q/p_T@f$ times the field, and the multiple scattering and the minimum
@f$p_T@f$ cut read the momentum directly. With a field map that field is the local bending
field @f$B_z - \cot\theta\,B_r@f$ of the bin link the edge of the step was
made in, averaged along lines from its inner to its outer eta bin, so one
@f$q/p_T@f$ describes the chain also where the field drops at the ends of a
solenoid; otherwise it is the table's field of the link or, without one, the
`bFieldInZ` of the seeder options. A field of zero makes the steps straight lines. Likewise a step scatters with the
radiation lengths crossed along its bin link, taken from the tracking
geometry's material, or the table's `radLen`, 0.025 by default.

Every accepted hit adds a fixed reward `hitScore` to the branch score, minus its
two @f$\chi^2@f$ increments weighted by `weightTransverse` and `weightLongitudinal`. The score
therefore counts the hits on the chain, discounted by how badly they fit the
circle and the @f$z@f$ versus arc length line. Of the complete paths from an
edge, the one with the best score per space point wins, and a path that fails
the filter is dropped.

The result is a set of seed candidates, reduced by clone removal: candidates
are ranked by quality, and each space point is assigned to the best candidate
claiming it. A candidate that has lost more than `hitShareThreshold` of its hits
to better candidates is dropped. A dropped candidate keeps its space points, so
it can still cause the loss of a third one; giving them back yields more seeds
but hardly any more particles.

The surviving candidates are written to the output @ref Acts::SeedContainer, with
node indices translated back to the caller's own space point indices.

## Cluster-width acceptance {#gbts-cluster-width}

With `clusterWidth.enabled`, GBTS narrows the per-node @f$\tau@f$
window using a lookup table of calibrated bounds indexed by **pixel cluster width**. The
cluster a track leaves in a pixel module grows with the incidence angle, so the
width alone constrains @f$\cot\theta@f$ before any pairing is attempted.

The table carries two sets of bounds per width bin: one for clusters comfortably
inside the module, and one for clusters within `moduleEdgeTolerance` of the module
edge along @f$\eta@f$, where the cluster may be truncated and the width therefore
underestimates the angle. The module length is the one of the layer,
`moduleHalfLengthEta` of @ref Acts::Experimental::GbtsLayerDescription, which
@ref Acts::Experimental::makeGbtsLayerDescriptions takes from the surfaces. The
table has to be made with the same lengths. Wide clusters in the pixel endcap are dropped entirely
(`maxEndcapClusterWidth`).

> [!note]
> The seeder takes the table itself as `tauLookupTable`, not a path to it;
> `ActsExamples::GraphBasedSeedingAlgorithm` reads it from a JSON file.
> In the dense core of a jet clusters merge. A merged cluster is longer than the
> track is inclined, and the lower bound of its width then rejects the track.
>
> The table is only consulted for pixel barrel layers, and the ACTS examples framework
> does not currently provide cluster widths or local positions, so this path is
> exercised only by experiment-side integrations that supply them with the
> space points.

## Configuration {#gbts-configuration}

@ref Acts::Experimental::GraphBasedTrackSeeder "GraphBasedTrackSeeder::Config"
holds everything that steers the seeder. Its `minPt` is the one momentum
threshold: it drives the curvature and @f$\phi@f$-window bounds of the graph, and
`graph.tripletPtFraction` and `filter.minPtFraction` set how far below it the
triplets and the fitted chains may fall.

The cuts that build and link the doublets are its `graph`, a
@ref Acts::Experimental::GbtsGraphConfig "GbtsGraphConfig":

| Option | Stage | Effect |
| --- | --- | --- |
| `minDeltaRadius`, `maxAbsTau` | @ref gbts-graph | doublet acceptance |
| `doubletFilterRZ` | @ref gbts-graph | luminous-region cuts on the doublet, against the geometry's `GbtsZ0Range` |
| `maxCurvatureLowEta`, `maxCurvatureHighEta`, `curvatureSplitAbsTau` | @ref gbts-graph | largest curvature of a doublet, below and above that @f$\lvert\tau\rvert@f$ |
| `phiWindowNearOffset`, `phiWindowNearSlope`, `phiWindowFarOffset`, `phiWindowFarSlope`, `phiWindowSplitDeltaRadius` | @ref gbts-graph | half-width of the @f$\phi@f$ window, below and above that radial separation |
| `tuningPt`, `tuningField` | @ref gbts-graph | @f$p_T@f$ and field the curvature cuts and window slopes are given for |
| `maxDeltaPhi`, `maxDeltaCurvature` | @ref gbts-graph | edge-to-edge linking tolerances. The first limits @f$d_0@f$ and is the tighter one with the defaults; the second then only matters for `sumRatioCutMax` |
| `sumRatioCutMax` | @ref gbts-graph | optional bound on the summed linking tolerances, against pairs marginal in all three |
| `tripletTauRatioCut` | @ref gbts-graph | @f$\tau@f$ scale of the `validateTriplets` high-pT check. The linking cut comes from @ref Acts::Experimental::GbtsBinConnection |
| `validateTriplets`, `d0Max` | @ref gbts-graph | circle fit on pixel-barrel triplets, also held to `tripletPtFraction` of `minPt` |
| `maxEdgesPerSP` | @ref gbts-graph | cap on the edge array per space point (30 by default). Exceeding it costs the innermost edges, which are made last, and gives a warning |
| `calibrateStrips`, `maxStripLengthFraction` | @ref gbts-graph | move the space points of a strip layer along their strip to where the doublet crosses it, at most this many half lengths from its middle |
| `matchBeforeCreate`, `tauRatioPrecut`, `matchBeforeCreateMaxEdges`, `matchBeforeCreateMaxBarrelOrder` | @ref gbts-graph | require a compatible incoming edge before creating one, down to that depth in the pixel barrel |
| `z0HistogramMaxBarrelOrder`, `z0Resolution` | @ref gbts-graph | @f$z_0@f$ histogram cut, down to that depth in the pixel barrel |

Its `extraction`, a @ref Acts::Experimental::GbtsExtractionConfig, steers the
chain levels and the search:

| Option | Stage | Effect |
| --- | --- | --- |
| `maxChainLength` | @ref gbts-levels | longest chain of edges taken into account |
| `maxHeadsPerChain`, `headsFromOutside` | @ref gbts-extraction | how many edges of a chain a seed is searched from, and from which end; no limit by default |
| `postFitQOverPtFactor` | @ref gbts-extraction | tighter @f$\lvert q/p_T\rvert@f$ bound on the fitted chain: rejects it if the fitted @f$\lvert q/p_T\rvert@f$ times this factor exceeds the filter's largest @f$\lvert q/p_T\rvert@f$; values up to 1 do nothing, 0 by default |
| `hitShareThreshold` | @ref gbts-extraction | fraction of its own hits a candidate may lose to better ones before it is a clone; 0.49 drops it from half of them on |

Its `clusterWidth`, a @ref Acts::Experimental::GbtsClusterWidthConfig, holds the
cuts of @ref gbts-cluster-width "cluster-width acceptance":

| Option | Effect |
| --- | --- |
| `enabled` | switches the cuts on |
| `tauLookupTable`, `tauLutBinWidth` | cluster-width based @f$\tau@f$ windows |
| `maxEndcapClusterWidth`, `moduleEdgeTolerance` | cluster-width acceptance and module-edge handling |

`useStripConnections`, which takes the strip bin connections from the
connector file instead of the pixel ones, is read where the file is loaded and
so sits on `GraphBasedSeedingAlgorithm::Config` itself.

The `filter` of the seeder configuration, a @ref Acts::Experimental::GbtsFilterConfig, controls the
chain-following filter of @ref gbts-extraction "seed extraction":

| Option | Effect |
| --- | --- |
| `sigmaTransverse`, `sigmaLongitudinal` | measurement resolution across the head edge (edgeFrameY) and along @f$z@f$ (@f$r@f$ in an endcap) |
| `sigmaTransverseStrip` | resolution across a strip; along it the strip length gives it |
| `initialVarianceTransverse`, `initialVarianceLongitudinal` | variances the fit starts with, of (@f$y'@f$, @f$\sin\phi@f$, @f$q/p_T@f$) and (@f$z@f$, @f$\cot\theta@f$) |
| `maxDChi2Transverse`, `maxDChi2Longitudinal` | per-step @f$\chi^2@f$ ceilings; a branch exceeding either is dropped |
| `hitScore`, `weightTransverse`, `weightLongitudinal` | the reward and the two @f$\chi^2@f$ weights in the branch score |
| `minPtFraction` | softest track kept, as a fraction of `minPt`: a state with larger @f$\lvert q/p_T\rvert@f$ is dropped after each update, with @f$z_0@f$ against the geometry's `GbtsZ0Range` |

## Profiling {#gbts-profiling}

To study where seeds are lost, hand `createSeeds` a
@ref Acts::Experimental::GbtsProfiler::Record. It is filled with the doublets, links and paths
the cuts accept, and those they reject with the first cut that failed, the value
and the threshold, all by the caller's space point indices, so that they can be
matched to truth. The names of the cuts are in
`Acts/Seeding/GbtsProfiler.hpp`. The seeds are the same with and without
it, but recording costs time and memory, on the order of ten million rejections
in a busy event.

Not recorded are pairs never formed, i.e. outside the phi window or the bin
connections, and the space points dropped for their cluster width.

## Implementation pointers {#gbts-implementation}

- Seeder and configuration: @ref Acts::Experimental::GraphBasedTrackSeeder.
- Input: @ref Acts::Experimental::GbtsSpacePoint.
- Graph nodes: the internal `GbtsNodeStorage` and the graph EDM -
  `GbtsNodeParams`, `GbtsNodeEdgeInfo`, `GbtsEtaBinInfo` - in
  `Acts/Seeding/detail/GbtsGraphTypes.hpp`.
- Graph building: the internal `GbtsGraphBuilder`, which makes the `GbtsGraph`
  of `GbtsEdge`, in `Acts/Seeding/detail`.
- Geometry: @ref Acts::Experimental::GbtsGeometry,
  @ref Acts::Experimental::GbtsBinConnection, the binning it hands back in
  `Acts/Seeding/GbtsBinning.hpp`, and the internal `GbtsLayer`.
- Chain following: the internal `GbtsTrackingFilter` and its
  `GbtsEdgeState`, on @ref Acts::Experimental::SpacePointKalmanFilter.
- Connection-table training: @ref Acts::Experimental::GbtsBinConnectionTool.
- Examples integration: `ActsExamples::GraphBasedSeedingAlgorithm`, driven from
  `Examples/Scripts/Python/full_chain_itk_Gbts.py`.

A GPU implementation of the same algorithm, using an equivalent
struct-of-arrays layout, lives in the traccc plugin under
`Traccc/device/common/include/traccc/gbts_seeding`.
