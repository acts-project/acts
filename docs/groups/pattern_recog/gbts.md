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

## Geometry and layer connections {#gbts-geometry}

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
takes the slope from the module planes of the tracking geometry when
`useLayerTilt` is set.

A pixel barrel layer carries one more field, `barrelOrder`: the position of the
layer in the inside-out ordering of the pixel barrel. Every other layer keeps
the default `-1`, so the sign of the field also says whether a layer is a pixel
barrel layer. If the caller leaves the field unset,
@ref Acts::Experimental::GbtsGeometry sorts the pixel barrel layers by
`refCoord` and fills it in. Set it on every pixel barrel layer or on none of
them, because the constructor rejects a partial ordering.

The cuts that were tuned on the pixel barrel read `barrelOrder` and nothing
else: the two innermost-layer cuts of @ref gbts-graph ask how deep a layer sits.
The @f$\tau@f$ ratio tolerance comes from the layer pairs instead, see below.
GBTS therefore runs on any layer numbering.

Which layer pairs may be joined by an edge is a list of
@ref Acts::Experimental::GbtsLayerConnection, each naming a source (outer) and a
destination (inner) layer. @ref Acts::Experimental::GbtsGeometry combines the
layer descriptions with those connections and precomputes, for every pair of
connected layers, which *eta bin* pairs are geometrically compatible with the
allowed @f$z_0@f$ range. The result is a **bin group** list — one inner bin
together with all outer bins it may connect to — which serves as the graph
builder's iteration schedule, ordered so that outer bins are processed before
the inner bins that depend on them.

The binning it worked out is readable back off the geometry, so a consumer that
runs the same algorithm elsewhere does not have to recompute or pre-generate it:
@ref Acts::Experimental::GbtsGeometry::layerBinning gives a layer's
@ref Acts::Experimental::GbtsLayerBinning, the eta bins it owns in the global
numbering, and @ref Acts::Experimental::GbtsGeometry::binGroups the schedule
itself. Eta bins are numbered globally and a layer's are contiguous, so the
layers tile the numbering in order. This is what the GPU implementation is
configured from.

> [!note]
> The connections are trained offline rather than written by hand.
> @ref Acts::Experimental::GbtsLayerConnectionTool accumulates layer-pair
> statistics from simulated tracks; the
> `Examples/Scripts/Python/gbts_layer_connection_training_itk.py` and
> `gbts_layer_connection_training_odd.py` scripts drive it for the ITk and the
> Open Data Detector. `ActsExamples::GraphBasedSeedingAlgorithm` reads the
> resulting table, from a JSON file, and hands the pairs it
> lists to the geometry.

## Graph nodes {#gbts-nodes}

@ref Acts::Experimental::GbtsNodeStorage holds the graph nodes. Space points are
fed in one at a time through `insert`, which takes **plain scalars** rather than
an ACTS container:

@snippet{trimleft} include/Acts/Seeding/GbtsNodeStorage.hpp gbts insert

As with @ref Acts::CylindricalSpacePointGrid, an experiment can therefore fill
the storage straight from its own space point EDM. Overloads exist for callers
that already have @f$r@f$ and @f$\phi@f$, and for an
@ref Acts::ConstSpacePointProxy together with the columns carrying the layer
index, cluster width and local @f$y@f$ position.

Two different layer numbers meet here, and they are separate types:

| Type | What it is |
| --- | --- |
| `GbtsExperimentLayerId` | the layer id the experiment assign. Sparse and structured -- the layer descriptions and connections are written in terms of it. The algorithm treats it as an opaque key. |
| `GbtsLayerIndex` | where that layer sits in one @ref Acts::Experimental::GbtsGeometry, dense from zero. It indexes the geometry, and it is what a node carries. |

`insert` takes the **index**, because it is on the per-space-point path.
@ref Acts::Experimental::GbtsGeometry::layerIndex hands it out. It is the
geometry's own numbering and is not derivable from the id.

`insert` assigns the node to an eta bin via `GbtsLayer::getEtaBin` and buffers
it with the other nodes of its bin. `finalize` then sorts each bin by
@f$\phi@f$ and lays the nodes out in plain per-node arrays ordered by eta bin and
then by @f$\phi@f$, so that every eta bin is **one contiguous range of node
indices**. A node index is therefore all that the rest of the algorithm needs to
pass around.

The per-node data the graph builder reads is one record per node rather than one
array per field, because the innermost loop reads all of it together:

@snippet{trimleft} include/Acts/Seeding/detail/GbtsGraphTypes.hpp gbts node params

@f$\tau = \cot\theta@f$. The infinite defaults disable the @f$\tau@f$ cut
entirely; only the optional cluster-width lookup table narrows them (see
@ref gbts-cluster-width). Alongside it sits the bookkeeping the graph builder writes:

@snippet{trimleft} include/Acts/Seeding/detail/GbtsGraphTypes.hpp gbts node edge info

Each eta bin carries its node range, its radial and @f$z@f$ extent, and the
@f$\phi@f$ index used by the sliding window. The @f$\phi@f$ index duplicates
entries shifted by @f$\pm 2\pi@f$ near the wrap-around, so the window never has
to handle wrapping:

@snippet{trimleft} include/Acts/Seeding/detail/GbtsGraphTypes.hpp gbts eta bin info

## Building the graph {#gbts-graph}

The builder walks the bin groups from @ref gbts-geometry. For each inner bin it
prepares one **sliding window** in @f$\phi@f$ per connected outer bin, whose
half-width grows with the radial separation of the two bins — the further apart
they are, the more a low-@f$p_T@f$ track can bend between them. It then loops
over the inner nodes, and for each one scans only the outer nodes inside the
window.

A candidate pair @f$(n_1, n_2)@f$ becomes an edge if it survives, in order:

| Cut | Meaning |
| --- | --- |
| @f$\Delta r > @f$ `minDeltaRadius` | the two hits are radially separated enough for @f$\tau@f$ to be meaningful |
| @f$\lvert\tau\rvert < @f$ `maxAbsTau` | within the detector's angular acceptance |
| @f$\tau@f$ inside both nodes' windows | per-node acceptance from the cluster-width lookup table |
| @f$z_0@f$ inside the geometry's `GbtsZ0Range`, and @f$z@f$ at the outer radius inside the ROI | the pair points back to the luminous region |
| @f$\lvert\kappa\rvert@f$ below an @f$\eta@f$-dependent bound | consistent with the @f$p_T@f$ threshold |

with @f$\tau = \Delta z/\Delta r@f$, @f$z_0 = z_1 - r_1\tau@f$ and the curvature
proxy @f$\kappa = (\phi_2-\phi_1)/\Delta r@f$.

Surviving pairs are appended to a flat edge array:

@snippet{trimleft} include/Acts/Seeding/detail/GbtsGraphTypes.hpp gbts edge

The three fit parameters `p` are @f$\{\exp(-\eta),\ \kappa,\ \phi_1 + \kappa
r_1\}@f$.

Because the inner node's edges are written contiguously, the edges *incoming* to
a node form a contiguous range, recorded in that node's `GbtsNodeEdgeInfo`.
Immediately after creating an edge @f$(n_1, n_2)@f$, the builder scans the edges
incoming to @f$n_2@f$ — that is, edges @f$(n_2, n_3)@f$ — and links the two
whenever the implied triplet is consistent: the @f$\tau@f$ ratio, the @f$\phi@f$
continuation and the curvature difference must all agree within tolerance. The
@f$\tau@f$ ratio tolerance comes from the layer pairs: a triplet is held to
the looser of `tauRatioCutInner` of its inner pair and `tauRatioCutOuter` of
its outer pair, see @ref Acts::Experimental::GbtsLayerConnection.
@ref Acts::Experimental::assignAdaptiveTauRatioCuts fills them from the
layers: wider for a pair that skips a pixel barrel layer or, as the outer
pair, leaves the pixel barrel, and wider again for a pair with a strip layer.
With `useSumRatioCut` the three differences, each divided by its own cut, may
not add up to more than `sumRatioCutMax`, which rejects a pair that is marginal
in all three at once. For
pixel-barrel triplets an optional
@ref Acts::Experimental::GraphBasedTrackSeeder "validateTriplets" step also fits
a circle through the three points and cuts on @f$d_0@f$ and @f$p_T@f$.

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

Edges of an inner bin that no connection leads into, in practice the innermost
pixel barrel layer, are never extended inwards. With `dropDeadEnds` (on by
default) such an edge is kept only if it links to an outer edge, and outer
nodes without edges are not tried for it. Neither could be part of a seed, so
the seeds are unchanged while the graph and the edge array shrink.

With `pruneShortChains` the graph builder also leaves out the
edges that cannot be on a chain long enough for a seed. The seeder hands it the
level a seed needs: `minSeedLevel`, less one with `addTriplets`. An edge of a
bin from which a chain can still go @f$k@f$ connection steps further in needs
@f$k@f$ less. Edges are linked to the edges further out as they are created, and
those are built first, so an edge's level is known right away: one below its
bin's minimum is dropped, and outer nodes whose highest edge level cannot reach
it are not tried. On the bins `dropDeadEnds` acts on, this drops at least the
same edges.

## Chain levels {#gbts-levels}

With the edge graph built, every edge gets a **level**: the length of the
longest chain of linked edges going outwards from it, so an edge that nothing
further out links to is at level 1. An edge only links to edges further in,
which are always created after it, so a single pass over the edges in creation
order settles every level. Chains longer than `maxChainLength` edges are left
unsettled and take no part in the extraction.

An edge with no settled edge further in exactly one level up is a **root**, the
innermost edge of a chain. An edge further in that is more than one level up
belongs to a longer chain outwards elsewhere and does not continue the chain.

## Seed extraction {#gbts-extraction}

Every edge yields at most one seed candidate: the best fitted path from it
inwards to a root, each step going to an edge one level up, i.e. along the
longest chain outwards of that root. The paths are found by a depth first
search from every edge, fitted on the way by
@ref Acts::Experimental::GbtsTrackingFilter, and edges and branches that cannot
reach a root far enough in are skipped. Nothing depends on the order the edges
are visited in. This is the seed extraction of the traccc GPU GBTS.

The filter is a small Kalman filter over the chain. It carries a state of two
independent parts — a circle in the bending plane, as a position, the direction
@f$\phi@f$ and @f$q/p_T@f$, and @f$z@f$ with @f$\cot\theta@f$, linear in the
arc length along the circle — and at each step extrapolates to the next node, forms a
@f$\chi^2@f$ residual for each part and rejects the branch if either exceeds its
threshold (`maxDChi2X`, `maxDChi2Y`).

The third variable of the circle is @f$q/p_T@f$, so a step bends with
@f$q/p_T@f$ times the field, and the multiple scattering and the minimum
@f$p_T@f$ cut read the momentum directly. With a field map that field is the local bending
field @f$B_z - \cot\theta\,B_r@f$ at the two nodes of the step, so one
@f$q/p_T@f$ describes the chain also where the field drops at the ends of a
solenoid; otherwise it is the nominal field everywhere. Without a field the
steps are straight lines.

Every accepted hit adds a fixed reward `addHit` to the branch score, minus its
two @f$\chi^2@f$ increments weighted by `weightX` and `weightY`. The score
therefore counts the hits on the chain, discounted by how badly they fit the
circle and the @f$z@f$ versus arc length line. Of the complete paths from an
edge, the one with the best score per space point wins, and a path that fails
the filter is dropped.

The result is a set of seed candidates. These are reduced in two passes:

- **Clone removal.** Candidates are ranked by quality, and each space point is
  assigned to the best candidate claiming it. A candidate that has lost more than
  `hitShareThreshold` of its hits to better candidates is dropped.
- **Seed splitting.** Short, central candidates are checked for self-consistency
  by fitting the circle through three different hit subsets. If the three
  curvature estimates disagree by more than `maxInvRadDiff`, the candidate is
  emitted as two shorter "drop-out" seeds instead of one.

The surviving candidates are written to the output @ref Acts::SeedContainer, with
node indices translated back to the caller's own space point indices.

## Cluster-width acceptance {#gbts-cluster-width}

When `useClusterWidthCuts` is enabled, GBTS narrows the per-node @f$\tau@f$
window using a lookup table of calibrated bounds indexed by **pixel cluster width**. The
cluster a track leaves in a pixel module grows with the incidence angle, so the
width alone constrains @f$\cot\theta@f$ before any pairing is attempted.

The table carries two sets of bounds per width bin: one for clusters comfortably
inside the module, and one for clusters within `moduleEdgeTolerance` of the module
edge, where the cluster may be truncated and the width therefore underestimates
the angle. Wide clusters in the pixel endcap are dropped entirely
(`maxEndcapClusterWidth`).

> [!note]
> The seeder takes the table itself as `tauLookupTable`, not a path to it;
> `ActsExamples::GraphBasedSeedingAlgorithm` reads it from a JSON file.
> It is only consulted for pixel barrel layers, and the ACTS examples framework
> does not currently provide cluster widths or local positions, so this path is
> exercised only by experiment-side integrations that supply them through
> `insert`.

## Configuration {#gbts-configuration}

The cuts that build and link the doublets live on
@ref Acts::Experimental::GbtsGraphBuilder "GbtsGraphBuilder::Config", which
`GraphBasedSeedingAlgorithm` takes as `graphConfig` and exposes to Python as
`GbtsGraphBuilderConfig`:

| Option | Stage | Effect |
| --- | --- | --- |
| `minPt` | @ref gbts-graph | drives the curvature and @f$\phi@f$-window bounds |
| `minDeltaRadius`, `maxAbsTau` | @ref gbts-graph | doublet acceptance |
| `doubletFilterRZ` | @ref gbts-graph | luminous-region cuts on the doublet, against the geometry's `GbtsZ0Range` |
| `cutDPhiMax`, `cutDCurvMax` | @ref gbts-graph | edge-to-edge linking tolerances |
| `useSumRatioCut`, `sumRatioCutMax` | @ref gbts-graph | bound on the summed linking tolerances, against pairs marginal in all three |
| `tauRatioCut` | @ref gbts-graph | @f$\tau@f$ scale of the `validateTriplets` high-pT check. The linking cut comes from @ref Acts::Experimental::GbtsLayerConnection |
| `validateTriplets`, `d0Max` | @ref gbts-graph | circle fit on pixel-barrel triplets |
| `maxEdgesPerSP` | @ref gbts-graph | cap on the edge array per space point (30 by default); exceeding it costs efficiency |
| `dropDeadEnds` | @ref gbts-graph | leave out the innermost edges that cannot join a chain (on by default); the seeds are unchanged |
| `matchBeforeCreate`, `tauRatioPrecut`, `matchBeforeCreateMaxBarrelOrder` | @ref gbts-graph | require a compatible incoming edge before creating one, down to that depth in the pixel barrel |
| `z0HistogramMaxBarrelOrder`, `z0Resolution` | @ref gbts-graph | @f$z_0@f$ histogram cut, down to that depth in the pixel barrel |
| `pruneShortChains` | @ref gbts-graph | leave out edges too short for a seed while the graph is built |
The rest are on @ref Acts::Experimental::GraphBasedTrackSeeder "GraphBasedTrackSeeder::Config":

| Option | Stage | Effect |
| --- | --- | --- |
| `nMaxPhiSlice` | @ref gbts-nodes | sets the @f$\phi@f$ slice width, and with it the base sliding-window width the graph uses |
| `maxChainLength` | @ref gbts-levels | longest chain of edges taken into account |
| `minSeedLevel` | @ref gbts-extraction | chain length a candidate must reach |
| `postFitCurvatureFactor` | @ref gbts-extraction | tighter curvature bound on the fitted chain, as a factor on the fitted @f$q/p_T@f$ against the filter's minimum @f$p_T@f$; values below 1 does nothing |
| `addTriplets`, `maxAbsEtaAddTriplets` | @ref gbts-extraction | allow shorter chains within an @f$\eta@f$ range |
| `hitShareThreshold` | @ref gbts-extraction | fraction of shared hits above which a candidate is a clone |
| `maxSeedSplitEta`, `maxInvRadDiff` | @ref gbts-extraction | seed splitting |
| `useClusterWidthCuts`, `tauLookupTable` | @ref gbts-cluster-width | cluster-width based @f$\tau@f$ windows |
| `maxEndcapClusterWidth`, `moduleHalfLengthY`, `moduleEdgeTolerance` | @ref gbts-cluster-width | cluster-width acceptance and module-edge handling |

`useStripConnections`, which takes the strip layer connections from the
connector file instead of the pixel ones, is read where the file is loaded and
so sits on `GraphBasedSeedingAlgorithm::Config` itself.

@ref Acts::Experimental::GbtsTrackingFilter "GbtsTrackingFilter::Config"
separately controls the chain-following filter of @ref gbts-extraction "seed extraction":

| Option | Effect |
| --- | --- |
| `sigmaX`, `sigmaY` | measurement resolution in the bending plane and along @f$z@f$ |
| `maxDChi2X`, `maxDChi2Y` | per-step @f$\chi^2@f$ ceilings; a branch exceeding either is dropped |
| `addHit`, `weightX`, `weightY` | the reward and the two @f$\chi^2@f$ weights in the branch score |
| `radLen` | material per layer behind the multiple-scattering inflation, from the momentum of the state and the field, added before each extrapolation |
| `minPtFraction` | softest track kept, as a fraction of the graph builder's `minPt`: a state with larger @f$\lvert q/p_T\rvert@f$ is dropped after each update, with @f$z_0@f$ against the geometry's `GbtsZ0Range` |
| `fieldGrid`, `fieldGridStep`, `fieldGridNBinsZ` | @f$B_z@f$ and @f$B_r@f$ on a grid in @f$(r, \lvert z\rvert)@f$ for steps bent by the local field; empty: the nominal field everywhere |

## Implementation pointers {#gbts-implementation}

- Seeder and configuration: @ref Acts::Experimental::GraphBasedTrackSeeder.
- Node storage: @ref Acts::Experimental::GbtsNodeStorage. The graph EDM it
  holds - `GbtsNodeParams`, `GbtsNodeEdgeInfo`, `GbtsEtaBinInfo`, `GbtsEdge` -
  is internal and lives in `Acts/Seeding/detail/GbtsGraphTypes.hpp`.
- Geometry: @ref Acts::Experimental::GbtsGeometry,
  @ref Acts::Experimental::GbtsLayerConnection, the binning it hands back in
  `Acts/Seeding/GbtsBinning.hpp`, and the internal `GbtsLayer`.
- Chain following: @ref Acts::Experimental::GbtsTrackingFilter and its internal
  `GbtsEdgeState`.
- Region of interest: @ref Acts::Experimental::GbtsRoiDescriptor.
- Connection-table training: @ref Acts::Experimental::GbtsLayerConnectionTool.
- Examples integration: `ActsExamples::GraphBasedSeedingAlgorithm`, driven from
  `Examples/Scripts/Python/full_chain_itk_Gbts.py`.

A GPU implementation of the same algorithm, using an equivalent
struct-of-arrays layout, lives in the traccc plugin under
`Traccc/device/common/include/traccc/gbts_seeding`.
