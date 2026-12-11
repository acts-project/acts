"""Track finding: the chains from seeding to vertexing."""

from physmon_tests.trackfinding import PhysmonTrackFinding

PhysmonTrackFinding(
    sample="1muon",
    mem_mb=1000,
    seeding=[
        "TruthSmeared",
        "TruthEstimated",
        "GridTriplet",
        "OrthogonalTriplet",
        "Gbts",
    ],
)
PhysmonTrackFinding(
    sample="10muon_50vertices",
    mem_mb=1100,
    seeding=["GridTriplet"],
    ambiguity_solvers=["ambi"],
    vertexing=["ivf_notime", "amvf_gauss_notime", "amvf_grid_time"],
    vertexing_config="vertexing_10muon_50vertices.yml",
)
PhysmonTrackFinding(
    sample="ttbar_pu200",
    mem_mb=1800,
    seeding=["GridTriplet"],
    ambiguity_solvers=["ambi", "ambiML"],
    vertexing=["amvf_gauss_notime", "amvf_grid_time"],
    vertexing_config="vertexing_ttbar_pu200.yml",
)
