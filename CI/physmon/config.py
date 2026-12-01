"""What physmon runs: creating a test is all it takes.

Each test is a sample, by its short name in SAMPLES of physmon_tests/common.py,
with the parameters it runs with; physmon_tests/<type>.py lists them. A new
comparison fails until its reference is published.
"""

from physmon_tests.common import Input
from physmon_tests.simulation import Simulation
from physmon_tests.trackfinding import TrackFinding
from physmon_tests.truth_tracking import FitterComparison, TruthTracking

# Only read by the GSF fits, never compared.
SIMULATION_GSF = Input(
    script="simulation_gsf", path="simulation/1electron", mem_mb=1400
)

# ---- simulation -------------------------------------------------------------

Simulation(
    script="simulation",
    mem_mb=1500,
    ntuples={
        "simulation.yml": ["particles_fatras", "particles_geant4"],
        "pythia8_ttbar.yml": ["particles_ttbar", "vertices_ttbar"],
    },
)

# ---- truth tracking ---------------------------------------------------------

TruthTracking(sample="1muon", fitters=["kf", "gx2f"], refitters=["kf"], mem_mb=1600)
FitterComparison(
    sample="1muon",
    script="trackfitting_gx2f_vs_kf",
    mem_mb=1000,
    title="GX2F vs KF",
    fitters=("GX2F", "KF"),
)
TruthTracking(
    sample="1electron",
    fitters=["gsf"],
    refitters=["gsf"],
    mem_mb=1800,
    input=SIMULATION_GSF,
)

# ---- track finding ----------------------------------------------------------

TrackFinding(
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
TrackFinding(
    sample="4muon_50vertices",
    mem_mb=1100,
    seeding=["GridTriplet"],
    ambiguity_solvers=["ambi"],
    vertexing=["ivf_notime", "amvf_gauss_notime", "amvf_grid_time"],
    vertexing_config="vertexing_4muon_50vertices.yml",
)
TrackFinding(
    sample="ttbar_pu200",
    mem_mb=1800,
    seeding=["GridTriplet"],
    ambiguity_solvers=["ambi", "ambiML"],
    vertexing=["amvf_gauss_notime", "amvf_grid_time"],
    vertexing_config="vertexing_ttbar_pu200.yml",
)
