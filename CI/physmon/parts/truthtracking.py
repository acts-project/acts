"""Truth tracking: the fitters on truth tracks."""

from physmon_tests.common import Input
from physmon_tests.truth_tracking import (
    PhysmonFitterComparison,
    PhysmonTruthTracking,
)

# Only read by the GSF fits, never compared.
SIMULATION_GSF = Input(
    script="simulation_gsf", path="simulation/1electron", mem_mb=1400
)

PhysmonTruthTracking(
    sample="1muon", fitters=["kf", "gx2f"], refitters=["kf"], mem_mb=1600
)
PhysmonFitterComparison(
    sample="1muon",
    script="trackfitting_gx2f_vs_kf",
    mem_mb=1000,
    title="GX2F vs KF",
    fitters=("GX2F", "KF"),
)
PhysmonTruthTracking(
    sample="1electron",
    fitters=["gsf"],
    refitters=["gsf"],
    mem_mb=1800,
    input=SIMULATION_GSF,
)
