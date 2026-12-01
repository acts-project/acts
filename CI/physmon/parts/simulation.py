"""Simulation: the particles and vertices of the generators and simulations."""

from physmon_tests.simulation import PhysmonSimulation

PhysmonSimulation(
    script="simulation",
    mem_mb=1500,
    ntuples=[
        dict(
            name="particles_fatras",
            tree="particles",
            config="simulation.yml",
            title="Particles fatras",
        ),
        dict(
            name="particles_geant4",
            tree="particles",
            config="simulation.yml",
            title="Particles geant4",
        ),
        dict(
            name="particles_ttbar",
            tree="particles",
            config="pythia8_ttbar.yml",
            title="Particles ttbar",
        ),
        dict(
            name="vertices_ttbar",
            tree="vertices",
            config="pythia8_ttbar.yml",
            title="Vertices ttbar",
        ),
    ],
)
