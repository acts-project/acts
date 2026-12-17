"""Simulation: histograms of the ntuples that physmon_simulation.py writes."""

from jobs import compare, plot, producer

job = producer(script="simulation", path="simulation", mem_mb=1500)

for ntuple, tree, config, title in [
    ("particles_fatras", "particles", "simulation.yml", "Particles fatras"),
    ("particles_geant4", "particles", "simulation.yml", "Particles geant4"),
    ("particles_ttbar", "particles", "pythia8_ttbar.yml", "Particles ttbar"),
    ("vertices_ttbar", "vertices", "pythia8_ttbar.yml", "Vertices ttbar"),
]:
    compare(
        group="Simulation",
        title=title,
        producer=job,
        plot=plot(job=job, ntuple=ntuple, tree=tree, config=config),
    )
