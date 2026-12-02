# ACTS Geant4 integration status

**2 December 2026.** Persistent serial Geant4 runs have landed. The serial session and event-ownership refactor is the next PR to review. Native workers and generator-prescribed decays have been demonstrated together in a separate draft. Three macOS test failures remain open on the native-worker path.

## Pull requests

| PR | State | Review scope and checks |
| --- | --- | --- |
| [#6375](https://github.com/acts-project/acts/pull/6375) | Merged 26 November | Reuses one Geant4 run across ACTS events. Run callbacks bracket the full run. |
| [#6611](https://github.com/acts-project/acts/pull/6611) | Draft against `main`, `f38341cbf1` | Serial session and event ownership. 32 checks passed, four skipped, and the policy bot is pending. |
| [#6597](https://github.com/acts-project/acts/pull/6597) | Aggregate draft against `main`, `74b637323b` | End-to-end reference for native workers, HepMC3 decays, and ODD reconstruction. 32 checks passed, two skipped, macOS failed, and the policy bot is pending. |
| [#6589](https://github.com/acts-project/acts/pull/6589) | Strategy draft | Design rationale and intended sequence. 33 checks passed, two skipped, and the policy bot is pending. |

## What the serial refactor establishes

The ACTS algorithm reads particles from the event WhiteBoard and lends them to the serial session for one transport call. Geant4 actions access that event through a scoped context. On success the algorithm takes ownership of the output and publishes it. If transport throws, unwinding releases the binding. Custom actions using the old shared event store need to migrate to the context. The change is confined to ACTS Examples and preserves the Core API. [Serial refactor](https://github.com/acts-project/acts/pull/6611/files)

All five focused CTests passed on Linux with Geant4 11.4.3, including exception cleanup, step-limit restoration, shared-handle reuse, action ordering, and event-output isolation. A comparison against `main` at `73c635289e` used the same seed and four-plane telescope for 12 events, with eight incident muons per event and a separate geantino material run. All 82 ROOT branches matched bit for bit across the particle records, 391 simulated hits, and 96 material tracks. [Validation details](https://github.com/acts-project/acts/pull/6611)

## What the aggregate draft demonstrates

- **Event concurrency.** Four native Geant4 workers reached 30.35 events/s versus 9.56 serially on the 96-event ODD tracker benchmark. All 155 compared particle, hit, and fitted-track fields matched bit for bit. These timings are from one Ryzen 7 5800X with Geant4 11.4.3. [Benchmark and configuration](https://github.com/acts-project/acts/pull/6597)
- **Prescribed decay kinematics.** All 12,000 isolated, forced K-short decays produced the prescribed charged-pion pair. Mean pion momentum in the parent rest frame was 205.9712 MeV/c and mean proper flight length was 26.83 ± 0.24 mm. [Kinematics plots](https://github.com/paulgessinger/acts/blob/2393a83c0b9cdc96ea25b5f932546d31289588e5/docs/figures/ks-kinematics.png)
- **Reconstruction.** In 1,024 hadronic Z events, 102 of 1,136 prescribed pion pairs had unique, charge-correct reconstructed tracks for both daughters. Truth identified the pairs. The fitted helices gave a median dipion mass of 497.81 MeV/c² and a median 3D decay-vertex error of 0.14 mm. [Mass and vertex plots](https://github.com/paulgessinger/acts/blob/2393a83c0b9cdc96ea25b5f932546d31289588e5/docs/figures/ks-reconstruction.png)
- **Open failure.** On macOS, `Geant4NativeSimulationSession`, `Geant4NativeSimulationEmpty`, and `Geant4NativeSimulationStartupFailure` aborted with `mutex lock failed: Invalid argument`. The log establishes the symptom. The underlying cause still needs investigation before landing native workers. [Failed job](https://github.com/acts-project/acts/actions/runs/46034750803/job/140627478117)

## Remaining review sequence

| Slice | Dependency | Acceptance checkpoint |
| --- | --- | --- |
| Serial session and event ownership | Ready for review in #6611 | Review the scoped action context and exception paths against the seeded equivalence result. |
| HepMC3 decay graph and conversion | Can open directly against main | Test selected single-parent decay trees, units, proper time, four-momentum conservation, and default flat conversion for live and file input. |
| ROOT direct-parent barcode I/O | Can open directly against main | Round-trip parent identities and read files written before the optional branches existed. |
| Native Geant4 workers | Builds on #6611 | Exercise bounded handover, cancellation, startup, and shutdown with flat events. Resolve the macOS failure and compare outputs against serial transport. |
| Prescribed decay transport | Needs the session and HepMC3 graph | Validate parent transport and daughter identities in serial mode, including suspended tracks. Repeat with workers once both pieces land. |
| ODD integration and K-short validation | Needs transport and ancestry persistence | Reproduce the two-body, displaced-vertex, and reconstructed-mass plots from the split implementation. |
