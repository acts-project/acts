## Detector Metadata

The `detray::detectors` component provides the detector metadata headers
(`detray/detectors/<name>_metadata.hpp`) that are needed to define a detector type. Only hand-written headers, currently the `telescope_metadata.hpp` test detector type, live in `include/`. All others are generated at build time by the `detray_metadata` package in `codegen/`; see [`codegen/README.md`](codegen/README.md) for its documentation.

## Building

The shipped detector configurations (`default`, `odd`, `toy`, `wire_chamber`) are
always generated automatically. `DETRAY_SUPPORTED_DETECTORS` only selects the detector types to build. These can be the shipped detectors or externally provided detector type configurations (see below). Generated headers are never committed.

### Adding Detectors to the Build

Instruct detray to compile detector type dependent code for specific detector configurations. It will generate the complete detector type for every selected algebra plugin, using `DETRAY_CUSTOM_SCALARTYPE` (default: `float`).

#### Shipped Detectors

The shipped detector types can be selected for the build by appending their names to the `DETRAY_SUPPORTED_DETECTORS` cmake parameter as a semicolon separated list. For example, in order to build the ACTS ODD and some of the detray test detectors (`telescope_detector`, `toy_detector`) specify:

```bash
-DDETRAY_SUPPORTED_DETECTORS='odd_detector;telescope_detector,toy_detector'
```

### Custom Detectors

In order to inject a custom detector type into the build, the camke configuration step has to be handed the path to a metadata generator python script as part of the `DETRAY_SUPPORTED_DETECTORS` list. The python script has to contain a `configure` hook, like in the example below, that fills the metadata `md` object. See the [documentation](codegen/README.md) of the metadata generator for more information on how to define the type in the `configure` hook.

```python
# /path/to/custom_detector.py
from detray_metadata import metadata
from detray_metadata import Type, Algebra, Shape, Material, Accelerator
from detray_metadata import add_silicon_tracker_defaults

def configure(md):
    add_silicon_tracker_defaults(
        md, use_homogeneous_mat=True, use_mat_maps=True, add_trapezoid=True
    )
    [...]
```

To generate a header manually with this script for testing:

```shell
PYTHONPATH=Detray/detectors/codegen \
    python3 Detray/detectors/codegen/generate_metadata.py custom_metadata.hpp --detector /path/to/custom_detector.py:configure
```

In order to have the full detray build pick up the new type, add an entry in `DETRAY_SUPPORTED_DETECTORS`, e.g.
`-DDETRAY_SUPPORTED_DETECTORS='/path/to/custom_detector.py:configure'`. A trailing `_detector` is dropped from the file stem
to form the name, so this produces `detray/detectors/custom_metadata.hpp` with
`detray::custom_metadata`. The name must not reuse a shipped detector name (`default`, `odd`, `toy`, `wire_chamber`). CMake tracks changes to the configuration file.
