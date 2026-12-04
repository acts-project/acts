# Detray Metadata Generator

`detray_metadata` generates the detector metadata headers that define a detray
detector type. It is a build-time code generator, independent of the `detray`
Python bindings in `Detray/python`.

## Vocabulary

| Term | Meaning | Example |
|---|---|---|
| name | the key used in CMake and on the command line | `toy` |
| configuration | Python module `<name>_detector` with a `configure(md)` function | `detray_metadata/configurations/toy_detector.py` |
| metadata | the generated C++ type list | `detray::toy_metadata<algebra_t>` in `detray/detectors/toy_metadata.hpp` |
| detector type | metadata combined with an algebra | `detray::host::detector<detray::toy_metadata<algebra_t>>`, traccc's `toy_detector` |

The detector metadata is a C++ `struct` used by the detray core library as a
template parameter to gather the compile-time information on the capabilities
of the detector modelling, with the `algebra_t` defined according to the linear
algebra backend to be used, for instance the `detray::array<float>` plugin.

A generic metadata type (`default`) can represent all supported detectors, at
the expense of increased build times and slower reconstruction. However, it does not support all possible detector configurations in detray (e.g. grids with non-regular binning). To access any of these configurations, a custom detector type needs to be defined.

## Layout

```
Detray/detectors/
├── include/detray/detectors/      # hand-written metadata headers only (telescope)
├── CMakeLists.txt                 # generates the shipped and external headers
└── codegen/
    ├── generate_metadata.py       # CLI used to generate the metadata (also in the internal codegen manifest)
    └── detray_metadata/
        ├── impl/                  # metadata model and header rendering
        ├── options/               # command line options
        ├── utils/                 # reusable tracker/material defaults
        └── configurations/        # shipped detectors (<name>_detector.py)
```

### Adding a shipped detector

Add `configurations/<name>_detector.py` with a `configure(md)` function, a
manifest unit `Detray/detectors/detray/detectors/<name>_metadata.hpp` with
`"arguments": ["--detector", "<name>"]`, and `<name>` to the list in
`Detray/detectors/CMakeLists.txt`.

### Detector types

`DETRAY_SUPPORTED_DETECTORS` selects the detector types to build. Every entry
is a shipped detector (`<name>_detector` with the names `default`, `odd`,
`telescope`, `toy`, `wire_chamber`) or the metadata configuration of an
external detector (`/path/to/<name>_detector.py:configure`). The
detray tests, benchmarks, tools and python bindings add all shipped detectors automatically.

For every enabled algebra plugin, CMake generates
`detray/detectors/<plugin>/detector_types.hpp`. It defines these detector types
in the namespace
`detray::detectors::<plugin>` (for example
`detray::detectors::array::odd_detector` or
`detray::detectors::array::itk_detector`). The header needs the matching
algebra plugin.

The tuple `supported_detectors` in the same namespace holds only the requested
detector types (without the ones that the tests add). The names of all built
detector types are stored in the global CMake property `DETRAY_DETECTORS`, the
requested ones (`<name>_detector`) in `DETRAY_SUPPORTED_DETECTOR_TYPES`. traccc
passes `TRACCC_SUPPORTED_DETECTORS` to `DETRAY_SUPPORTED_DETECTORS` and builds
its algorithms for `supported_detectors`.

External configurations use the common generator runtime and prebuilt lookup,
but are not part of release pregeneration. They generate locally unless a header
is supplied at
`<prebuilt-dir>/Detray/detectors/detray/detectors/custom_metadata.hpp`; strict
prebuilt mode rejects a missing header.

Alternatively, `detray_metadata` can be imported from a script of your own that
builds a `metadata` object and calls `metadata_generator` directly.

### Metadata Configuration Manual

Generate a metadata representation and dump the header file:

```python
from detray_metadata import metadata, metadata_generator

md = metadata("detector_name")

[...]

metadata_generator(md)
```

A call to `metadata_generator(md, output=None, format_header=True, output_file=None)`
writes the header immediately:

| Argument | Default | Meaning |
|---|---|---|
| `output` | current directory | output directory, the file is `<output>/<name>_metadata.hpp` |
| `output_file` | `None` | exact output path, overrides `output` |
| `format_header` | `True` | run `clang-format -i -style=file` on the header |

#### Command line options

`generate_metadata.py` creates the `metadata` object, calls the
configuration and runs the `metadata_generator`:

| Option | Meaning |
|---|---|
| `--detector NAME` | shipped configuration `detray_metadata/configurations/<NAME>_detector.py` (required, or the next form) |
| `--detector FILE.py:FUNCTION` | external configuration: call `FUNCTION(md)` from `FILE.py`; the name is the file stem without `_detector` |
| `output_file` (positional) | exact output path; disables the formatting; do not use together with `--output` |
| `-o`, `--output DIR` | output directory (must exist); the file is `<DIR>/<name>_metadata.hpp` |
| `-f`, `--format` / `--no-format` | format the header with `clang-format` (default: on) |
| `-v`, `--info` | log level INFO |
| `-vv`, `--debug` | log level DEBUG |

#### General settings

These attributes of `metadata` have defaults. Change them in `configure(md)`
if necessary:

| Attribute | Default | Meaning |
|---|---|---|
| `algebra` | `Algebra.ANY` | linear algebra; `ANY` keeps `algebra_t` as template parameter of the metadata |
| `precision` | `None` | scalar type of a fixed algebra (`Type.SINGLE` or `Type.DOUBLE`) |
| `id_base` | `Type.UINT_LEAST_8` | base type of the type ID enums |
| `nav_link` | `link("single", Type.UINT_LEAST_16)` | volume link in the masks (navigation) |
| `mask_link` | `link("range", Type.UINT_32)` | link from a surface to its mask(s) |
| `material_link` | `link("single", Type.UINT_32)` | link from a surface to its material |

Set a fixed algebra with `md.set_algebra_plugin(Algebra.ARRAY, Type.SINGLE)`.
A link is `link(link_type, data_type)` with `link_type` `"single"` (one index)
or `"range"` (index range). `link` is available from
`detray_metadata.impl.type_helpers`.

#### Type IDs

All `add_*` methods have a `type_id` argument. It sets the position of the
type in its store (masks, material or acceleration structures):

- `type_id=-1` (default): the type goes after the last registered type.
- If `type_id` is already used, the new type gets the next ID and the types
  with the same or higher IDs move up by one.
- The final IDs in the header are consecutive and start at zero, in the
  order of the type IDs.
- A type that is already registered is not added again.

#### Surface shapes

Adding surface shapes for passive or sensitive detector elements or portals between detector sub-volumes:

| Method | Meaning |
|---|---|
| `md.add_sensitive(shape, type_id=-1)` | shape for sensitive surfaces (detector modules) |
| `md.add_passive(shape, type_id=-1)` | shape for passive surfaces (e.g. support material) |
| `md.add_portal(shape, type_id=-1)` | shape for portals between volumes |
| `md.add_shape(shape, type_id)` | shape only, without a surface type |

The shapes of all surface types go into the same mask store.

#### Material

`md.add_material(mat, type_id=-1)` adds a material type to the material store:

- Homogeneous material: `Material.SLAB`, `Material.ROD` and `Material.RAW`
  (for volume material).
- Material maps: `Material.*_MAP2D` (surface material) and `Material.*_MAP3D`
  (volume material). A map with the same local frame as a registered map gets
  the same type ID.

#### Acceleration structures

```python
md.add_accel_struct(
    accel,                    # Accelerator.*
    obj_type="sensitive",     # "sensitive", "passive", "portal" or "volume"
    type_id=-1,
    value_type="surface",     # "surface" or "index"
    is_default=False,
    grid_bin=GridBin.DYNAMIC, # only for grids
    grid_serializer=GridSerializer.SIMPLE,  # only for grids
)
```

- The acceleration structures for `"volume"` always contain indices
  (`value_type="index"`).
- Every object type gets an entry in the `geo_objects` enum. Object types
  with the same acceleration structures share one entry (e.g. portals and
  passives with `BRUTE_FORCE` in the ODD).
- `is_default=True` calls `set_default_accel_struct`.

`md.set_default_accel_struct(accel, obj_type)` sets the default structure for
`"portal"` (surface search) or `"volume"` (volume search). The default for both
is `Accelerator.BRUTE_FORCE`. Other object types are not possible. If the
structure is not registered, the method adds it.

`GridBin.STATIC` has a static bin capacity, set by
`GridBin.STATIC.param["capacity"]` (default: 9). This changes the shared
`GridBin.STATIC` object (see `configurations/toy_detector.py`).

#### Available types

All types are in `detray_metadata`.

`Shape`:

| Name | C++ type | Description |
|---|---|---|
| `ANNULUS` | `detray::annulus2D` | stereo annulus (ITk strips) (r, phi) |
| `CONCENTRIC_CYLINDER` | `detray::concentric_cylinder2D` | 2D cylinder at the origin, no rotation, one intersection (r*phi, z) |
| `CUBOID` | `detray::cuboid3D` | 3D cuboid (x, y, z) |
| `CYLINDER2D` | `detray::cylinder2D` | 2D cylinder, any placement (r*phi, z) |
| `CYLINDER3D` | `detray::cylinder3D` | 3D cylinder (r, phi, z) |
| `DRIFT_CELL` | `detray::line_square` | line with square cross section (+-r, z) |
| `STRAW_TUBE` | `detray::line_circular` | line with circular cross section (+-r, z) |
| `RECTANGLE` | `detray::rectangle2D` | 2D rectangle (x, y) |
| `RING` | `detray::ring2D` | 2D ring or disc (r, phi) |
| `TRAPEZOID` | `detray::trapezoid2D` | 2D trapezoid (x, y) |
| `UNBOUNDED` | `detray::unbounded` | any shape, always inside |
| `UNMASKED` | `detray::unmasked` | no shape |

`Material`:

| Name | C++ type | Description |
|---|---|---|
| `SLAB` | `detray::material_slab` | material slab with a thickness |
| `ROD` | `detray::material_rod` | material with circular cross section and a radius |
| `RAW` | `detray::material` | raw material, e.g. homogeneous volume material |
| `ANNULUS_MAP2D` | `detray::material_map` | surface material map, annulus (polar 2D) |
| `CONCENTIRC_CYLINDER_MAP2D` | `detray::material_map` | surface material map, concentric cylinder |
| `CYLINDER_MAP2D` | `detray::material_map` | surface material map, cylinder 2D |
| `DISC_MAP2D` | `detray::material_map` | surface material map, disc (polar 2D) |
| `RECTANGLE_MAP2D` | `detray::material_map` | surface material map, rectangle (Cartesian 2D) |
| `TRAPEZOID_MAP2D` | `detray::material_map` | surface material map, trapezoid (Cartesian 2D) |
| `CYLINDER_MAP3D` | `detray::material_map` | volume material map, cylinder 3D |
| `CUBOID_MAP3D` | `detray::material_map` | volume material map, cuboid 3D |

`Accelerator`:

| Name | C++ type | Description |
|---|---|---|
| `BRUTE_FORCE` | `detray::brute_force` | test all registered objects |
| `CONCENTRIC_CYLINDER_GRID2D` | `detray::spatial_grid` | surface grid, concentric cylinder (barrel) |
| `CYLINDER_GRID2D` | `detray::spatial_grid` | surface grid, cylinder 2D (barrel) |
| `CYLINDER_GRID3D` | `detray::spatial_grid` | grid, cylinder 3D (e.g. volume search) |
| `DISC_GRID2D` | `detray::spatial_grid` | surface grid, disc (endcap) |
| `RECTANGLE_GRID2D` | `detray::spatial_grid` | surface grid, rectangle (telescope) |
| `CUBOID_GRID3D` | `detray::spatial_grid` | grid, cuboid 3D (telescope) |

`GridBin` and `GridSerializer`:

| Name | C++ type | Description |
|---|---|---|
| `GridBin.SINGLE` | `detray::bins::single` | one entry per bin |
| `GridBin.STATIC` | `detray::bins::static_array` | static bin capacity (default: 9) |
| `GridBin.DYNAMIC` | `detray::bins::dynamic_array` | dynamic bin capacity |
| `GridSerializer.SIMPLE` | `detray::simple_serializer` | simple serializer |

`Algebra`: `ANY` (template parameter), `ARRAY`, `EIGEN`, `FASTOR`, `SMATRIX`,
`VC_AOS`, `VC_SOA`.

`Type`: `SINGLE` (`float`), `DOUBLE` (`double`), `UINT_8` ... `UINT_128`
(`std::uint<N>_t`) and `UINT_LEAST_8` ... `UINT_LEAST_128`
(`std::uint_least<N>_t`).

#### Default types

These functions add the types that a detector class usually needs. Each
function changes a given `metadata` object only one time.

| Function | Added types |
|---|---|
| `add_silicon_tracker_defaults(md, use_mat_maps=False, use_homogeneous_mat=False, add_trapezoid=False)` | sensitive `RECTANGLE` (and `TRAPEZOID` with `add_trapezoid`); portals `CONCENTRIC_CYLINDER`, `RING`; `BRUTE_FORCE` for portals (default) and passives; sensitive `CONCENTRIC_CYLINDER_GRID2D` and `DISC_GRID2D`; volume `CYLINDER_GRID3D` with `GridBin.SINGLE` (default); maps `CONCENTIRC_CYLINDER_MAP2D`, `DISC_MAP2D` with `use_mat_maps`; `SLAB` with `use_homogeneous_mat` |
| `add_wire_chamber_defaults(md, use_mat_maps=False, use_homogeneous_mat=False)` | sensitive `DRIFT_CELL`, `STRAW_TUBE`; portals `CONCENTRIC_CYLINDER`, `RING`; `BRUTE_FORCE` for portals (default) and passives; sensitive `CONCENTRIC_CYLINDER_GRID2D`; volume `CYLINDER_GRID3D` (default); `ROD`; maps `CONCENTIRC_CYLINDER_MAP2D`, `DISC_MAP2D` with `use_mat_maps`; `RAW` with `use_homogeneous_mat` |
| `add_calorimeter_defaults(md, use_mat_maps=False, use_homogeneous_mat=False)` | sensitive `RECTANGLE`, `TRAPEZOID`; portals `CONCENTRIC_CYLINDER`, `RING`; `BRUTE_FORCE` for portals (default) and passives; map `CYLINDER_MAP3D` with `use_mat_maps`; `RAW` with `use_homogeneous_mat` |
| `add_telescope_detector_defaults(md, use_mat_maps=False, use_homogeneous_mat=False)` | sensitive and portal `RECTANGLE`; `BRUTE_FORCE` for portals (default), passives, sensitives and volumes (default); map `RECTANGLE_MAP2D` with `use_mat_maps`; `SLAB` with `use_homogeneous_mat` |
