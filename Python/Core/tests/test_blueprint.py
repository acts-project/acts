import math

import pytest

import acts

mm = acts.UnitConstants.mm
m = acts.UnitConstants.m
degree = acts.UnitConstants.degree

bv = acts.AxisDirection

gctx = acts.GeometryContext.dangerouslyDefaultConstruct()
logLevel = acts.logging.VERBOSE


def test_python_sensitive_modules_in_layer_blueprint():
    surfaces = []
    for i in range(8):
        phi = i * math.tau / 8
        transform = (
            acts.Transform3(acts.Vector3(50 * math.cos(phi), 50 * math.sin(phi), 0))
            * acts.AngleAxis3(phi + math.pi / 2, acts.Vector3(0, 0, 1))
            * acts.AngleAxis3(math.pi / 2, acts.Vector3(1, 0, 0))
        )
        surface = acts.Surface.createPlane(transform, acts.RectangleBounds(10, 20))
        surface.assignIsSensitive(True)
        surfaces.append(surface)

    root = acts.Blueprint(envelope=acts.ExtentEnvelope(r=[1 * mm, 1 * mm]))
    layer = root.addLayer("sensitive-barrel")
    layer.layerType = acts.LayerBlueprintNode.LayerType.Cylinder
    layer.surfaces = surfaces
    layer.envelope = acts.ExtentEnvelope(r=[1 * mm, 1 * mm], z=[1 * mm, 1 * mm])
    options = acts.BlueprintOptions()
    options.defaultNavigationPolicyFactory = acts.NavigationPolicyFactory.make().add(
        acts.TryAllNavigationPolicy
    )
    geometry = root.construct(options, gctx, level=acts.logging.WARNING)
    visited = []
    geometry.visitSurfaces(visited.append)
    assert len(visited) == len(surfaces)
    assert all(surface.isSensitive for surface in visited)
    assert all(surface.geometryId.sensitive != 0 for surface in visited)
    assert len({surface.geometryId.value for surface in visited}) == len(surfaces)


def test_zdirection_container_blueprint(tmp_path):

    def write(root: acts.BlueprintNode, stage: int):
        gz = tmp_path / f"blueprint_{stage}.dot"
        print(gz)
        with gz.open("w") as fh:
            root.graphviz(fh)

    base = acts.Transform3.Identity()

    root = acts.Blueprint(envelope=acts.ExtentEnvelope(r=[10 * mm, 10 * mm]))
    assert root.depth == 0

    barrel = root.addCylinderContainer("Barrel", direction=bv.AxisR)

    assert barrel.depth == 1

    r = 25 * mm
    for i in range(1, 3):
        r += 50 * mm
        bounds = acts.CylinderVolumeBounds(r, r + 20 * mm, 200 * mm)
        vol = barrel.addStaticVolume(base, bounds, name=f"Barrel_{i}")
        assert vol.depth == 2

    write(barrel, 1)

    root.clearChildren()

    assert barrel.depth == 0

    det = root.addCylinderContainer("Detector", direction=bv.AxisZ)

    assert det.depth == 1

    with det.CylinderContainer("nEC", direction=bv.AxisZ) as ec:
        assert ec.depth == 2
        z = -200
        for i in range(1, 3):
            z -= 200 * mm
            bounds = acts.CylinderVolumeBounds(100 * mm, 150 * mm, 50 * mm)

            trf = base * acts.Translation3(acts.Vector3(0, 0, z))

            vol = ec.addStaticVolume(trf, bounds, name=f"nEC_{i}")
            assert vol.depth == 3

        write(ec, 2)

    det.addChild(barrel)
    assert barrel.depth == 2

    write(det, 3)

    with det.CylinderContainer("pEC", direction=bv.AxisZ) as ec:
        assert ec.depth == 2
        z = 200
        for i in range(1, 3):
            z += 200 * mm
            bounds = acts.CylinderVolumeBounds(100 * mm, 150 * mm, 50 * mm)

            trf = base * acts.Translation3(acts.Vector3(0, 0, z))

            vol = ec.addStaticVolume(trf, bounds, name=f"pEC_{i}")
            assert vol.depth == 3

    write(root, 4)


def test_optional_material_keys(tmp_path):
    import json

    acts_json = pytest.importorskip("acts.json")
    root = acts.Blueprint(envelope=acts.ExtentEnvelope(r=[1 * mm, 2 * mm]))
    designator = root.addMaterial("material")
    axis = acts.AxisSpec.DeferredEquidistant(4)
    designator.configureFace(
        acts.CylinderVolumeBounds.Face.OuterCylinder,
        axis,
        axis,
        materialKey="barrel/outer",
    )
    # Existing calls and explicit None remain valid.
    designator.configureFace(acts.CylinderVolumeBounds.Face.NegativeDisc, axis, axis)
    designator.configureFace(
        acts.CylinderVolumeBounds.Face.PositiveDisc, axis, axis, materialKey=None
    )
    with pytest.raises(ValueError, match="already configured"):
        designator.configureFace(
            acts.CylinderVolumeBounds.Face.OuterCylinder, axis, axis, "duplicate"
        )
    designator.addStaticVolume(
        acts.Transform3.Identity(),
        acts.CylinderVolumeBounds(10 * mm, 20 * mm, 30 * mm),
        name="barrel",
    )
    geometry = root.construct(acts.BlueprintOptions(), gctx, level=acts.logging.WARNING)
    keyed = {}

    def collect(surface):
        material = surface.surfaceMaterial
        if (
            isinstance(
                material, (acts.ProtoSurfaceMaterial, acts.ProtoGridSurfaceMaterial)
            )
            and material.materialKey is not None
        ):
            keyed[material.materialKey] = surface

    geometry.visitSurfaces(collect, False)
    assert set(keyed) == {"barrel/outer"}
    assert keyed["barrel/outer"].surfaceMaterial.materialKey == "barrel/outer"

    def legacy_section(name):
        return {
            "acts-geometry-hierarchy-map": {
                "format-version": 0,
                "value-identifier": name,
            },
            "entries": [],
        }

    payload = {
        "type": "homogeneous",
        "mapMaterial": True,
        "data": [[{"material": None, "thickness": 0.0}]],
    }
    document = {
        "Surfaces": legacy_section("Material Surface Map"),
        "Volumes": legacy_section("Material Volume Map"),
        "KeyedSurfaces": [
            {"key": key, "geometry_id": 999, "material": payload}
            for key in ["barrel/outer", "unused/other-detector"]
        ],
    }
    path = tmp_path / "material.json"
    path.write_text(json.dumps(document))
    with pytest.warns(DeprecationWarning, match="Legacy JSON material APIs"):
        loader = acts_json.JsonMaterialDecorator(
            acts_json.MaterialMapJsonConverter.Config(), str(path), acts.logging.WARNING
        )
    loader.materialMaps.apply(geometry)
    assert isinstance(
        keyed["barrel/outer"].surfaceMaterial, acts.HomogeneousSurfaceMaterial
    )


def test_material_averaging():
    root = acts.Blueprint(envelope=acts.ExtentEnvelope(r=[1 * mm, 2 * mm]))
    designator = root.addMaterial("material")
    axis = acts.AxisSpec.DeferredEquidistant(4)
    Face = acts.CylinderVolumeBounds.Face
    designator.configureFace(
        Face.OuterCylinder,
        axis,
        axis,
        materialKey="outer",
        averaging=acts.MaterialAveraging.ElectronColumn,
    )
    designator.configureFace(Face.NegativeDisc, axis, axis, "negative")
    designator.configureFace(
        Face.PositiveDisc, axis, axis, None, acts.MaterialAveraging.ElectronColumn
    )
    designator.addStaticVolume(
        acts.Transform3.Identity(),
        acts.CylinderVolumeBounds(10 * mm, 20 * mm, 30 * mm),
        name="barrel",
    )
    geometry = root.construct(acts.BlueprintOptions(), gctx, level=acts.logging.WARNING)
    averaging = {}

    def collect(surface):
        material = surface.surfaceMaterial
        if isinstance(material, acts.ProtoGridSurfaceMaterial):
            averaging[material.materialKey] = material.averaging

    geometry.visitSurfaces(collect, False)
    assert averaging == {
        "outer": acts.MaterialAveraging.ElectronColumn,
        "negative": acts.MaterialAveraging.Thickness,
        None: acts.MaterialAveraging.ElectronColumn,
    }


@pytest.mark.parametrize(
    "lookup_type", [acts.LinearVolumeLookup, acts.RzGridVolumeLookup]
)
@pytest.mark.parametrize("local", [False, True])
def test_volume_lookup_factory_ownership(tmp_path, lookup_type, local):
    import gc

    root = acts.Blueprint(
        envelope=acts.ExtentEnvelope(r=[1 * mm, 1 * mm], z=[1 * mm, 1 * mm])
    )
    child = root.addStaticVolume(
        acts.Transform3.Identity(),
        acts.CylinderVolumeBounds(0, 20 * mm, 30 * mm),
        name="inner",
    )
    wrappers = []
    calls = []

    def factory(context, volume, logger):
        config = lookup_type.Config()
        if lookup_type is acts.LinearVolumeLookup:
            config.warningThreshold = None
            lookup = lookup_type(config, volume, logger)
        else:
            lookup = lookup_type(config, context, volume, logger)
        wrappers.append(lookup)
        calls.append(volume)
        return lookup

    node = child if local else root
    node.volumeLookupFactory = factory
    geometry = root.construct(acts.BlueprintOptions(), gctx, level=acts.logging.WARNING)
    assert len(calls) == 1
    # C++ now owns the lookup; dropping its Python wrapper must not destroy it.
    wrappers.clear()
    calls.clear()
    del factory, node, child, root
    gc.collect()
    path = tmp_path / "navigation.csv"
    acts.pseudoNavigation(geometry, gctx, path, runs=1, logLevel=acts.logging.WARNING)
    assert len(path.read_text().splitlines()) > 1


@pytest.mark.parametrize("threshold", [None, 0, 64])
def test_linear_lookup_warning_threshold(threshold):
    config = acts.LinearVolumeLookup.Config()
    config.warningThreshold = threshold
    assert config.warningThreshold == threshold
