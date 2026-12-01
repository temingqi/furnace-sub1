"""Parametric reaction-shaft gas domain and its tagged Gmsh mesh."""

from dataclasses import asdict, dataclass
from math import isclose, isfinite
from pathlib import Path

import gmsh

_GEOMETRY_BODY = Path(__file__).resolve().parents[2] / "assets" / "shaft_geometry.geo.inc"
BOUNDARY_GROUPS = {
    "inlet_central_air": (2, 11),
    "inlet_process_air": (2, 12),
    "inlet_fluidizing_air_particles": (2, 13),
    "shaft_wall": (2, 21),
    "outlet_shaft_bottom": (2, 31),
    "gas_domain": (3, 100),
}


@dataclass(frozen=True, slots=True)
class ShaftGeometry:
    shaft_diameter_m: float = 7.00
    shaft_height_m: float = 7.90
    central_air_radius_m: float = 0.12
    fluidized_feed_radius_m: float = 0.31
    process_air_radius_m: float = 0.55
    inlet_mesh_size_m: float = 0.07
    wall_mesh_size_m: float = 0.55

    def __post_init__(self) -> None:
        if not all(isfinite(value) and value > 0 for value in asdict(self).values()):
            raise ValueError("Shaft dimensions and mesh sizes must be finite and positive.")
        if not (
            self.central_air_radius_m < self.fluidized_feed_radius_m
            < self.process_air_radius_m < self.shaft_diameter_m / 2
        ):
            raise ValueError("Inlet radii must be strictly increasing and inside the shaft radius.")


@dataclass(frozen=True, slots=True)
class MeshGroup:
    dimension: int
    physical_tag: int
    element_count: int


@dataclass(frozen=True, slots=True)
class ShaftMesh:
    shaft_diameter_m: float
    shaft_height_m: float
    node_count: int
    min_cell_quality: float
    groups: dict[str, MeshGroup]


def build_mesh(
    parameters: ShaftGeometry, *, geo_path: Path, mesh_path: Path,
    geometry_source: Path = _GEOMETRY_BODY,
) -> ShaftMesh:
    """Write a standalone GEO and MSH, then reopen the mesh to check its exported groups."""
    if gmsh.isInitialized():
        raise RuntimeError("build_mesh requires its own Gmsh session. Close the current Gmsh session first.")
    header = "// Coordinates and geometry parameters are in metres.\n"
    header += "".join(f"{name} = {value:.12g};\n" for name, value in asdict(parameters).items())
    geo_path.write_text(header + "\n" + geometry_source.read_text(encoding="utf-8"), encoding="utf-8")

    gmsh.initialize(readConfigFiles=False)
    try:
        gmsh.option.setNumber("General.Terminal", 0)
        gmsh.option.setNumber("General.NumThreads", 1)
        gmsh.open(str(geo_path))
        volumes = gmsh.model.getEntities(3)
        if len(volumes) != 1:
            raise RuntimeError("The shaft must define exactly one gas volume.")
        xmin, ymin, zmin, xmax, ymax, zmax = gmsh.model.getBoundingBox(*volumes[0])
        diameter = xmax - xmin
        height = zmax - zmin
        for actual, expected in (
            (diameter, parameters.shaft_diameter_m),
            (ymax - ymin, parameters.shaft_diameter_m),
            (height, parameters.shaft_height_m),
            (zmin, 0.0),
        ):
            if not isclose(actual, expected, rel_tol=1e-8, abs_tol=1e-8):
                raise RuntimeError(f"Shaft geometry mismatch: {actual:g} m != {expected:g} m.")
        _check_boundary_partition(volumes)

        gmsh.model.mesh.generate(3)
        _, cell_arrays, _ = gmsh.model.mesh.getElements(3, volumes[0][1])
        cell_tags = [tag for tags in cell_arrays for tag in tags]
        if not cell_tags:
            raise RuntimeError("Gmsh generated no volume cells.")
        quality = float(min(gmsh.model.mesh.getElementQualities(cell_tags, "minSICN")))
        if quality <= 0:
            raise RuntimeError("The mesh contains degenerate or inverted volume cells.")
        gmsh.write(str(mesh_path))

        gmsh.clear()
        gmsh.open(str(mesh_path))
        groups = _read_mesh_groups()
        node_tags, _, _ = gmsh.model.mesh.getNodes()
        if groups["gas_domain"].element_count != len(cell_tags):
            raise RuntimeError("The exported MSH did not preserve the volume cell count.")
        return ShaftMesh(diameter, height, len(node_tags), quality, groups)
    finally:
        gmsh.finalize()


def _check_boundary_partition(volumes: list[tuple[int, int]]) -> None:
    boundary = {tag for _, tag in gmsh.model.getBoundary(volumes, oriented=False)}
    physical_faces = [
        int(entity)
        for dimension, tag in BOUNDARY_GROUPS.values()
        if dimension == 2
        for entity in gmsh.model.getEntitiesForPhysicalGroup(dimension, tag)
    ]
    if set(physical_faces) != boundary or len(physical_faces) != len(boundary):
        raise RuntimeError("Each exterior face must belong to exactly one physical boundary group.")


def _read_mesh_groups() -> dict[str, MeshGroup]:
    groups = {}
    for dimension, tag in gmsh.model.getPhysicalGroups():
        name = gmsh.model.getPhysicalName(dimension, tag)
        entities = gmsh.model.getEntitiesForPhysicalGroup(dimension, tag)
        count = sum(
            len(tags)
            for entity in entities
            for tags in gmsh.model.mesh.getElements(dimension, int(entity))[1]
        )
        if count == 0:
            raise RuntimeError(f"The exported mesh group {name!r} contains no elements.")
        groups[name] = MeshGroup(dimension, tag, count)
    if {name: (group.dimension, group.physical_tag) for name, group in groups.items()} != BOUNDARY_GROUPS:
        raise RuntimeError("Physical group names or tags were lost during MSH export.")
    return groups
