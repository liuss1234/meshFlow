"""MCP tools exposed to agents.

The tools are intentionally thin wrappers around the same functions used by the
CLI.  This keeps agent behaviour reproducible and makes every tool scriptable.
"""

from __future__ import annotations

from pathlib import Path

from mcp.server.mcpserver import MCPServer

from .geometry import load_geometry
from .runner import export_case, inspect_case, run_recipe, validate_case

server = MCPServer("meshflow")


@server.tool()
def mesh_import_cad(path: str, units: str = "mm") -> dict:
    """Import STEP/BREP geometry and return faces with stable fingerprints."""
    model = load_geometry(path, units)
    return model.as_dict()


@server.tool()
def mesh_generate(recipe: str, out_dir: str) -> dict:
    """Run a recipe JSON file and return the case manifest."""
    manifest = run_recipe(recipe, out_dir)
    return manifest.model_dump()


@server.tool()
def mesh_inspect(case_dir: str) -> dict:
    """Read the manifest and summary metrics of a generated case."""
    return inspect_case(case_dir)


@server.tool()
def mesh_validate(case_dir: str) -> dict:
    """Check a saved polyMesh and return quality metrics."""
    return validate_case(case_dir)


@server.tool()
def mesh_export(case_dir: str, target: str, mode: str = "poly") -> dict:
    """Export a saved case to CGNS. mode='poly' uses NGON_n/NFACE_n; 'compat' uses fixed cells."""
    path = export_case(case_dir, target, mode)
    return {"path": str(Path(path))}


@server.tool()
def mesh_fan_demo(
    directory: str, motion: str = "mrf", boundary_layer: bool = False
) -> dict:
    """Write a synthetic rotor/stator fan geometry and recipe for reproducible tests."""
    from .fan import write_synthetic_fan

    path = write_synthetic_fan(directory, motion=motion, boundary_layer=boundary_layer)
    return {"recipe": str(path)}


@server.tool()
def mesh_verify_exchange(
    case_dir: str,
    angles_degrees: list[float] | None = None,
    motions: list[str] | None = None,
) -> dict:
    """Verify ordinary field interpolation synthetically; does not run a CFD solver."""
    from .exchange import verify_exchange

    return verify_exchange(
        case_dir,
        angles_degrees=angles_degrees or (0.0, 15.0, 30.0, 45.0),
        motions=tuple(motions) if motions else None,
    )


@server.tool()
def mesh_check(case_dir: str, criteria: str | None = None) -> dict:
    """Run checkMesh-style topology/quality checks; criteria is an optional JSON file path."""
    from .checks import Criteria, check_case

    overrides = Criteria.from_json(criteria) if criteria else None
    return check_case(case_dir, overrides)


@server.tool()
def mesh_interfaces(case_dir: str) -> dict:
    """Return the authoritative region/patch, motion and conformity coupling document."""
    path = Path(case_dir) / "interfaces.json"
    if not path.exists():
        raise FileNotFoundError(f"interfaces.json not found under {case_dir}")
    import json

    return json.loads(path.read_text(encoding="utf-8"))


def run() -> None:
    server.run("stdio")


if __name__ == "__main__":
    run()
