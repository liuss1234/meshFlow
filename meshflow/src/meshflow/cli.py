"""Command line interface shared by humans and agents."""

from __future__ import annotations

import json
from pathlib import Path

import typer

from .geometry import load_geometry
from .runner import export_case, inspect_case, run_recipe, validate_case

app = typer.Typer(add_completion=False, help="Agent-first CFD preprocessing.")


def _print_json(value) -> None:
    typer.echo(json.dumps(value, ensure_ascii=False, indent=2))


@app.command()
def inspect(
    path: Path = typer.Argument(..., help="STEP, STP or BREP file"),
    units: str = typer.Option("mm", help="Units used for plain BREP files"),
    json_output: bool = typer.Option(False, "--json", help="Machine-readable output"),
) -> None:
    """List CAD faces, areas, centroids and stable fingerprints."""
    model = load_geometry(path, units)
    data = model.as_dict()
    if json_output:
        _print_json(data)
        return
    typer.echo(f"{path}  unit={data['unit_name']}  faces={len(data['faces'])}")
    typer.echo(f"bbox={data['bbox']}")
    for face in data["faces"]:
        typer.echo(
            f"  {face['face_id']:>3}  {face['name']:<20} {face['surface_type']:<10} "
            f"area={face['area']:.6g}  centroid={face['centroid']}"
        )


@app.command()
def run(
    recipe: Path = typer.Argument(..., help="recipe.json"),
    out: Path = typer.Option(Path("case"), "--out", "-o", help="Output case directory"),
    json_output: bool = typer.Option(False, "--json", help="Machine-readable output"),
) -> None:
    """Generate a mesh, polyMesh and CGNS from a recipe."""
    try:
        manifest = run_recipe(recipe, out)
    except Exception as exc:
        typer.echo(f"error: {exc}", err=True)
        raise typer.Exit(1) from exc
    data = manifest.model_dump()
    if json_output:
        _print_json(data)
        return
    typer.echo(f"status={data['status']}  job={data['job_id']}")
    typer.echo(f"quality={json.dumps(data['quality'], ensure_ascii=False)}")
    for artifact in data["artifacts"]:
        typer.echo(f"  {artifact['path']}")
    for warning in data["warnings"]:
        typer.echo(f"  warning: {warning}", err=True)


@app.command()
def validate(
    case: Path = typer.Argument(..., help="Case directory produced by meshflow run"),
    json_output: bool = typer.Option(False, "--json", help="Machine-readable output"),
) -> None:
    """Check a saved polyMesh and print quality metrics."""
    try:
        quality = validate_case(case)
    except Exception as exc:
        typer.echo(f"error: {exc}", err=True)
        raise typer.Exit(1) from exc
    if json_output:
        _print_json(quality)
        return
    typer.echo(json.dumps(quality, ensure_ascii=False, indent=2))


@app.command()
def show(
    case: Path = typer.Argument(..., help="Case directory produced by meshflow run"),
    json_output: bool = typer.Option(True, "--json/--no-json", help="Machine-readable output"),
) -> None:
    """Show the manifest of a saved case."""
    data = inspect_case(case)
    if json_output:
        _print_json(data)
        return
    typer.echo(f"status={data.get('status')}  job={data.get('job_id')}")
    typer.echo(json.dumps(data.get("quality", {}), ensure_ascii=False, indent=2))


@app.command("export")
def export_cmd(
    case: Path = typer.Argument(..., help="Case directory produced by meshflow run"),
    target: Path = typer.Option(Path("mesh.cgns"), "--target", "-t"),
    mode: str = typer.Option("poly", help="CGNS mode: poly or compat"),
) -> None:
    """Export a saved case to CGNS."""
    try:
        path = export_case(case, target, mode)
    except Exception as exc:
        typer.echo(f"error: {exc}", err=True)
        raise typer.Exit(1) from exc
    typer.echo(str(path))


@app.command("interfaces")
def interfaces_cmd(
    case: Path = typer.Argument(..., help="Multi-region case directory"),
) -> None:
    """Print the authoritative region/patch and motion coupling document."""
    path = case / "interfaces.json"
    if not path.exists():
        typer.echo(f"error: interfaces.json not found under {case}", err=True)
        raise typer.Exit(1)
    _print_json(json.loads(path.read_text(encoding="utf-8")))


@app.command("fan-demo")
def fan_demo(
    directory: Path = typer.Argument(..., help="Directory for synthetic fan inputs"),
    motion: str = typer.Option("mrf", help="Interface motion: fixed, mrf or sliding"),
    boundary_layer: bool = typer.Option(False, "--boundary-layer/--no-boundary-layer"),
    run_case: bool = typer.Option(False, "--run/--no-run", help="Generate the mesh after writing inputs"),
    out: Path = typer.Option(Path("fan_case"), "--out", "-o"),
) -> None:
    """Write a reproducible rotor/stator fan recipe, optionally generating its mesh."""
    from .fan import write_synthetic_fan

    if motion not in {"fixed", "mrf", "sliding"}:
        typer.echo("error: motion must be fixed, mrf or sliding", err=True)
        raise typer.Exit(1)
    recipe = write_synthetic_fan(directory, motion=motion, boundary_layer=boundary_layer)
    if not run_case:
        typer.echo(str(recipe))
        return
    manifest = run_recipe(recipe, out)
    _print_json(manifest.model_dump())


@app.command("verify-exchange")
def verify_exchange_cmd(
    case: Path = typer.Argument(..., help="Multi-region case directory"),
    angles: str = typer.Option("0,15,30,45", help="Sliding angles in degrees"),
    motions: str = typer.Option("", help="Comma-separated scenarios; default uses configured motion"),
    output: Path = typer.Option(Path("exchange_report.json"), "--output", "-o"),
) -> None:
    """Run the synthetic field-exchange adapter, not a coupled CFD solver."""
    from .exchange import verify_exchange

    try:
        report = verify_exchange(
            case,
            angles_degrees=[float(value) for value in angles.split(",") if value],
            motions=tuple(value for value in motions.split(",") if value) or None,
            output=output,
        )
    except Exception as exc:
        typer.echo(f"error: {exc}", err=True)
        raise typer.Exit(1) from exc
    _print_json(report)
    if not report["pass"]:
        raise typer.Exit(2)


@app.command()
def gui(
    project: Path | None = typer.Argument(None, help="Optional project JSON to open on start"),
) -> None:
    """Start the PySide6+VTK desktop application."""
    try:
        from .gui import main as gui_main
    except ImportError as exc:
        typer.echo("error: install meshflow[gui] to use the desktop application", err=True)
        raise typer.Exit(1) from exc
    argv = ["meshflow-gui"] + ([str(project)] if project else [])
    raise typer.Exit(gui_main(argv))


@app.command()
def check(
    case: Path = typer.Argument(..., help="Case directory produced by meshflow run"),
    criteria: Path | None = typer.Option(None, "--criteria", help="JSON file overriding thresholds"),
    json_output: bool = typer.Option(False, "--json", help="Machine-readable output"),
) -> None:
    """Run checkMesh-style topology and quality checks with published thresholds."""
    from .checks import Criteria, check_case

    try:
        overrides = Criteria.from_json(criteria) if criteria else None
        result = check_case(case, overrides)
    except Exception as exc:
        typer.echo(f"error: {exc}", err=True)
        raise typer.Exit(1) from exc
    if json_output:
        _print_json(result)
    else:
        for name, report in result["regions"].items():
            typer.echo(f"== {name}: {report['status']} ==")
            typer.echo(
                f"  cells={report['topology']['cells']} "
                f"non_ortho_max={report['metrics']['max_non_orthogonality']:.3f} "
                f"skew_max={report['metrics']['max_skewness']:.3f} "
                f"aspect_max={report['metrics']['max_aspect_ratio']:.1f}"
            )
            for item in report["violations"]:
                typer.echo(
                    f"  [{item['severity']}] {item['check']}={item['value']:.6g} "
                    f"limit={item['limit']} {item.get('unit', '')} sample={item.get('sample')}"
                )
        for name, item in result.get("interfaces", {}).items():
            typer.echo(
                f"== interface {name}: coverage={item['coverage']:.4%} "
                f"max_gap={item['max_gap']:.4g} size_ratio={item['size_ratio']:.3g} "
                f"motion={item['motion']} conformity={item['resolved_conformity']}"
            )
        typer.echo(f"pass={result['pass']}")
    if not result["pass"]:
        raise typer.Exit(1)


@app.command()
def mcp() -> None:
    """Start the Model Context Protocol server over stdio."""
    from .mcp_server import run

    run()


if __name__ == "__main__":
    app()
