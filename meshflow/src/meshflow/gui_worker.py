"""GUI 独立任务入口；网格核心不会导入本模块。"""

from __future__ import annotations

import argparse
import json
import os
import shutil
import sys
import traceback
import uuid
from pathlib import Path

from .runner import export_case, run_recipe

_EVENT_PREFIX = "MESHFLOW_EVENT "


def _event(name: str, **data) -> None:
    print(_EVENT_PREFIX + json.dumps({"event": name, **data}, ensure_ascii=False), flush=True)


def _remove(path: Path) -> None:
    if path.is_dir():
        shutil.rmtree(path)
    elif path.exists():
        path.unlink()


def _atomic_run(recipe: Path, out: Path) -> dict:
    out.parent.mkdir(parents=True, exist_ok=True)
    temporary = out.parent / f".{out.name}.meshflow-{uuid.uuid4().hex}"
    backup = out.parent / f".{out.name}.backup-{uuid.uuid4().hex}"
    try:
        run_recipe(recipe, temporary)
        if out.exists():
            os.replace(out, backup)
        try:
            os.replace(temporary, out)
        except Exception:
            if backup.exists() and not out.exists():
                os.replace(backup, out)
            raise
        _remove(backup)

        manifest_path = out / "manifest.json"
        manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
        for artifact in manifest.get("artifacts", []):
            path = Path(artifact["path"])
            try:
                relative = path.relative_to(temporary)
            except ValueError:
                continue
            artifact["path"] = str(out / relative)
        manifest_path.write_text(json.dumps(manifest, ensure_ascii=False, indent=2), encoding="utf-8")
        return manifest
    except Exception:
        _remove(temporary)
        raise


def _export(case: Path, formats: list[str]) -> dict:
    manifest = json.loads((case / "manifest.json").read_text(encoding="utf-8"))
    multiregion = manifest.get("stats", {}).get("mode") == "multiregion"
    paths = []
    for export_format in formats:
        if export_format == "polymesh":
            continue
        if export_format == "solver":
            if not multiregion:
                raise ValueError("solver export requires a multi-region case")
            target = case / "solver"
            target.mkdir(exist_ok=True)
            shutil.copy2(case / "interfaces.json", target / "interfaces.json")
            interface_document = json.loads((case / "interfaces.json").read_text(encoding="utf-8"))
            solver_case = {
                "schema_version": "1.0",
                "interfaces": "interfaces.json",
                "regions": [
                    {
                        "name": name,
                        "polymesh": os.path.relpath(case / data["polymesh"], target),
                    }
                    for name, data in manifest["stats"]["regions"].items()
                ],
                "exchange": interface_document["exchange"],
            }
            if interface_document.get("assembly"):
                solver_case["assembly"] = {
                    key: os.path.relpath(case / value, target)
                    for key, value in interface_document["assembly"].items()
                }
            (target / "case.json").write_text(json.dumps(solver_case, indent=2), encoding="utf-8")
            paths.extend([target / "interfaces.json", target / "case.json"])
            continue
        if export_format not in {"cgns", "cgns_compat"}:
            raise ValueError(f"unsupported export format: {export_format}")
        mode = "poly" if export_format == "cgns" else "compat"
        filename = "mesh.cgns" if mode == "poly" else "mesh_compat.cgns"
        paths.append(export_case(case, case / filename, mode))
    return {"paths": [str(path) for path in paths]}


def _check(case: Path) -> dict:
    from .checks import check_case

    result = check_case(case)
    (case / "quality_checks.json").write_text(json.dumps(result, indent=2), encoding="utf-8")
    return result


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--recipe", type=Path)
    parser.add_argument("--out", type=Path)
    parser.add_argument("--case", type=Path)
    parser.add_argument("--formats")
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args(argv)
    try:
        if args.recipe and args.out:
            _event("started", operation="generate", recipe=str(args.recipe), out=str(args.out))
            manifest = _atomic_run(args.recipe, args.out)
            _event(
                "completed",
                operation="generate",
                case=str(args.out),
                manifest=manifest,
            )
        elif args.case and args.check:
            _event("started", operation="check", case=str(args.case))
            result = _check(args.case)
            _event(
                "completed",
                operation="check",
                case=str(args.case),
                check_report=result,
            )
        elif args.case and args.formats:
            formats = [value for value in args.formats.split(",") if value]
            _event("started", operation="export", case=str(args.case), formats=formats)
            result = _export(args.case, formats)
            _event("completed", operation="export", case=str(args.case), **result)
        else:
            raise ValueError("use --recipe/--out or --case/--formats")
        return 0
    except Exception as exc:
        traceback.print_exc()
        _event("failed", error=str(exc))
        return 1


if __name__ == "__main__":
    sys.exit(main())
