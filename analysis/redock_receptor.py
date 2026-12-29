#!/usr/bin/env python3
"""Re-dock a ligand set against one receptor, with the campaign's standard settings.

Written for a narrow job: two receptors in this project (PYL3 4DSC site 1 and
PYL5 4JDL) were docked against while `UNK`/`UNL` junk residues were still in the
coordinates, and 33 of those atoms sat inside the PYL3 search box. Those scores
cannot be compared with the rest of the panel. This re-runs the same ligands
against the cleaned receptor with identical Vina settings, so the new column
drops into the triage table in place of the old one.

Resumable: a ligand whose log already exists is skipped, so the job can be
stopped and restarted. Scores are appended to the CSV as they are produced.

    python analysis/redock_receptor.py \
        --receptor dock/proteins/PYL3_4DSC2-1C_DOCK.pdbqt \
        --config  dock/config/config_PYL3_4DSC2-1_DOCK.txt \
        --ligand-dir ../../docking-files/ligandsb1 ../../docking-files/ligands0 \
        --names reports/trial4/candidates_full.csv \
        --out Molecular_Dynamics/../reports/redock/PYL3_4DSC2-1C \
        --cpu 8
"""
from __future__ import annotations

import argparse
import csv
import os
import re
import shutil
import subprocess
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]

VINA_CANDIDATES = [
    r"C:\Program Files (x86)\The Scripps Research Institute\Vina\vina.exe",
    "vina",
]

_SCORE = re.compile(r"^\s*1\s+(-?\d+\.\d+)", re.M)


def find_vina(explicit: str | None) -> str:
    if explicit:
        return explicit
    for c in VINA_CANDIDATES:
        if os.path.isabs(c):
            if Path(c).is_file():
                return c
        elif shutil.which(c):
            return shutil.which(c)  # type: ignore[return-value]
    raise SystemExit("vina not found; pass --vina")


def read_names(path: Path) -> list[str]:
    """Ligand names, from a CSV with a `ligand` column or a plain one-per-line list."""
    text = path.read_text(encoding="utf-8", errors="replace")
    if path.suffix.lower() == ".csv":
        rows = list(csv.DictReader(l for l in text.splitlines() if not l.startswith("#")))
        for col in ("ligand", "Ligand", "Original_ID", "name"):
            if rows and col in rows[0]:
                return [r[col].strip() for r in rows if r.get(col, "").strip()]
        raise SystemExit(f"{path}: no ligand-name column found")
    return [l.strip() for l in text.splitlines() if l.strip() and not l.startswith("#")]


def index_ligands(dirs: list[Path]) -> dict[str, Path]:
    """First directory listed wins, so the caller controls precedence."""
    idx: dict[str, Path] = {}
    for d in dirs:
        if not d.is_dir():
            print(f"  warning: {d} is not a directory, skipped")
            continue
        for root, _, files in os.walk(d):
            for f in files:
                if not f.endswith(".pdbqt"):
                    continue
                stem = f[:-6]
                idx.setdefault(stem, Path(root) / f)
                # The project writes the same compound under four naming
                # conventions. A prepared single-conformer file is
                # "<ligand>_model0.pdbqt"; the score tables and the order
                # file call it "<ligand>". Register the short form too, so a
                # name list from either side resolves.
                if stem.endswith("_model0"):
                    idx.setdefault(stem[:-len("_model0")], Path(root) / f)
    return idx


def best_score(log_text: str) -> float | None:
    m = _SCORE.search(log_text)
    return float(m.group(1)) if m else None


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--receptor", required=True)
    ap.add_argument("--config", required=True)
    ap.add_argument("--ligand-dir", nargs="+", required=True)
    ap.add_argument("--names", required=True,
                    help="CSV with a `ligand` column, or a one-name-per-line list")
    ap.add_argument("--extra-ligand", nargs="*", default=[],
                    help="explicit PDBQT paths to include, e.g. the ABA reference")
    ap.add_argument("--out", required=True, help="output directory")
    ap.add_argument("--cpu", type=int, default=8,
                    help="Vina threads; leave headroom if a GPU job is running")
    ap.add_argument("--exhaustiveness", type=int, default=40)
    ap.add_argument("--num-modes", type=int, default=9)
    ap.add_argument("--energy-range", type=float, default=3.0)
    ap.add_argument("--vina", default=None)
    ap.add_argument("--limit", type=int, default=0, help="stop after N ligands (0 = all)")
    args = ap.parse_args()

    vina = find_vina(args.vina)
    receptor = Path(args.receptor).resolve()
    config = Path(args.config).resolve()
    outdir = Path(args.out).resolve()
    (outdir / "logs").mkdir(parents=True, exist_ok=True)
    (outdir / "poses").mkdir(parents=True, exist_ok=True)

    names = read_names(Path(args.names))
    index = index_ligands([Path(d).resolve() for d in args.ligand_dir])
    jobs: list[tuple[str, Path]] = []
    missing: list[str] = []
    for n in names:
        p = index.get(n)
        if p is None:
            missing.append(n)
        else:
            jobs.append((n, p))
    for e in args.extra_ligand:
        p = Path(e).resolve()
        if p.is_file():
            jobs.append((p.stem, p))
        else:
            print(f"  warning: extra ligand {p} not found")

    if args.limit:
        jobs = jobs[: args.limit]

    print(f"receptor  {receptor.name}")
    print(f"config    {config.name}")
    print(f"ligands   {len(jobs)} resolved, {len(missing)} not found in the given directories")
    if missing[:5]:
        print(f"          first missing: {', '.join(missing[:5])}")
    print(f"vina      {vina}  (exhaustiveness {args.exhaustiveness}, cpu {args.cpu})")
    print()

    csv_path = outdir / "scores.csv"
    done: set[str] = set()
    if csv_path.exists():
        with csv_path.open(newline="") as fh:
            done = {r["ligand"] for r in csv.DictReader(fh) if r.get("ligand")}
        print(f"resuming: {len(done)} ligands already scored\n")

    new_file = not csv_path.exists()
    t_start = time.time()
    n_done = 0
    with csv_path.open("a", newline="") as fh:
        w = csv.writer(fh)
        if new_file:
            w.writerow(["ligand", "score_kcal"])
        for i, (name, lig) in enumerate(jobs, 1):
            if name in done:
                continue
            log_path = outdir / "logs" / f"{name}.log"
            pose_path = outdir / "poses" / f"{name}.pdbqt"
            cmd = [
                vina,
                "--receptor", str(receptor),
                "--ligand", str(lig),
                "--config", str(config),
                "--out", str(pose_path),
                "--cpu", str(args.cpu),
                "--exhaustiveness", str(args.exhaustiveness),
                "--num_modes", str(args.num_modes),
                "--energy_range", str(args.energy_range),
            ]
            r = subprocess.run(cmd, capture_output=True, text=True)
            log_path.write_text(r.stdout + ("\n" + r.stderr if r.stderr else ""))
            s = best_score(r.stdout)
            if s is None:
                print(f"[{i}/{len(jobs)}] {name}: no score parsed "
                      f"(see {log_path.name})")
                continue
            w.writerow([name, f"{s:.1f}"])
            fh.flush()
            n_done += 1
            if n_done % 10 == 0 or n_done == 1:
                rate = (time.time() - t_start) / n_done
                left = (len(jobs) - len(done) - n_done) * rate
                print(f"[{i}/{len(jobs)}] {name}: {s:.1f} kcal/mol "
                      f"({rate:.0f} s/ligand, ~{left/3600:.1f} h left)")

    print(f"\nwrote {csv_path}  ({n_done} new scores, "
          f"{(time.time()-t_start)/60:.1f} min)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
