#!/usr/bin/env python3
from __future__ import annotations
import argparse, json
from pathlib import Path
from typing import List

import pandas as pd
from pymatgen.core.composition import Composition
from pymatgen.entries.computed_entries import ComputedEntry
from pymatgen.analysis.phase_diagram import PhaseDiagram, PDPlotter

def parse_args():
    ap = argparse.ArgumentParser(description="Make a pymatgen Phase Diagram from a CSV of energies")
    ap.add_argument("csv", help="Input CSV from batch_relax_to_csv.py")
    ap.add_argument("--elements", nargs="*", default=None, help="Restrict to these element symbols (space-separated)")
    ap.add_argument("--only-converged", action="store_true", help="Use only rows where converged_by_fmax is True")
    ap.add_argument("--min-atoms", type=int, default=None, help="Minimum number of atoms to include")
    ap.add_argument("--max-atoms", type=int, default=None, help="Maximum number of atoms to include")
    ap.add_argument("--label", default="pd_plot.png", help="Output plot filename (PNG if possible; else HTML)")
    ap.add_argument("--out-dir", "-o", default=None, help="Output directory for all files (default: current directory)")
    ap.add_argument("--no-plot", action="store_true", help="Compute PD but do not create a plot file")
    return ap.parse_args()

def row_matches_elements(row, elems: List[str]) -> bool:
    try:
        comp = Composition(str(row["formula_reduced"]))
    except Exception:
        return False
    want = {Composition(e).elements[0] for e in elems}
    return set(comp.elements).issubset(want)

def main():
    args = parse_args()

    # ---- Setup output directory ----
    if args.out_dir:
        out_dir = Path(args.out_dir)
        out_dir.mkdir(parents=True, exist_ok=True)
    else:
        out_dir = Path(".")

    # ---- Load CSV (make sure df exists!) ----
    df = pd.read_csv(args.csv)

    # Coerce numeric columns
    for col in ["energy_eV", "energy_per_atom_eV", "n_atoms"]:
        if col in df.columns:
            df[col] = pd.to_numeric(df[col], errors="coerce")

    # Filters
    df = df[df["energy_eV"].notna() | df["energy_per_atom_eV"].notna()]
    if args.only_converged and "converged_by_fmax" in df.columns:
        df = df[df["converged_by_fmax"] == True]
    if args.min_atoms is not None and "n_atoms" in df.columns:
        df = df[df["n_atoms"] >= args.min_atoms]
    if args.max_atoms is not None and "n_atoms" in df.columns:
        df = df[df["n_atoms"] <= args.max_atoms]
    if args.elements:
        keep = df.apply(lambda r: row_matches_elements(r, args.elements), axis=1)
        df = df[keep]
        if df.empty:
            raise SystemExit("No rows remain after filtering by elements")

    # ---- Build entries with correct normalization ----
    entries = []
    for _, r in df.iterrows():
        formula = str(r["formula_reduced"])
        comp = Composition(formula)

        # Prefer per-atom energy; otherwise compute it from total / n_atoms
        if pd.notna(r.get("energy_per_atom_eV", float("nan"))):
            E_pa = float(r["energy_per_atom_eV"])
        else:
            n_atoms_cell = float(r["n_atoms"])
            if not pd.notna(n_atoms_cell) or n_atoms_cell <= 0:
                raise SystemExit(f"Row {r.get('material_id', formula)} missing valid n_atoms")
            E_pa = float(r["energy_eV"]) / n_atoms_cell

        # Entry energy should correspond to the REDUCED formula units
        E_entry = E_pa * comp.num_atoms

        mid = str(r.get("material_id", formula))
        params = {k: r[k] for k in r.index if k not in {"formula_reduced", "energy_eV", "energy_per_atom_eV"}}
        entries.append(ComputedEntry(comp, E_entry, parameters=params, entry_id=mid))

    # ---- Phase diagram + outputs ----
    phase_diagram = PhaseDiagram(entries)

    # Energies above hull table
    eah_rows = []
    for e in entries:
        eah_rows.append({
            "entry_id": e.entry_id,
            "formula": e.composition.reduced_formula,
            "energy_eV": e.energy,
            "energy_per_atom_eV": e.energy_per_atom,
            "e_above_hull_eV_per_atom": phase_diagram.get_e_above_hull(e),
            "is_stable": phase_diagram.get_decomp_and_e_above_hull(e)[1] == 0.0,
        })
    eah_csv = out_dir / "energies_above_hull.csv"
    pd.DataFrame(eah_rows).sort_values(
        ["e_above_hull_eV_per_atom", "formula"]
    ).to_csv(eah_csv, index=False)

    # Stable phases list
    hull = [{
        "entry_id": he.entry_id,
        "formula": he.composition.reduced_formula,
        "energy_per_atom_eV": he.energy_per_atom,
    } for he in phase_diagram.stable_entries]
    stable_json = out_dir / "stable_phases.json"
    stable_json.write_text(json.dumps(hull, indent=2))

    # Plot (â‰¤ quaternary) â€” supports matplotlib or plotly
    if not args.no_plot:
        elements_set = set()
        for e in entries:
            elements_set.update([el.symbol for el in e.composition.elements])
        if len(elements_set) <= 4:
            plotter = PDPlotter(phase_diagram, show_unstable=True)
            plot_obj = plotter.get_plot()

            plot_path = out_dir / args.label

            def _save_matplotlib(obj, path) -> bool:
                fig = getattr(obj, "figure", None) or obj
                if hasattr(fig, "savefig"):
                    fig.savefig(path, dpi=220, bbox_inches="tight")
                    return True
                return False

            saved = _save_matplotlib(plot_obj, plot_path)
            if not saved:
                if hasattr(plot_obj, "write_image"):
                    try:
                        plot_obj.write_image(plot_path)  # needs kaleido
                        saved = True
                    except Exception:
                        from pathlib import Path as _P
                        import plotly.io as pio
                        html_path = _P(plot_path).with_suffix(".html")
                        pio.write_html(plot_obj, file=str(html_path),
                                       auto_open=False, include_plotlyjs="cdn")
                        print(f"Saved interactive HTML instead of PNG: {html_path}")
                        saved = True
            if saved:
                print(f"Saved phase diagram plot: {plot_path}")
        else:
            print(f"System has {len(elements_set)} unique elements; plotting skipped (supports up to quaternary).")

    print(f"Saved: {eah_csv}, {stable_json}")

if __name__ == "__main__":
    main()