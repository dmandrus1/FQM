#!/usr/bin/env python3
"""
Batch-relax a folder of CIFs with Fairchem eSEN (MLIP) + ASE and export a CSV
of relaxed energies suitable for pymatgen PhaseDiagram workflows.
"""

from __future__ import annotations
import argparse
import csv
import json
from pathlib import Path
from typing import List, Optional

import numpy as np
from ase.io import read, write
from ase.optimize import FIRE
from ase.filters import FrechetCellFilter
from ase.io.trajectory import Trajectory

# Optional: quiet some harmless warnings
import warnings
warnings.filterwarnings("ignore", message=r"The 'repr' attribute.*Field\(\)")
warnings.filterwarnings("ignore", message=r"The 'frozen' attribute.*Field\(\)")
warnings.filterwarnings("ignore", message=r"Please use atoms\.cell\.cellpar\(\) instead", category=DeprecationWarning)
warnings.filterwarnings("ignore", message=r"logm result may be inaccurate", category=RuntimeWarning)

# Pymatgen for robust formula handling
from pymatgen.io.ase import AseAtomsAdaptor
from pymatgen.core import Structure as PMGStructure

# Fairchem (MLIP)
from fairchem.core import pretrained_mlip, FAIRChemCalculator

GPA_PER_EV_A3 = 160.21766208


def pick_device(user_device: Optional[str]) -> str:
    """Pick the best available device: user -> CUDA -> CPU.
    
    Note: Fairchem does not support MPS, so we skip it even if available.
    """
    if user_device:
        return user_device
    try:
        import torch
        # Fairchem only supports CUDA, not MPS
        if torch.cuda.is_available():
            return "cuda"
    except Exception:
        pass
    return "cpu"


def relaxed_energy_for_cif(
    cif_path: Path,
    model_name: str,
    fmax_target: float,
    max_steps: int,
    target_pressure_GPa: float,
    device: str,
    out_dir: Path,
) -> Optional[dict]:
    """Relax one CIF, return a dict row for CSV (or None on failure)."""
    try:
        predictor = pretrained_mlip.get_predict_unit(model_name, device=device)
        calc = FAIRChemCalculator(predictor, task_name="omat")

        atoms = read(str(cif_path))
        atoms.calc = calc
        n_atoms = len(atoms)

        # Initial single-point
        _ = atoms.get_potential_energy()

        # Relax cell + ions to target pressure
        fcf = FrechetCellFilter(
            atoms,
            scalar_pressure=target_pressure_GPa,
            hydrostatic_strain=True,
        )

        struct_tag = cif_path.stem
        struct_out_dir = out_dir / struct_tag
        struct_out_dir.mkdir(parents=True, exist_ok=True)

        opt = FIRE(fcf, logfile=str(struct_out_dir / "relax.log"))
        traj = Trajectory(str(struct_out_dir / "relax.traj"), "w", atoms)
        opt.attach(traj.write, interval=1)
        opt.run(fmax=fmax_target, steps=max_steps)

        # Energies at relaxed geometry
        E_relaxed = atoms.get_potential_energy()
        E_pa = E_relaxed / n_atoms

        # “Static” at same geometry
        E_static = atoms.get_potential_energy()
        E_static_pa = E_static / n_atoms

        # Final forces
        F_relaxed = atoms.get_forces()
        fmax_final = float(np.max(np.linalg.norm(F_relaxed, axis=1)))
        converged = fmax_final <= (fmax_target + 1e-8)
        nsteps = getattr(opt, "nsteps", None)

        # Final cell metrics
        a, b, c, alpha, beta, gamma = atoms.cell.cellpar()
        vol = atoms.get_volume()

        # Stress / pressure if available
        try:
            stress_ev = atoms.get_stress()  # eV/Å^3, Voigt
            stress_gpa = stress_ev * GPA_PER_EV_A3
            P_hydro = -float(np.mean(stress_gpa[:3]))
        except Exception:
            stress_gpa = None
            P_hydro = None
        else:
            stress_gpa = stress_gpa.tolist()

        # Save relaxed CIF
        out_cif = struct_out_dir / f"{struct_tag}_relaxed.cif"
        write(str(out_cif), atoms)

        # Reduced formula & elements
        pmg_struct: PMGStructure = AseAtomsAdaptor.get_structure(atoms)
        formula_reduced = pmg_struct.composition.reduced_formula
        elements = ",".join(sorted(el.symbol for el in pmg_struct.composition.elements))

        # Persist meta
        meta = {
            "model": model_name,
            "input_cif": str(cif_path),
            "relaxed_cif": str(out_cif),
            "fmax_target_eV_per_A": fmax_target,
            "target_pressure_GPa": target_pressure_GPa,
            "converged_by_fmax": converged,
            "steps_used": int(nsteps) if nsteps is not None else None,
            "E_relaxed_eV": float(E_relaxed),
            "E_relaxed_per_atom_eV": float(E_pa),
            "E_static_eV": float(E_static),
            "E_static_per_atom_eV": float(E_static_pa),
            "Fmax_final_eV_per_A": fmax_final,
            "cell_final": {
                "a_b_c_alpha_beta_gamma": [float(a), float(b), float(c), float(alpha), float(beta), float(gamma)],
                "volume_A3": float(vol),
            },
            "stress_final_GPa_Voigt": stress_gpa,
            "hydrostatic_pressure_est_GPa": P_hydro,
            "formula_reduced": formula_reduced,
            "elements": elements,
            "n_atoms": int(n_atoms),
        }
        with open(struct_out_dir / "relaxed_meta.json", "w") as f:
            json.dump(meta, f, indent=2)

        return {
            "material_id": struct_tag,
            "formula_reduced": formula_reduced,
            "energy_eV": float(E_static),
            "energy_per_atom_eV": float(E_static_pa),
            "n_atoms": int(n_atoms),
            "elements": elements,
            "input_path": str(cif_path),
            "output_cif": str(out_cif),
            "converged_by_fmax": converged,
            "steps_used": int(nsteps) if nsteps is not None else None,
            "fmax_final_eV_per_A": fmax_final,
            "cell_final_a": float(a),
            "cell_final_b": float(b),
            "cell_final_c": float(c),
            "cell_final_alpha": float(alpha),
            "cell_final_beta": float(beta),
            "cell_final_gamma": float(gamma),
            "volume_A3_final": float(vol),
            "pressure_GPa_final": P_hydro if P_hydro is not None else "",
        }

    except Exception as e:
        return {
            "material_id": cif_path.stem,
            "formula_reduced": "",
            "energy_eV": "",
            "energy_per_atom_eV": "",
            "n_atoms": "",
            "elements": "",
            "input_path": str(cif_path),
            "output_cif": "",
            "converged_by_fmax": False,
            "steps_used": "",
            "fmax_final_eV_per_A": "",
            "cell_final_a": "",
            "cell_final_b": "",
            "cell_final_c": "",
            "cell_final_alpha": "",
            "cell_final_beta": "",
            "cell_final_gamma": "",
            "volume_A3_final": "",
            "pressure_GPa_final": "",
            "error": str(e),
        }


def main():
    p = argparse.ArgumentParser(description="Batch-relax CIFs with Fairchem + ASE and export CSV for PhaseDiagram")
    p.add_argument("input_dir", type=str, help="Folder containing .cif files")
    p.add_argument("output_csv", type=str, help="Path to write the summary CSV (e.g., results.csv)")
    p.add_argument("--model", default="uma-s-1p1", help="Fairchem model name (default: uma-s-1p1)")
    p.add_argument("--fmax", type=float, default=0.05, help="Force convergence target eV/Å (default: 0.05)")
    p.add_argument("--steps", type=int, default=500, help="Max relaxation steps (default: 500)")
    p.add_argument("--pressure", type=float, default=0.0, help="Target hydrostatic pressure in GPa (default: 0.0)")
    p.add_argument("--device", type=str, default=None, help="Device, e.g. 'mps', 'cuda', or 'cpu' (default: auto-detect)")
    p.add_argument("--outputs", "--out-dir", dest="outputs", type=str, default="outputs_batch",
                   help="Folder to write per-structure outputs (default: outputs_batch)")
    p.add_argument("--pattern", type=str, default="*.cif", help="Glob pattern for CIFs (default: *.cif)")
    args = p.parse_args()

    input_dir = Path(args.input_dir)
    assert input_dir.is_dir(), f"Not a directory: {input_dir}"

    out_dir = Path(args.outputs)
    out_dir.mkdir(parents=True, exist_ok=True)

    device = pick_device(args.device)
    print(f"Using device: {device}")

    cif_paths = sorted(input_dir.rglob(args.pattern))
    if not cif_paths:
        raise SystemExit(f"No CIFs found under {input_dir} with pattern {args.pattern}")

    fieldnames = [
        "material_id",
        "formula_reduced",
        "energy_eV",
        "energy_per_atom_eV",
        "n_atoms",
        "elements",
        "input_path",
        "output_cif",
        "converged_by_fmax",
        "steps_used",
        "fmax_final_eV_per_A",
        "cell_final_a",
        "cell_final_b",
        "cell_final_c",
        "cell_final_alpha",
        "cell_final_beta",
        "cell_final_gamma",
        "volume_A3_final",
        "pressure_GPa_final",
        "error",
    ]

    rows: List[dict] = []
    for i, cif in enumerate(cif_paths, 1):
        print(f"[{i}/{len(cif_paths)}] Relaxing {cif} ...")
        row = relaxed_energy_for_cif(
            cif_path=cif,
            model_name=args.model,
            fmax_target=args.fmax,
            max_steps=args.steps,
            target_pressure_GPa=args.pressure,
            device=device,
            out_dir=out_dir,
        )
        rows.append(row)

    output_csv_path = Path(args.output_csv)
    with open(output_csv_path, "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames)
        writer.writeheader()
        for r in rows:
            for k in fieldnames:
                r.setdefault(k, "")
            writer.writerow(r)

    print(f"\nSaved CSV: {output_csv_path}")
    print(f"Per-structure artifacts under: {out_dir}")
    print("Tip: make sure to include elemental references before PhaseDiagram().")


if __name__ == "__main__":
    main()