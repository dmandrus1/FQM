#!/usr/bin/env python3
"""
Download CIFs for a phase diagram chemical system.

Example:
    export MP_API_KEY="YOUR_KEY"
    python download_cifs_for_pd.py Co Sb --out CoSb_cifs

Requires: mp-api, pymatgen, tqdm
    pip install mp-api pymatgen tqdm
"""

from __future__ import annotations

import argparse
import itertools
import os
import re
from pathlib import Path
from typing import Iterable, List, Set

from mp_api.client import MPRester          # official MP client
from pymatgen.io.cif import CifWriter       # robust CIF writer (handles magmoms)
from pymatgen.symmetry.analyzer import SpacegroupAnalyzer  # optional conventional cell
from tqdm import tqdm


def make_chemsys_subsets(elements: List[str]) -> List[str]:
    """All non-empty subset chemical systems (alphabetical with '-' joins)."""
    es = [e.strip().capitalize() for e in elements]
    chemsys = []
    for r in range(1, len(es) + 1):
        for combo in itertools.combinations(sorted(es), r):
            chemsys.append("-".join(combo))
    return chemsys


def sanitize(s: str) -> str:
    """Safe filename chunk."""
    return re.sub(r"[^A-Za-z0-9_.+-]", "_", s)


def fetch_docs_for_chemsys(
    mpr: MPRester, chemsys_list: List[str], include_structures: bool = True
):
    """
    Query MP summary docs for each chemical system.
    We request 'structure' directly to avoid a second API call per mp-id.
    """
    fields = ["material_id", "formula_pretty", "chemsys"]
    if include_structures:
        fields.append("structure")

    all_docs = []
    for cs in chemsys_list:
        # 'chemsys' accepts a string or list; we pass a single system each time.
        docs = mpr.materials.summary.search(
            chemsys=[cs],
            deprecated=False,
            fields=fields,
        )
        all_docs.extend(docs)
    return all_docs


def maybe_conventional(structure, conventional: bool):
    if not conventional:
        return structure
    try:
        sga = SpacegroupAnalyzer(structure, symprec=1e-2)
        return sga.get_conventional_standard_structure()
    except Exception:
        # Fall back to original if symmetry finding fails
        return structure


def main():
    p = argparse.ArgumentParser(
        description="Download Materials Project CIFs for a given chemical system."
    )
    p.add_argument(
        "elements",
        nargs="+",
        help="Elements that define the chemical system (e.g., Co Sb).",
    )
    p.add_argument(
        "--out", "-o", dest="out_dir", default=None, help="Output folder for CIFs."
    )
    p.add_argument(
        "--api-key",
        dest="api_key",
        default=os.environ.get("MP_API_KEY"),
        help="Materials Project API key (or set MP_API_KEY env var).",
    )
    p.add_argument(
        "--conventional",
        action="store_true",
        help="Write CIFs in conventional standard cells (spglib).",
    )
    p.add_argument(
        "--dedupe-formula",
        action="store_true",
        help="Keep only one CIF per pretty formula (first encountered).",
    )
    args = p.parse_args()

    if not args.api_key:
        raise SystemExit(
            "No API key. Pass --api-key or set MP_API_KEY environment variable."
        )

    out_dir = Path(args.out_dir or f"{'-'.join(args.elements)}_cifs").resolve()
    out_dir.mkdir(parents=True, exist_ok=True)

    chemsys_list = make_chemsys_subsets(args.elements)

    kept_ids: Set[str] = set()
    kept_formulas: Set[str] = set()

    with MPRester(args.api_key) as mpr:
        docs = fetch_docs_for_chemsys(mpr, chemsys_list, include_structures=True)

        # If any doc lacks structure (rare), fall back to per-id fetch for that one
        missing = [d for d in docs if getattr(d, "structure", None) is None]
        if missing:
            for d in tqdm(missing, desc="Fetching missing structures"):
                d.structure = mpr.get_structure_by_material_id(d.material_id)

        # Write CIFs
        for d in tqdm(docs, desc="Writing CIFs"):
            mid = d.material_id
            if mid in kept_ids:
                continue
            formula = d.formula_pretty

            if args.dedupe_formula and formula in kept_formulas:
                continue

            structure = maybe_conventional(d.structure, args.conventional)
            fn = f"{sanitize(mid)}__{sanitize(formula)}.cif"
            path = out_dir / fn

            try:
                # CifWriter preserves magmoms if present; robust for publication-style CIFs
                CifWriter(structure, symprec=1e-2, write_magmoms=True).write_file(path)
                kept_ids.add(mid)
                kept_formulas.add(formula)
            except Exception as exc:
                # Last-resort fallback: use Structure.to(fmt="cif")
                try:
                    path.write_text(structure.to(fmt="cif"))
                    kept_ids.add(mid)
                    kept_formulas.add(formula)
                except Exception as exc2:
                    print(f"[skip] {mid} ({formula}): {exc} / {exc2}")

    print(f"\nSaved {len(kept_ids)} CIFs to {out_dir}")


if __name__ == "__main__":
    main()