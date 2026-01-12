#!/usr/bin/env python3
"""
replace_element_in_cif.py

Create a new CIF by replacing one element with another (e.g., Si -> Sn).
- Works with ordered and disordered CIFs.
- Preserves oxidation states if present in the input CIF (e.g., Si4+ -> Sn4+).
- Optionally standardizes the structure to the conventional cell (spglib).

Usage:
  python replace_element_in_cif.py INPUT.cif FROM_ELEM TO_ELEM [-o OUTPUT.cif] [--conventional]

Examples:
  python replace_element_in_cif.py CrSiTe3.cif Si Sn
  python replace_element_in_cif.py CrSiTe3.cif Si Sn -o CrSnTe3.cif --conventional
"""

from __future__ import annotations
import argparse
from pathlib import Path
from typing import Dict, Any

from pymatgen.core import Structure, Element
from pymatgen.io.cif import CifWriter
from pymatgen.symmetry.analyzer import SpacegroupAnalyzer


def _make_dest_species_like(sp: Any, dst_symbol: str):
    """
    Try to construct a destination species of the *same class* as `sp` if possible.
    If `sp` carries an oxidation state (has attribute 'oxi_state'), replicate it.
    Fallback to plain Element if construction fails.
    """
    # If sp has an oxidation state, try to build same-class species (Specie/Species)
    if hasattr(sp, "oxi_state"):
        try:
            return sp.__class__(dst_symbol, sp.oxi_state)  # works for Specie/Species
        except Exception:
            pass
    # Fallback to bare Element
    return Element(dst_symbol)


def build_species_map(struct: Structure, src_symbol: str, dst_symbol: str) -> Dict[Any, Any]:
    """
    Build a species mapping for Structure.replace_species that:
      - Matches any species (Element or Specie/Species with oxi-state) whose base symbol == src_symbol
      - Replaces with corresponding Element or same-class Specie/Species(dst_symbol, same_oxi_state)
    """
    species_map: Dict[Any, Any] = {}
    for sp in struct.types_of_species:
        # Element and Specie/Species all expose .symbol
        base_symbol = getattr(sp, "symbol", None)
        if base_symbol != src_symbol:
            continue
        dest = _make_dest_species_like(sp, dst_symbol)
        species_map[sp] = dest
    return species_map


def main() -> None:
    parser = argparse.ArgumentParser(description="Replace one element with another in a CIF file.")
    parser.add_argument("input_cif", type=Path, help="Path to input CIF (e.g., CrSiTe3.cif)")
    parser.add_argument("from_elem", type=str, help="Element symbol to replace (e.g., Si)")
    parser.add_argument("to_elem", type=str, help="Element symbol to insert (e.g., Sn)")
    parser.add_argument("-o", "--out", type=Path, default=None, help="Output CIF path (default: use new formula)")
    parser.add_argument("--conventional", action="store_true",
                        help="Standardize to conventional cell (spglib) before writing")
    args = parser.parse_args()

    # Load input
    struct = Structure.from_file(str(args.input_cif))

    # Report original composition
    original_formula = struct.composition.reduced_formula
    original_counts = struct.composition.get_el_amt_dict()
    src = args.from_elem
    dst = args.to_elem

    # Build replacement map and apply
    species_map = build_species_map(struct, src, dst)
    if not species_map:
        raise SystemExit(f"[error] No species with base symbol '{src}' found in {args.input_cif}.\n"
                         f"Present species: {', '.join(sorted(getattr(sp, 'symbol', str(sp)) for sp in struct.types_of_species))}")

    struct_replaced = struct.copy()
    struct_replaced.replace_species(species_map)

    # Optional: conventional cell standardization
    if args.conventional:
        sga = SpacegroupAnalyzer(struct_replaced, symprec=1e-2, angle_tolerance=5.0)
        struct_replaced = sga.get_conventional_standard_structure()

    # Determine default output filename if not provided
    new_formula = struct_replaced.composition.reduced_formula
    out_path = args.out if args.out else Path(f"{new_formula}.cif")

    # Write CIF
    CifWriter(struct_replaced).write_file(str(out_path))

    # Final report
    new_counts = struct_replaced.composition.get_el_amt_dict()

    print("=== Replacement summary ===")
    print(f"Input CIF:       {args.input_cif}")
    print(f"From -> To:      {src} -> {dst}")
    print(f"Conventional?:   {'yes' if args.conventional else 'no'}")
    print(f"Old formula:     {original_formula}")
    print(f"New formula:     {new_formula}")
    print(f"Old element amt: {original_counts}")
    print(f"New element amt: {new_counts}")
    print(f"Wrote:           {out_path}")

if __name__ == "__main__":
    main()
