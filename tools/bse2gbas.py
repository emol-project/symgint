#!/usr/bin/env python3
"""
bse2gbas.py  --  Convert Basis Set Exchange (BSE, CC0) JSON to libgint_c `.gbas`

Usage:
  python3 tools/bse2gbas.py input_bse.json tables/basis/cc-pVDZ.gbas [--name cc-pVDZ] [--spherical 1] [--index tables/basis/INDEX]

Supports standard Basis Set Exchange JSON schema v0.1 files downloaded from
https://www.basissetexchange.org/ (including general contractions, SP shells,
and spherical/Cartesian conventions). Zero external Python packages required.
"""
import argparse
import json
import os
import sys

ELEM_SYM = [
    None,
    "H","He","Li","Be","B","C","N","O","F","Ne",
    "Na","Mg","Al","Si","P","S","Cl","Ar","K","Ca",
    "Sc","Ti","V","Cr","Mn","Fe","Co","Ni","Cu","Zn",
    "Ga","Ge","As","Se","Br","Kr","Rb","Sr","Y","Zr",
    "Nb","Mo","Tc","Ru","Rh","Pd","Ag","Cd","In","Sn",
    "Sb","Te","I","Xe","Cs","Ba","La","Ce","Pr","Nd",
    "Pm","Sm","Eu","Gd","Tb","Dy","Ho","Er","Tm","Yb",
    "Lu","Hf","Ta","W","Re","Os","Ir","Pt","Au","Hg",
    "Tl","Pb","Bi","Po","At","Rn","Fr","Ra","Ac","Th",
    "Pa","U","Np","Pu","Am","Cm","Bk","Cf","Es","Fm",
    "Md","No","Lr"
]


def convert_bse(json_path, out_path, name_override=None, spherical_override=None, index_path=None):
    with open(json_path, "r", encoding="utf-8") as f:
        data = json.load(f)

    name = name_override or data.get("name", os.path.splitext(os.path.basename(out_path))[0])
    elements = data.get("elements", {})

    # Infer spherical default from first shell's function_type if not overridden
    spherical = 1 if spherical_override is None else int(spherical_override)
    if spherical_override is None:
        for edata in elements.values():
            for sh in edata.get("electron_shells", []):
                ftype = sh.get("function_type", "gto")
                if ftype == "gto_cartesian":
                    spherical = 0
                elif ftype == "gto_spherical":
                    spherical = 1
                break
            break

    parsed_elems = []
    for z_str, edata in sorted(elements.items(), key=lambda kv: int(kv[0])):
        z = int(z_str)
        if z < 1 or z >= len(ELEM_SYM):
            continue
        sym = ELEM_SYM[z]
        shells = []
        for sh in edata.get("electron_shells", []):
            ang = sh.get("angular_momentum", [])
            exps = [float(x) for x in sh.get("exponents", [])]
            coefs_list = sh.get("coefficients", [])
            if len(ang) == 1:
                l = int(ang[0])
                for cvec in coefs_list:
                    prims = [(e, float(c)) for e, c in zip(exps, cvec) if float(c) != 0.0]
                    if prims:
                        shells.append((l, prims))
            else:
                # SP / SPD fused shell: one coefficient list per angular momentum entry
                for l, cvec in zip(ang, coefs_list):
                    prims = [(e, float(c)) for e, c in zip(exps, cvec) if float(c) != 0.0]
                    if prims:
                        shells.append((int(l), prims))
        if shells:
            parsed_elems.append((sym, z, shells))

    os.makedirs(os.path.dirname(os.path.abspath(out_path)), exist_ok=True)
    with open(out_path, "w", encoding="utf-8") as out:
        out.write("gintbas 1\n")
        out.write(f"name {name}\n")
        out.write("kind all\n")
        out.write("mcp none\n")
        out.write(f"spherical {spherical}\n")
        out.write(f"source Basis Set Exchange JSON ({os.path.basename(json_path)})\n\n")
        for sym, z, shells in parsed_elems:
            out.write(f"element {sym} {z} {len(shells)}\n")
            for l, prims in shells:
                out.write(f"shell {l} {len(prims)}\n")
                for e, c in prims:
                    out.write(f"  {e:.10f} {c:.10f}\n")
            out.write("\n")

    if index_path:
        fname = os.path.basename(out_path)
        existing = []
        if os.path.exists(index_path):
            with open(index_path, "r", encoding="utf-8") as f:
                existing = [ln.rstrip("\n") for ln in f if ln.strip()]
        else:
            existing = [
                "# gint_basis INDEX v1",
                "# Format: <NAME> <KIND:all|mcp> <MCP_NAME|none> <SPHERICAL:0|1> <NELEM> <FILE>",
            ]
        # Replace existing entry with same name (case-insensitive) or append
        new_line = f"{name} all none {spherical} {len(parsed_elems)} {fname}"
        updated = []
        replaced = False
        for ln in existing:
            if not ln.startswith("#") and ln.split()[0].lower() == name.lower():
                updated.append(new_line)
                replaced = True
            else:
                updated.append(ln)
        if not replaced:
            updated.append(new_line)
        with open(index_path, "w", encoding="utf-8") as f:
            for ln in updated:
                f.write(ln + "\n")

    print(f"Wrote {out_path}: name={name}, elements={len(parsed_elems)}, spherical={spherical}")


def main():
    ap = argparse.ArgumentParser(description="Convert Basis Set Exchange JSON to libgint_c .gbas")
    ap.add_argument("input_json", help="Input BSE JSON file (schema v0.1)")
    ap.add_argument("output_gbas", help="Output .gbas path")
    ap.add_argument("--name", default=None, help="Override basis set name")
    ap.add_argument("--spherical", type=int, choices=[0, 1], default=None, help="Override spherical flag")
    ap.add_argument("--index", default=None, help="Optional tables/basis/INDEX file to update")
    args = ap.parse_args()
    convert_bse(args.input_json, args.output_gbas, args.name, args.spherical, args.index)


if __name__ == "__main__":
    main()
