#!/usr/bin/env python3
"""
gms_mcp2c.py  --  Convert GAMESS-US auxdata/MCP/* tables into C11 static arrays.

Usage:
    python3 tools/gms_mcp2c.py <gamess_auxdata_mcp_dir> <out_c_file>

Reads Part 2 ($mcp) of every GAMESS-US MCP library file, deduplicates shared
parameter arrays across basis families (e.g. MCP-TZP/QZP/ATZP/AQZP share the
exact same core potential), and emits a self-contained C11 source file
implementing the gint_mcp.h lookup API.

License / attribution note:
  The generated parameter data originates from GAMESS-US (auxdata/MCP),
  developed by Sakai, Miyoshi, Klobukowski, Huzinaga, Noro, Sekiya, Koga,
  Zeng, Fedorov, et al. Keep GAMESS-US license terms in mind (internal use).
"""

import os
import re
import sys

ELEMENTS = [
    None,
    "H",  "He", "Li", "Be", "B",  "C",  "N",  "O",  "F",  "Ne",
    "Na", "Mg", "Al", "Si", "P",  "S",  "Cl", "Ar",
    "K",  "Ca", "Sc", "Ti", "V",  "Cr", "Mn", "Fe", "Co", "Ni", "Cu", "Zn",
    "Ga", "Ge", "As", "Se", "Br", "Kr",
    "Rb", "Sr", "Y",  "Zr", "Nb", "Mo", "Tc", "Ru", "Rh", "Pd", "Ag", "Cd",
    "In", "Sn", "Sb", "Te", "I",  "Xe",
    "Cs", "Ba", "La", "Ce", "Pr", "Nd", "Pm", "Sm", "Eu", "Gd", "Tb", "Dy",
    "Ho", "Er", "Tm", "Yb", "Lu", "Hf", "Ta", "W",  "Re", "Os", "Ir", "Pt",
    "Au", "Hg", "Tl", "Pb", "Bi", "Po", "At", "Rn",
    "Fr", "Ra", "Ac", "Th", "Pa", "U",  "Np", "Pu", "Am", "Cm", "Bk", "Cf",
    "Es", "Fm", "Md", "No", "Lr"
]
SYM_TO_Z = {s.upper(): z for z, s in enumerate(ELEMENTS) if s is not None}


def fmt_d(x):
    """Format double with full precision."""
    s = "%.16g" % x
    if "." not in s and "e" not in s and "E" not in s:
        s += ".0"
    return s


def parse_floats(lines, idx, count, mkm):
    vals = []
    nlines = (count + mkm - 1) // mkm
    for _ in range(nlines):
        if idx >= len(lines):
            raise ValueError("unexpected EOF at line %d" % (idx + 1))
        line = lines[idx].strip()
        if not line or line.startswith("*") or line.startswith("!"):
            raise ValueError("blank/comment at line %d" % (idx + 1))
        idx += 1
        line = re.sub(r"[dD]", "E", line)
        vals.extend(float(tok) for tok in line.split())
    if len(vals) != count:
        raise ValueError("expected %d floats, got %d at line %d" % (count, len(vals), idx))
    return vals, idx


def parse_mcp_file(path):
    """Parse Part 2 ($mcp) of a GAMESS-US auxdata/MCP file.
    Returns (entries_dict[z] -> record, truncated_list[(el, z, partial)]).
    """
    raw = open(path, errors="replace").read().splitlines()
    i = 0
    while i < len(raw) and raw[i].strip().lower() != "$mcp":
        i += 1
    if i >= len(raw):
        raise ValueError("no $mcp section in %s" % path)
    i += 1

    entries = {}
    truncated = []

    while i < len(raw):
        s = raw[i].strip()
        if not s or s.startswith("*") or s.startswith("!"):
            i += 1
            continue
        if s.lower().startswith("$end"):
            break
        toks = s.split()
        if len(toks) >= 2 and toks[0].upper() in SYM_TO_Z:
            el_u = toks[0].upper()
            z = SYM_TO_Z[el_u]
            i += 1
            while i < len(raw) and (
                not raw[i].strip()
                or raw[i].strip().startswith("*")
                or raw[i].strip().startswith("!")
            ):
                i += 1
            hdr_ints = [int(x) for x in raw[i].split()]
            i += 1
            while len(hdr_ints) < 9:
                hdr_ints.append(0)
            noan, nos, ngs, nop, ngp, nod, ngd, nof, ngf = hdr_ints[:9]
            m = re.match(r"([0-9.]+)\s*\(\s*(\d+)", raw[i].strip())
            if not m:
                raise ValueError("bad Z/format line %d in %s: %r" % (i + 1, path, raw[i]))
            zeff = float(m.group(1))
            mkm = int(m.group(2))
            i += 1

            aval, i = parse_floats(raw, i, noan, mkm)
            alp, i = parse_floats(raw, i, noan, mkm)
            npow = [int(x) for x in raw[i].split()]
            i += 1
            if len(npow) != noan:
                raise ValueError("npow count mismatch for %s in %s" % (el_u, path))
            locals_t = tuple(zip(npow, aval, alp))

            cores = []
            failed = False
            for l, (nsh, ng) in enumerate([(nos, ngs), (nop, ngp), (nod, ngd), (nof, ngf)]):
                if nsh == 0 or ng == 0:
                    continue
                try:
                    bpar, i = parse_floats(raw, i, nsh, mkm)
                    exps, i = parse_floats(raw, i, ng, mkm)
                    for k in range(nsh):
                        coefs, i = parse_floats(raw, i, ng, mkm)
                        cores.append((l, bpar[k], tuple(exps), tuple(coefs)))
                except ValueError as e:
                    truncated.append((ELEMENTS[z], z, zeff, locals_t, tuple(cores), str(e)))
                    failed = True
                    # Advance to next element header
                    while i < len(raw):
                        t = raw[i].strip().split()
                        if (
                            len(t) >= 2
                            and t[0].upper() in SYM_TO_Z
                            and not raw[i].strip().startswith("*")
                            and not raw[i].strip().startswith("!")
                        ):
                            break
                        i += 1
                    break
            if not failed:
                entries[z] = (z, zeff, locals_t, tuple(cores))
        else:
            i += 1

    return entries, truncated


def main():
    if len(sys.argv) != 3:
        sys.stderr.write("Usage: gms_mcp2c.py <gamess_auxdata_mcp_dir> <out_c_file>\n")
        sys.exit(2)

    mcp_dir = sys.argv[1]
    out_c = sys.argv[2]

    families = sorted(
        fn for fn in os.listdir(mcp_dir)
        if os.path.isfile(os.path.join(mcp_dir, fn))
    )

    fam_data = {}
    fam_trunc = {}
    for fn in families:
        ents, trunc = parse_mcp_file(os.path.join(mcp_dir, fn))
        fam_data[fn] = ents
        fam_trunc[fn] = trunc

    # Repair known truncated entries in GAMESS MCP-DZP (Rb, Sr, Cs, Ba missing d-core block)
    # by verifying exact match of Z_eff, local terms, and parsed s/p core shells against MCP-TZP.
    repaired_notes = []
    for fn, trunc in fam_trunc.items():
        for sym, z, zeff, locals_t, partial_cores, reason in trunc:
            if fn == "MCP-DZP" and "MCP-TZP" in fam_data and z in fam_data["MCP-TZP"]:
                ref_z, ref_zeff, ref_loc, ref_cores = fam_data["MCP-TZP"][z]
                if (
                    ref_zeff == zeff
                    and ref_loc == locals_t
                    and ref_cores[: len(partial_cores)] == partial_cores
                ):
                    fam_data[fn][z] = fam_data["MCP-TZP"][z]
                    repaired_notes.append(
                        "%s %s (Z=%d): missing trailing d-core block in upstream GAMESS file; "
                        "completed from identical MCP-TZP entry" % (fn, sym, z)
                    )
                    continue
            raise SystemExit(
                "ERROR: unrepaired truncated MCP entry %s %s (Z=%d): %s"
                % (fn, sym, z, reason)
            )

    # Deduplicate arrays and atom definitions across all families
    local_pool = {}   # tuple[(n, coeff, alpha)] -> id
    double_pool = {}  # tuple[float] -> id  (shared across core exps & coefs)
    cores_pool = {}   # tuple[(l, b, exp_id, coef_id)] -> id
    def_pool = {}     # (z, zeff, loc_id, cores_id) -> (id, primary_name)

    family_index = []  # list of (family_name, [(z, def_id), ...])

    for fn in families:
        ents = fam_data[fn]
        pairs = []
        for z in sorted(ents.keys()):
            _, zeff, locals_t, cores = ents[z]
            if locals_t not in local_pool:
                local_pool[locals_t] = len(local_pool)
            loc_id = local_pool[locals_t]

            core_ids = []
            for l, bpar, exps, coefs in cores:
                if exps not in double_pool:
                    double_pool[exps] = len(double_pool)
                if coefs not in double_pool:
                    double_pool[coefs] = len(double_pool)
                core_ids.append((l, bpar, double_pool[exps], double_pool[coefs], len(exps)))
            core_key = tuple(core_ids)
            if core_key not in cores_pool:
                cores_pool[core_key] = len(cores_pool)
            cores_id = cores_pool[core_key]

            dkey = (z, zeff, loc_id, cores_id)
            if dkey not in def_pool:
                # Choose a canonical primary name (prefer MCP-TZP / first encountered)
                def_pool[dkey] = (len(def_pool), "%s-%s" % (fn, ELEMENTS[z]))
            def_id = def_pool[dkey][0]
            pairs.append((z, def_id))
        family_index.append((fn, pairs))

    # Build ordered lists from pools
    local_list = [None] * len(local_pool)
    for k, idx in local_pool.items():
        local_list[idx] = k

    double_list = [None] * len(double_pool)
    for k, idx in double_pool.items():
        double_list[idx] = k

    cores_list = [None] * len(cores_pool)
    for k, idx in cores_pool.items():
        cores_list[idx] = k

    def_list = [None] * len(def_pool)
    for dkey, (idx, pname) in def_pool.items():
        def_list[idx] = (dkey, pname)

    # Emit C11 source file
    out = []
    out.append("/*")
    out.append(" * ============================================================================")
    out.append(" * gint_mcp_table.c  --  Built-in GAMESS-US Model Core Potential (MCP) tables")
    out.append(" * ============================================================================")
    out.append(" * AUTO-GENERATED by tools/gms_mcp2c.py from GAMESS-US auxdata/MCP")
    out.append(" *")
    out.append(" * Included families (%d): %s" % (len(families), ", ".join(families)))
    out.append(" * Unique MCP definitions: %d (covering %d family-element mappings)" % (
        len(def_list), sum(len(p) for _, p in family_index)
    ))
    for note in repaired_notes:
        out.append(" * Note: %s" % note)
    out.append(" *")
    out.append(" * Source attribution: GAMESS-US MCP library (Sakai, Miyoshi, Klobukowski,")
    out.append(" * Huzinaga, Noro, Sekiya, Koga, Zeng, Fedorov et al.).")
    out.append(" * ============================================================================")
    out.append(" */")
    out.append('#include "gint_mcp.h"')
    out.append("#include <ctype.h>")
    out.append("#include <stddef.h>")
    out.append("#include <string.h>")
    out.append("")

    # Case-insensitive string compare (pure C11, no POSIX strcasecmp dependency)
    out.append("static int ci_eq(const char *a, const char *b) {")
    out.append("    if (!a || !b) return 0;")
    out.append("    while (*a && *b) {")
    out.append("        if (tolower((unsigned char)*a) != tolower((unsigned char)*b)) return 0;")
    out.append("        a++; b++;")
    out.append("    }")
    out.append("    return *a == '\\0' && *b == '\\0';")
    out.append("}")
    out.append("")

    # Periodic table symbols
    out.append("static const char *const g_elem_sym[104] = {")
    for row in range(0, 104, 10):
        chunk = []
        for z in range(row, min(row + 10, 104)):
            chunk.append("NULL" if ELEMENTS[z] is None else '"%s"' % ELEMENTS[z])
        out.append("    " + ", ".join(chunk) + ("," if row + 10 < 104 else ""))
    out.append("};")
    out.append("")

    # Keep DEMO-MCP-C for backward compatibility with unit tests
    out.append("/* Synthetic minimal test entry (for unit tests) */")
    out.append("static const GintMcpLocalTerm g_demo_c_loc[] = {")
    out.append("    { 0, 0.50, 2.00 },")
    out.append("    { 1, 0.25, 1.20 }")
    out.append("};")
    out.append("static const double g_demo_c_1s_exp[]  = { 15.0, 4.5, 1.8 };")
    out.append("static const double g_demo_c_1s_coef[] = { 0.25, 0.55, 0.30 };")
    out.append("static const GintMcpCoreOrb g_demo_c_cores[] = {")
    out.append("    { 0, 22.0, 3, g_demo_c_1s_exp, g_demo_c_1s_coef }")
    out.append("};")
    out.append("")

    # 1. Deduplicated local potential arrays
    out.append("/* ---- Deduplicated local MCP potential term arrays (%d) ---- */" % len(local_list))
    for idx, locs in enumerate(local_list):
        out.append("static const GintMcpLocalTerm g_loc_%d[] = {" % idx)
        for k, (npow, coeff, alpha) in enumerate(locs):
            comma = "," if k + 1 < len(locs) else ""
            out.append("    { %d, %s, %s }%s" % (npow, fmt_d(coeff), fmt_d(alpha), comma))
        out.append("};")
    out.append("")

    # 2. Deduplicated double arrays (core exponents & coefficients)
    out.append("/* ---- Deduplicated core orbital exponent/coefficient arrays (%d) ---- */" % len(double_list))
    for idx, arr in enumerate(double_list):
        vals = ", ".join(fmt_d(v) for v in arr)
        out.append("static const double g_dbl_%d[] = { %s };" % (idx, vals))
    out.append("")

    # 3. Deduplicated core orbital arrays
    out.append("/* ---- Deduplicated core orbital arrays (%d) ---- */" % len(cores_list))
    for idx, clist in enumerate(cores_list):
        out.append("static const GintMcpCoreOrb g_cor_%d[] = {" % idx)
        for k, (l, bpar, eid, cid, nprim) in enumerate(clist):
            comma = "," if k + 1 < len(clist) else ""
            out.append("    { %d, %s, %d, g_dbl_%d, g_dbl_%d }%s" % (
                l, fmt_d(bpar), nprim, eid, cid, comma
            ))
        out.append("};")
    out.append("")

    # 4. Master table of unique GintMcpAtomDef entries (index 0 = DEMO-MCP-C, 1..N = GAMESS)
    out.append("/* ---- Unique MCP atom definitions (%d GAMESS + 1 DEMO) ---- */" % len(def_list))
    out.append("static const GintMcpAtomDef g_mcp_defs[] = {")
    out.append('    { "DEMO-MCP-C", 6, 4.0, true, true, 2, g_demo_c_loc, 1, g_demo_c_cores },')
    for idx, ((z, zeff, loc_id, cores_id), pname) in enumerate(def_list):
        nloc = len(local_list[loc_id])
        ncor = len(cores_list[cores_id])
        comma = "," if idx + 1 < len(def_list) else ""
        out.append('    { "%s", %d, %s, true, true, %d, g_loc_%d, %d, g_cor_%d }%s' % (
            pname, z, fmt_d(zeff), nloc, loc_id, ncor, cores_id, comma
        ))
    out.append("};")
    out.append("static const int g_mcp_n_defs = (int)(sizeof(g_mcp_defs) / sizeof(g_mcp_defs[0]));")
    out.append("")

    # 5. Family -> (z -> def_index) lookup tables
    out.append("typedef struct { int z; int def_idx; } McpZMap;")
    out.append("typedef struct { const char *name; int n_elem; const McpZMap *map; } McpFamily;")
    out.append("")
    for fi, (fn, pairs) in enumerate(family_index):
        items = ", ".join("{ %d, %d }" % (z, did + 1) for z, did in pairs)
        out.append("static const McpZMap g_fmap_%d[] = { %s };" % (fi, items))
    out.append("")
    out.append("static const McpFamily g_families[] = {")
    for fi, (fn, pairs) in enumerate(family_index):
        comma = "," if fi + 1 < len(family_index) else ""
        out.append('    { "%s", %d, g_fmap_%d }%s' % (fn, len(pairs), fi, comma))
    out.append("};")
    out.append("static const int g_n_families = (int)(sizeof(g_families) / sizeof(g_families[0]));")
    out.append("")

    # 6. Public lookup API implementations
    out.append("static int symbol_to_z(const char *sym) {")
    out.append("    if (!sym || !sym[0]) return -1;")
    out.append("    for (int z = 1; z < 104; z++) {")
    out.append("        if (g_elem_sym[z] && ci_eq(g_elem_sym[z], sym)) return z;")
    out.append("    }")
    out.append("    return -1;")
    out.append("}")
    out.append("")
    out.append("int gint_mcp_family_count(void) {")
    out.append("    return g_n_families;")
    out.append("}")
    out.append("")
    out.append("const char *gint_mcp_family_name(int index) {")
    out.append("    if (index < 0 || index >= g_n_families) return NULL;")
    out.append("    return g_families[index].name;")
    out.append("}")
    out.append("")
    out.append("const GintMcpAtomDef *gint_mcp_find(const char *family, int z_atomic) {")
    out.append("    if (!family || z_atomic <= 0) return NULL;")
    out.append("    for (int fi = 0; fi < g_n_families; fi++) {")
    out.append("        if (ci_eq(g_families[fi].name, family)) {")
    out.append("            /* Binary search on sorted z */")
    out.append("            int lo = 0, hi = g_families[fi].n_elem - 1;")
    out.append("            const McpZMap *m = g_families[fi].map;")
    out.append("            while (lo <= hi) {")
    out.append("                int mid = (lo + hi) / 2;")
    out.append("                if (m[mid].z == z_atomic) return &g_mcp_defs[m[mid].def_idx];")
    out.append("                if (m[mid].z < z_atomic) lo = mid + 1;")
    out.append("                else hi = mid - 1;")
    out.append("            }")
    out.append("            return NULL;")
    out.append("        }")
    out.append("    }")
    out.append("    return NULL;")
    out.append("}")
    out.append("")
    out.append("const GintMcpAtomDef *gint_mcp_find_symbol(const char *family, const char *symbol) {")
    out.append("    int z = symbol_to_z(symbol);")
    out.append("    if (z <= 0) return NULL;")
    out.append("    return gint_mcp_find(family, z);")
    out.append("}")
    out.append("")
    out.append("const GintMcpAtomDef *gint_mcp_find_builtin(const char *name) {")
    out.append("    if (!name) return NULL;")
    out.append("    /* 1. Direct match against primary names (including DEMO-MCP-C) */")
    out.append("    for (int i = 0; i < g_mcp_n_defs; i++) {")
    out.append("        if (ci_eq(g_mcp_defs[i].name, name)) return &g_mcp_defs[i];")
    out.append("    }")
    out.append('    /* 2. Parse "<FAMILY>-<SYMBOL>" (e.g. "MCP-DZP-Fe", "ZFK3-DK3-I") */')
    out.append("    const char *dash = strrchr(name, '-');")
    out.append("    if (dash && dash > name && dash[1] != '\\0') {")
    out.append("        int z = symbol_to_z(dash + 1);")
    out.append("        if (z > 0) {")
    out.append("            size_t flen = (size_t)(dash - name);")
    out.append("            if (flen < 64) {")
    out.append("                char fbuf[64];")
    out.append("                memcpy(fbuf, name, flen);")
    out.append("                fbuf[flen] = '\\0';")
    out.append("                return gint_mcp_find(fbuf, z);")
    out.append("            }")
    out.append("        }")
    out.append("    }")
    out.append("    return NULL;")
    out.append("}")
    out.append("")
    out.append("int gint_mcp_builtin_count(void) {")
    out.append("    return g_mcp_n_defs;")
    out.append("}")
    out.append("")
    out.append("const GintMcpAtomDef *gint_mcp_builtin_at(int index) {")
    out.append("    if (index < 0 || index >= g_mcp_n_defs) return NULL;")
    out.append("    return &g_mcp_defs[index];")
    out.append("}")
    out.append("")

    with open(out_c, "w", encoding="utf-8", newline="\n") as fh:
        fh.write("\n".join(out))

    print("Generated %s:" % out_c)
    print("  Families          : %d" % len(families))
    print("  Family-elem pairs : %d" % sum(len(p) for _, p in family_index))
    print("  Unique MCP defs   : %d (+1 DEMO-MCP-C)" % len(def_list))
    print("  Local term arrays : %d" % len(local_list))
    print("  Double arrays     : %d" % len(double_list))
    print("  Core orb arrays   : %d" % len(cores_list))
    print("  Output size       : %.1f KB" % (os.path.getsize(out_c) / 1024.0))
    for note in repaired_notes:
        print("  [repaired] %s" % note)


if __name__ == "__main__":
    main()
