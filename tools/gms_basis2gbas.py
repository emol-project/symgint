#!/usr/bin/env python3
"""
gms_basis2gbas.py  --  Extract GAMESS-US basis sets & MCP tables into libgint_c
                       file tables (tables/basis/*.gbas & tables/mcp/*.gmcp).

Usage:
    python3 tools/gms_basis2gbas.py <gamess_root_dir> <out_tables_dir> [--skip-builtin]

Extracts:
  1. All 24 Sapporo all-electron basis sets from <gamess>/auxdata/BASES/*
  2. All 21 MCP families (Part 1 valence basis + Part 2 core potentials) from
     <gamess>/auxdata/MCP/*
  3. Built-in GAMESS basis sets (Pople, Dunning cc-pV*Z / aug-cc-pV*Z /
     cc-pCV*Z, Jensen pc-* / pcseg-*, Karlsruhe KTZV*, Huzinaga MINI/MIDI/DZV/TZV,
     MINIX, G3L) via <gamess>/gamess.00.x EXETYP=CHECK (skipped if --skip-builtin).

Output format:
  - <out_tables_dir>/basis/<safe_name>.gbas  (gintbas 1)
  - <out_tables_dir>/basis/INDEX
  - <out_tables_dir>/mcp/<name>.gmcp         (gintmcp 1)
"""

import os
import re
import shutil
import subprocess
import sys
import tempfile
from concurrent.futures import ThreadPoolExecutor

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
SHELL_TO_L = {"S": 0, "P": 1, "D": 2, "F": 3, "G": 4, "H": 5, "I": 6, "K": 7}


def fmt_d(x):
    s = "%.16g" % x
    if "." not in s and "e" not in s and "E" not in s:
        s += ".0"
    return s


def safe_filename(name):
    """Map basis name to portable filename stem (must match gint_basis_db.c)."""
    return name.replace("*", "_s").replace("+", "_p").replace("/", "_")


def parse_f(tok):
    return float(re.sub(r"[dD]", "E", tok))


# ---------------------------------------------------------------------------
# 1. Parse GAMESS external basis format (auxdata/BASES/* & auxdata/MCP/* Pt 1)
# ---------------------------------------------------------------------------
def parse_gamess_part1(path):
    """Return dict[z] -> list of (l, [(exp, coef), ...])."""
    raw = open(path, errors="replace").read().splitlines()
    out = {}
    i = 0
    n = len(raw)
    cur_z = None
    cur_shells = None

    while i < n:
        s = raw[i].strip()
        if s.lower() == "$mcp":
            break
        if not s or s[0] in "*!":
            i += 1
            continue
        toks = s.split()
        # Element header line: "<SYM> <TAG>" where SYM is an element and TAG is not a pure int
        if (
            len(toks) >= 2
            and toks[0].upper() in SYM_TO_Z
            and not toks[1].isdigit()
            and toks[0].upper() not in ("S", "P", "F", "I", "H") or (
                len(toks) >= 2
                and toks[0].upper() in SYM_TO_Z
                and not toks[1].isdigit()
                and not re.match(r"^[+-]?(\d+\.?\d*|\.\d+)([eEdD][+-]?\d+)?$", toks[1])
            )
        ):
            if cur_z is not None and cur_shells:
                out[cur_z] = cur_shells
            cur_z = SYM_TO_Z[toks[0].upper()]
            cur_shells = []
            i += 1
            continue

        # Shell header line: "<L_CHAR> <NPRIM>"
        if cur_z is not None and len(toks) >= 2 and toks[1].isdigit():
            sh_ch = toks[0].upper()
            nprim = int(toks[1])
            if sh_ch in SHELL_TO_L or sh_ch == "L":
                i += 1
                exps, cs, cp = [], [], []
                got = 0
                while got < nprim and i < n:
                    ps = raw[i].strip()
                    if not ps or ps[0] in "*!":
                        i += 1
                        continue
                    pt = ps.split()
                    # Guard against orphan empty shell headers in upstream GAMESS ZFK* files
                    if got == 0 and (len(pt) < 3 or not pt[0].isdigit()):
                        break
                    i += 1
                    ex = parse_f(pt[1])
                    exps.append(ex)
                    cs.append(parse_f(pt[2]))
                    if sh_ch == "L":
                        cp.append(parse_f(pt[3]))
                    got += 1
                if got == 0:
                    continue
                if got != nprim:
                    raise ValueError("%s: truncated shell %s for Z=%d" % (path, sh_ch, cur_z))
                if sh_ch == "L":
                    cur_shells.append((0, list(zip(exps, cs))))
                    cur_shells.append((1, list(zip(exps, cp))))
                else:
                    cur_shells.append((SHELL_TO_L[sh_ch], list(zip(exps, cs))))
                continue
        i += 1

    if cur_z is not None and cur_shells:
        out[cur_z] = cur_shells
    return out


# ---------------------------------------------------------------------------
# 2. Parse GAMESS MCP Part 2 ($mcp)
# ---------------------------------------------------------------------------
def parse_floats(lines, idx, count, mkm):
    vals = []
    for _ in range((count + mkm - 1) // mkm):
        if idx >= len(lines):
            raise ValueError("EOF at line %d" % (idx + 1))
        line = lines[idx].strip()
        if not line or line[0] in "*!":
            raise ValueError("blank/comment at line %d" % (idx + 1))
        idx += 1
        vals.extend(parse_f(t) for t in line.split())
    if len(vals) != count:
        raise ValueError("expected %d floats, got %d" % (count, len(vals)))
    return vals, idx


def parse_gamess_mcp_part2(path):
    raw = open(path, errors="replace").read().splitlines()
    i = 0
    while i < len(raw) and raw[i].strip().lower() != "$mcp":
        i += 1
    if i >= len(raw):
        return {}, []
    i += 1
    entries, trunc = {}, []
    while i < len(raw):
        s = raw[i].strip()
        if not s or s[0] in "*!":
            i += 1
            continue
        if s.lower().startswith("$end"):
            break
        toks = s.split()
        if len(toks) >= 2 and toks[0].upper() in SYM_TO_Z:
            z = SYM_TO_Z[toks[0].upper()]
            i += 1
            while i < len(raw) and (not raw[i].strip() or raw[i].strip()[0] in "*!"):
                i += 1
            ints = [int(x) for x in raw[i].split()]
            i += 1
            while len(ints) < 9:
                ints.append(0)
            noan, nos, ngs, nop, ngp, nod, ngd, nof, ngf = ints[:9]
            m = re.match(r"([0-9.]+)\s*\(\s*(\d+)", raw[i].strip())
            zeff, mkm = float(m.group(1)), int(m.group(2))
            i += 1
            aval, i = parse_floats(raw, i, noan, mkm)
            alp, i = parse_floats(raw, i, noan, mkm)
            npow = [int(x) for x in raw[i].split()]
            i += 1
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
                    trunc.append((ELEMENTS[z], z, zeff, locals_t, tuple(cores), str(e)))
                    failed = True
                    while i < len(raw):
                        t = raw[i].strip().split()
                        if len(t) >= 2 and t[0].upper() in SYM_TO_Z and raw[i].strip()[0] not in "*!":
                            break
                        i += 1
                    break
            if not failed:
                entries[z] = (z, zeff, locals_t, tuple(cores))
        else:
            i += 1
    return entries, trunc


# ---------------------------------------------------------------------------
# 3. Extract GAMESS built-in basis sets via gamess.00.x EXETYP=CHECK
# ---------------------------------------------------------------------------
# Tuple: (canonical_name, gbasis_card, spherical_default, max_z_probe)
BUILTIN_SPECS = [
    # Pople minimal & split-valence
    ("STO-2G",      "GBASIS=STO NGAUSS=2",                             False, 54),
    ("STO-3G",      "GBASIS=STO NGAUSS=3",                             False, 54),
    ("STO-6G",      "GBASIS=STO NGAUSS=6",                             False, 54),
    ("3-21G",       "GBASIS=N21 NGAUSS=3",                             False, 54),
    ("6-21G",       "GBASIS=N21 NGAUSS=6",                             False, 18),
    ("4-31G",       "GBASIS=N31 NGAUSS=4",                             False, 18),
    ("6-31G",       "GBASIS=N31 NGAUSS=6",                             False, 36),
    ("6-31G*",      "GBASIS=N31 NGAUSS=6 NDFUNC=1",                    False, 36),
    ("6-31G**",     "GBASIS=N31 NGAUSS=6 NDFUNC=1 NPFUNC=1",           False, 36),
    ("6-31+G*",     "GBASIS=N31 NGAUSS=6 NDFUNC=1 DIFFSP=.T.",         False, 18),
    ("6-31++G**",   "GBASIS=N31 NGAUSS=6 NDFUNC=1 NPFUNC=1 DIFFSP=.T. DIFFS=.T.", False, 18),
    ("6-311G",      "GBASIS=N311 NGAUSS=6",                            True,  36),
    ("6-311G*",     "GBASIS=N311 NGAUSS=6 NDFUNC=1",                   True,  36),
    ("6-311G**",    "GBASIS=N311 NGAUSS=6 NDFUNC=1 NPFUNC=1",          True,  36),
    ("6-311+G*",    "GBASIS=N311 NGAUSS=6 NDFUNC=1 DIFFSP=.T.",        True,  36),
    ("6-311++G**",  "GBASIS=N311 NGAUSS=6 NDFUNC=1 NPFUNC=1 DIFFSP=.T. DIFFS=.T.", True, 36),
    # Dunning correlation-consistent (spherical harmonics)
    ("cc-pVDZ",      "GBASIS=CCD",   True, 36),
    ("cc-pVTZ",      "GBASIS=CCT",   True, 36),
    ("cc-pVQZ",      "GBASIS=CCQ",   True, 36),
    ("cc-pV5Z",      "GBASIS=CC5",   True, 36),
    ("aug-cc-pVDZ",  "GBASIS=ACCD",  True, 36),
    ("aug-cc-pVTZ",  "GBASIS=ACCT",  True, 36),
    ("aug-cc-pVQZ",  "GBASIS=ACCQ",  True, 36),
    ("aug-cc-pV5Z",  "GBASIS=ACC5",  True, 36),
    ("cc-pCVDZ",     "GBASIS=CCDC",  True, 18),
    ("cc-pCVTZ",     "GBASIS=CCTC",  True, 18),
    ("cc-pCVQZ",     "GBASIS=CCQC",  True, 18),
    ("aug-cc-pCVDZ", "GBASIS=ACCDC", True, 18),
    ("aug-cc-pCVTZ", "GBASIS=ACCTC", True, 18),
    ("aug-cc-pCVQZ", "GBASIS=ACCQC", True, 18),
    # Jensen polarization-consistent (segmented & original)
    ("pcseg-0",      "GBASIS=PCSEG-0", True, 36),
    ("pcseg-1",      "GBASIS=PCSEG-1", True, 36),
    ("pcseg-2",      "GBASIS=PCSEG-2", True, 36),
    ("pcseg-3",      "GBASIS=PCSEG-3", True, 36),
    ("aug-pcseg-0",  "GBASIS=APCSEG-0", True, 36),
    ("aug-pcseg-1",  "GBASIS=APCSEG-1", True, 36),
    ("aug-pcseg-2",  "GBASIS=APCSEG-2", True, 36),
    ("aug-pcseg-3",  "GBASIS=APCSEG-3", True, 36),
    ("pc-0",         "GBASIS=PC0",     True, 36),
    ("pc-1",         "GBASIS=PC1",     True, 36),
    ("pc-2",         "GBASIS=PC2",     True, 36),
    ("pc-3",         "GBASIS=PC3",     True, 36),
    # Karlsruhe (Ahlrichs)
    ("KTZV",         "GBASIS=KTZV",    True, 18),
    ("KTZVP",        "GBASIS=KTZVP",   True, 18),
    ("KTZVPP",       "GBASIS=KTZVPP",  True, 18),
    # Huzinaga / Dunning-Hay
    ("MINI",         "GBASIS=MINI",    False, 54),
    ("MIDI",         "GBASIS=MIDI",    False, 54),
    ("DZV",          "GBASIS=DZV",     False, 18),
    ("TZV",          "GBASIS=TZV",     False, 36),
    ("MINIX",        "GBASIS=MINIX",   False, 54),
]


def parse_gamess_check_output(txt):
    """Parse ATOMIC BASIS SET section of GAMESS EXETYP=CHECK output.
    Returns dict[z] -> list of (l, [(exp, coef), ...]).
    """
    m = re.search(r"ATOMIC BASIS SET\s*\n\s*-+(.*?)TOTAL NUMBER OF BASIS SET SHELLS", txt, re.S)
    if not m:
        return {}
    block = m.group(1)
    out = {}
    cur_z = None
    # Group primitives by shell index
    shells_by_id = {}  # sh_id -> (sh_type, [(exp, c1, c2_or_None), ...])
    sh_order = []

    def flush():
        nonlocal cur_z, shells_by_id, sh_order
        if cur_z is not None and sh_order:
            sh_list = []
            for sid in sh_order:
                st, prims = shells_by_id[sid]
                if st == "L":
                    sh_list.append((0, [(e, c1) for e, c1, _ in prims]))
                    sh_list.append((1, [(e, c2) for e, _, c2 in prims]))
                else:
                    sh_list.append((SHELL_TO_L[st], [(e, c1) for e, c1, _ in prims]))
            out[cur_z] = sh_list
        shells_by_id = {}
        sh_order = []

    for line in block.splitlines():
        s = line.strip()
        if not s:
            continue
        toks = s.split()
        # Atom label line: e.g. "C" or "Fe" (single token)
        if len(toks) == 1 and toks[0].upper() in SYM_TO_Z:
            flush()
            cur_z = SYM_TO_Z[toks[0].upper()]
            continue
        # Primitive line: "<sh_id> <TYPE> <prim_id> <exp> <c1> [c2]"
        if (
            cur_z is not None
            and len(toks) >= 5
            and toks[0].isdigit()
            and toks[2].isdigit()
            and (toks[1].upper() in SHELL_TO_L or toks[1].upper() == "L")
        ):
            sid = int(toks[0])
            st = toks[1].upper()
            ex = parse_f(toks[3])
            c1 = parse_f(toks[4])
            c2 = parse_f(toks[5]) if (st == "L" and len(toks) >= 6) else None
            if sid not in shells_by_id:
                shells_by_id[sid] = (st, [])
                sh_order.append(sid)
            shells_by_id[sid][1].append((ex, c1, c2))
    flush()
    return out


def probe_gamess_builtin(gms_root, name, basis_card, ispher, max_z):
    """Run GAMESS EXETYP=CHECK on elements 1..max_z (batching or fallback per-element)."""
    # First try a single batch of all elements 1..max_z; if any element is unsupported,
    # GAMESS aborts on the first unsupported element, so we probe via binary/chunking.
    tmpdir = tempfile.mkdtemp(prefix="gms_bex_")
    try:
        def run_subset(z_list):
            if not z_list:
                return {}
            job = "bex"
            inp_lines = [
                " $CONTRL SCFTYP=RHF RUNTYP=ENERGY EXETYP=CHECK ISPHER=%d $END" % (1 if ispher else 0),
                " $SYSTEM MWORDS=20 $END",
                " $BASIS %s $END" % basis_card,
                " $DATA",
                "%s extract" % name,
                "C1",
            ]
            for idx, z in enumerate(z_list):
                inp_lines.append("%-3s %4.1f  %8.2f  0.0  0.0" % (ELEMENTS[z], float(z), 10.0 * idx))
            inp_lines.append(" $END")
            inp_path = os.path.join(tmpdir, job + ".inp")
            with open(inp_path, "w") as fh:
                fh.write("\n".join(inp_lines) + "\n")
            cmd = (
                'export GMSPATH="%s"; export SCR="%s"; export USERSCR="%s"; export JOB="%s"; '
                'source "$GMSPATH/gms-files.bash" >/dev/null 2>&1; '
                'cp "%s" "$INPUT"; '
                '"$GMSPATH/ddikick.x" "$GMSPATH/gamess.00.x" "$JOB" -ddi 1 1 localhost:cpus=1 -scr "$SCR" '
                '2>&1 || true'
            ) % (gms_root, tmpdir, tmpdir, job, inp_path)
            p = subprocess.run(["bash", "-c", cmd], capture_output=True, text=True)
            # Clean scratch files between runs
            for fn in os.listdir(tmpdir):
                if fn != job + ".inp":
                    try:
                        os.remove(os.path.join(tmpdir, fn))
                    except OSError:
                        pass
            return parse_gamess_check_output(p.stdout)

        # Divide-and-conquer: if a whole chunk succeeds (all elements returned), done in 1 run!
        # Otherwise bisect to skip unsupported elements (e.g. noble gases or transition metals).
        result = {}

        def collect(zs):
            if not zs:
                return
            got = run_subset(zs)
            if len(got) == len(zs):
                result.update(got)
                return
            if len(zs) == 1:
                if got:
                    result.update(got)
                return
            mid = len(zs) // 2
            collect(zs[:mid])
            collect(zs[mid:])

        # Chunk by 18 elements (one periodic row) to keep GAMESS MXGTOT/MXSH small
        all_zs = list(range(1, max_z + 1))
        for start in range(0, len(all_zs), 18):
            collect(all_zs[start : start + 18])
        return result
    finally:
        shutil.rmtree(tmpdir, ignore_errors=True)


# ---------------------------------------------------------------------------
# 4. Writers for .gbas and .gmcp
# ---------------------------------------------------------------------------
def write_gbas(out_path, name, kind, mcp_name, spherical, source_desc, elem_dict):
    lines = [
        "gintbas 1",
        "name %s" % name,
        "kind %s" % kind,
        "mcp %s" % (mcp_name if mcp_name else "none"),
        "spherical %d" % (1 if spherical else 0),
        "source %s" % source_desc,
        "",
    ]
    for z in sorted(elem_dict.keys()):
        shells = elem_dict[z]
        lines.append("element %s %d %d" % (ELEMENTS[z], z, len(shells)))
        for l, prims in shells:
            lines.append("shell %d %d" % (l, len(prims)))
            for ex, co in prims:
                lines.append("  %s %s" % (fmt_d(ex), fmt_d(co)))
        lines.append("")
    with open(out_path, "w", encoding="utf-8", newline="\n") as fh:
        fh.write("\n".join(lines))


def write_gmcp(out_path, name, source_desc, mcp_dict):
    lines = [
        "gintmcp 1",
        "name %s" % name,
        "source %s" % source_desc,
        "",
    ]
    for z in sorted(mcp_dict.keys()):
        _, zeff, locals_t, cores = mcp_dict[z]
        lines.append("element %s %d %s %d %d" % (
            ELEMENTS[z], z, fmt_d(zeff), len(locals_t), len(cores)
        ))
        for npow, coeff, alpha in locals_t:
            lines.append("local %d %s %s" % (npow, fmt_d(coeff), fmt_d(alpha)))
        for l, bpar, exps, coefs in cores:
            lines.append("core %d %s %d" % (l, fmt_d(bpar), len(exps)))
            for ex, co in zip(exps, coefs):
                lines.append("  %s %s" % (fmt_d(ex), fmt_d(co)))
        lines.append("")
    with open(out_path, "w", encoding="utf-8", newline="\n") as fh:
        fh.write("\n".join(lines))


def main():
    args = sys.argv[1:]
    skip_builtin = "--skip-builtin" in args
    pos = [a for a in args if not a.startswith("--")]
    if len(pos) != 2:
        sys.stderr.write("Usage: gms_basis2gbas.py <gamess_root_dir> <out_tables_dir> [--skip-builtin]\n")
        sys.exit(2)

    gms_root, out_dir = pos
    bas_dir = os.path.join(out_dir, "basis")
    mcp_dir = os.path.join(out_dir, "mcp")
    os.makedirs(bas_dir, exist_ok=True)
    os.makedirs(mcp_dir, exist_ok=True)

    index_rows = []  # (name, fname, kind, sph, n_elem, z_min, z_max)

    # --- 1. auxdata/BASES (Sapporo 24 all-electron sets) ---
    src_bases = os.path.join(gms_root, "auxdata", "BASES")
    print("=== [1/3] Converting auxdata/BASES (Sapporo all-electron) ===")
    for fn in sorted(os.listdir(src_bases)):
        p = os.path.join(src_bases, fn)
        if not os.path.isfile(p):
            continue
        ed = parse_gamess_part1(p)
        fname = safe_filename(fn) + ".gbas"
        write_gbas(
            os.path.join(bas_dir, fname), fn, "all", None, True,
            "GAMESS-US gms24jul auxdata/BASES/%s" % fn, ed
        )
        zs = sorted(ed.keys())
        index_rows.append((fn, fname, "all", 1, len(zs), zs[0], zs[-1]))
        print("  %-12s -> %-18s (%2d elements, Z=%d..%d)" % (fn, fname, len(zs), zs[0], zs[-1]))

    # --- 2. auxdata/MCP (21 MCP families: Part 1 basis + Part 2 core potentials) ---
    src_mcp = os.path.join(gms_root, "auxdata", "MCP")
    print("\n=== [2/3] Converting auxdata/MCP (21 MCP valence basis + core potentials) ===")
    mcp_part2_all = {}
    mcp_trunc_all = {}
    mcp_part1_all = {}
    for fn in sorted(os.listdir(src_mcp)):
        p = os.path.join(src_mcp, fn)
        if not os.path.isfile(p):
            continue
        mcp_part1_all[fn] = parse_gamess_part1(p)
        ents, tr = parse_gamess_mcp_part2(p)
        mcp_part2_all[fn] = ents
        mcp_trunc_all[fn] = tr

    # Repair known truncated MCP-DZP Rb, Sr, Cs, Ba from identical MCP-TZP entries
    for fn, tr in mcp_trunc_all.items():
        for sym, z, zeff, locals_t, partial_cores, reason in tr:
            if fn == "MCP-DZP" and "MCP-TZP" in mcp_part2_all and z in mcp_part2_all["MCP-TZP"]:
                _, rzeff, rloc, rcores = mcp_part2_all["MCP-TZP"][z]
                if rzeff == zeff and rloc == locals_t and rcores[: len(partial_cores)] == partial_cores:
                    mcp_part2_all[fn][z] = mcp_part2_all["MCP-TZP"][z]
                    continue
            raise SystemExit("ERROR: unrepaired truncated MCP %s %s: %s" % (fn, sym, reason))

    for fn in sorted(mcp_part1_all.keys()):
        ed = mcp_part1_all[fn]
        md = mcp_part2_all[fn]
        fname = safe_filename(fn) + ".gbas"
        mname = safe_filename(fn) + ".gmcp"
        write_gbas(
            os.path.join(bas_dir, fname), fn, "mcp", fn, True,
            "GAMESS-US gms24jul auxdata/MCP/%s (Part 1)" % fn, ed
        )
        write_gmcp(
            os.path.join(mcp_dir, mname), fn,
            "GAMESS-US gms24jul auxdata/MCP/%s (Part 2)" % fn, md
        )
        zs = sorted(ed.keys())
        index_rows.append((fn, fname, "mcp", 1, len(zs), zs[0], zs[-1]))
        print("  %-12s -> %-18s (%2d bas, %2d mcp)" % (fn, fname, len(ed), len(md)))

    # --- 3. Built-in GAMESS basis sets via gamess.00.x EXETYP=CHECK ---
    gms_exe = os.path.join(gms_root, "gamess.00.x")
    if not skip_builtin and os.path.isfile(gms_exe):
        print("\n=== [3/3] Extracting GAMESS built-in basis sets via EXETYP=CHECK (parallel) ===")

        def _worker(spec):
            name, card, sph, max_z = spec
            return spec, probe_gamess_builtin(gms_root, name, card, sph, max_z)

        with ThreadPoolExecutor(max_workers=6) as ex:
            for (name, card, sph, _), ed in ex.map(_worker, BUILTIN_SPECS):
                if not ed:
                    print("  [WARN] %-14s returned 0 elements (skipped)" % name, flush=True)
                    continue
                fname = safe_filename(name) + ".gbas"
                write_gbas(
                    os.path.join(bas_dir, fname), name, "all", None, sph,
                    "GAMESS-US gms24jul built-in (%s)" % card, ed
                )
                zs = sorted(ed.keys())
                index_rows.append((name, fname, "all", 1 if sph else 0, len(zs), zs[0], zs[-1]))
                print("  %-14s -> %-20s (%2d elements, Z=%d..%d, sph=%d)" % (
                    name, fname, len(zs), zs[0], zs[-1], 1 if sph else 0
                ), flush=True)
    else:
        print("\n=== [3/3] Skipping built-in GAMESS extraction ===")

    # --- Write INDEX ---
    idx_path = os.path.join(bas_dir, "INDEX")
    with open(idx_path, "w", encoding="utf-8", newline="\n") as fh:
        fh.write("# libgint_c basis set table index (generated from GAMESS-US gms24jul)\n")
        fh.write("# NAME              FILE                     KIND  SPH  NELEM  Z_RANGE\n")
        for name, fname, kind, sph, nel, z0, z1 in sorted(index_rows, key=lambda r: r[0].upper()):
            fh.write("%-18s  %-24s %-4s  %d    %3d    %d..%d\n" % (
                name, fname, kind, sph, nel, z0, z1
            ))
    print("\nWrote %s (%d basis sets total)." % (idx_path, len(index_rows)))


if __name__ == "__main__":
    main()
