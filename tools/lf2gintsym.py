#!/usr/bin/env python3
"""Convert LeanFS point-group tables (format leanfs-table/1, JSON) to flat .gsym files
for libgint_c (pure C11 symmetry layer).

Usage:
    python3 lf2gintsym.py LEANFS_TABLES_LF_DIR OUTDIR [GROUP ...]

If no GROUP is given, converts all 34 supported point groups (real irreps,
multiplicity-free couplings; Cinfv/Dinfh are implemented in closed form in C
per LeanFS SHELL_ENGINE.md section 11 and are not converted from tables).

Data provenance:
    Numbers are verbatim from LeanFS (commit 1078201, shell-contract 1.46,
    Apache-2.0 license). Where cg_ssq is provided and non-null, the exact
    double-precision signed square root is written and checked against cg.
    For G x C_i groups ("parity_product_of"), couplings are expanded from the
    base group G using the exact parity product rule of LeanFS lftab.expand_parity.
"""
import hashlib
import json
import math
import os
import sys

MAJOR = "1"
PROVENANCE = "LeanFS 1078201, Apache-2.0"

SUPPORTED_POINT_GROUPS = [
    "C1", "Cs", "Ci", "C2", "C2v", "C2h",
    "D2", "D2h",
    "C3v", "D3", "D3h", "D3d",
    "C4v", "D4", "D2d", "D4h", "D4d",
    "C5v", "D5", "D5h", "D5d",
    "C6v", "D6", "D6h", "D6d",
    "C7v", "D7", "D7h", "D7d",
    "C8v", "D8", "D8h",
    "O", "Oh", "Td",
]


def read_contract(src_lf_dir):
    path = os.path.join(os.path.dirname(os.path.abspath(src_lf_dir)), "shell_contract.json")
    if not os.path.exists(path):
        raise SystemExit("ERROR: shell_contract.json not found next to %s" % src_lf_dir)
    with open(path, encoding="utf-8") as fh:
        t = json.load(fh)
    if t.get("contract") != "shell-contract" or t["version"].split(".")[0] != MAJOR:
        raise SystemExit("ERROR: unsupported contract %s %s (need shell-contract %s.x)"
                         % (t.get("contract"), t.get("version"), MAJOR))
    sha = {e["file"]: e["sha256"] for e in t["tables"]}
    return t["version"], sha


def load_checked(src_lf_dir, filename, sha):
    path = os.path.join(src_lf_dir, filename)
    if not os.path.exists(path):
        raise SystemExit("ERROR: missing table %s" % path)
    with open(path, "rb") as fh:
        raw = fh.read()
    if filename not in sha:
        raise SystemExit("ERROR: %s is not listed in shell_contract.json" % filename)
    if hashlib.sha256(raw).hexdigest() != sha[filename]:
        raise SystemExit("ERROR: SHA-256 mismatch for %s" % filename)
    return json.loads(raw.decode("utf-8"))


def real_val(v):
    if isinstance(v, list):
        if abs(v[1]) > 1e-12:
            raise SystemExit("ERROR: complex number encountered in real table: %r" % (v,))
        return float(v[0])
    return float(v)


def from_ssq(s):
    s = s.strip()
    neg = s.startswith("-")
    if neg:
        s = s[1:]
    p, _, q = s.partition("/")
    val = math.sqrt(int(p) / int(q or "1"))
    return -val if neg else val


def exact_val(v, ssq):
    fv = real_val(v)
    if ssq is None:
        return fv
    ev = from_ssq(ssq)
    if abs(ev - fv) > 1e-9:
        raise SystemExit("ERROR: cg value and cg_ssq disagree: %r vs %r" % (fv, ssq))
    return ev


def parity_label(label, par):
    """Exact copy of LeanFS lftab.parity_label."""
    if label.startswith("Sigma"):
        return label[:-1] + par + label[-1]
    if label.endswith(")"):
        return label[:-3] + par + label[-3:]
    return label + par


def fmt(x):
    return repr(float(x))


def convert_group(src_lf_dir, out_dir, name, version, sha):
    fname = name + ".json"
    t = load_checked(src_lf_dir, fname, sha)
    if t.get("format") != "leanfs-table/1" or t.get("kind") != "group":
        raise SystemExit("ERROR: %s is not a leanfs-table/1 group table" % fname)
    if t["group"].get("truncated"):
        raise SystemExit("ERROR: %s is truncated (use closed-form linear group in C instead)" % fname)

    irreps = t["irreps"]
    for ir in irreps:
        if not ir.get("real") or ir.get("fs") != 1:
            raise SystemExit("ERROR: %s irrep %s is not real (fs=%r, real=%r); out of scope"
                             % (fname, ir["label"], ir.get("fs"), ir.get("real")))

    labels = [ir["label"] for ir in irreps]
    idx = {lab: i for i, lab in enumerate(labels)}
    ops = t["group"]["operations"]
    nops = len(ops)

    # Expand couplings (directly or via parity_product_of)
    base_name = t["group"].get("parity_product_of")
    couplings = []  # list of (ix, iy, iz, sym, flat_B_values)
    if base_name:
        base = load_checked(src_lf_dir, base_name + ".json", sha)
        mulp = {("g", "g"): "g", ("g", "u"): "u", ("u", "g"): "u", ("u", "u"): "g"}
        for c in base.get("couplings", []):
            if c["mult"] != 1:
                raise SystemExit("ERROR: %s (base %s) has mult=%d in %s x %s -> %s"
                                 % (fname, base_name, c["mult"], c["x"], c["y"], c["z"]))
            sym = c["sym"][0] if c.get("sym") else 0
            B = c["cg"][0]
            S = c["cg_ssq"][0] if "cg_ssq" in c else None
            flat = [exact_val(v, S[r][q] if S else None)
                    for r, row in enumerate(B) for q, v in enumerate(row)]
            for p in ("g", "u"):
                for q in ("g", "u"):
                    lx = parity_label(c["x"], p)
                    ly = parity_label(c["y"], q)
                    lz = parity_label(c["z"], mulp[(p, q)])
                    # sym only applies when x == y AND p == q
                    csym = sym if (lx == ly) else 0
                    couplings.append((idx[lx], idx[ly], idx[lz], csym, flat))
    else:
        for c in t.get("couplings", []):
            if c["mult"] != 1:
                raise SystemExit("ERROR: %s has mult=%d in %s x %s -> %s (multiplicity out of scope)"
                                 % (fname, c["mult"], c["x"], c["y"], c["z"]))
            sym = c["sym"][0] if c.get("sym") else 0
            B = c["cg"][0]
            S = c["cg_ssq"][0] if "cg_ssq" in c else None
            flat = [exact_val(v, S[r][q] if S else None)
                    for r, row in enumerate(B) for q, v in enumerate(row)]
            couplings.append((idx[c["x"]], idx[c["y"]], idx[c["z"]], sym, flat))

    lines = [
        "gintsym 1",
        "contract shell-contract %s" % version,
        "source %s leanfs-table/1 (%s)" % (fname, PROVENANCE),
        "name %s" % name,
        "nops %d" % nops,
    ]
    for A in ops:
        lines.append(" ".join(fmt(real_val(v)) for row in A for v in row))

    lines.append("nirr %d" % len(irreps))
    for ir in irreps:
        par = ir.get("parity")
        par_i = 1 if par == "g" else (-1 if par == "u" else 0)
        lines.append("irrep %s %d %d" % (ir["label"], ir["dim"], par_i))
        mats = ir["matrices"]
        if len(mats) != nops:
            raise SystemExit("ERROR: %s irrep %s has %d matrices != nops %d"
                             % (fname, ir["label"], len(mats), nops))
        for M in mats:
            lines.append(" ".join(fmt(real_val(v)) for row in M for v in row))

    lines.append("ncoup %d" % len(couplings))
    for ix, iy, iz, sym, flat in couplings:
        lines.append("%d %d %d %d" % (ix, iy, iz, sym))
        lines.append(" ".join(fmt(v) for v in flat))

    out_path = os.path.join(out_dir, name + ".gsym")
    with open(out_path, "w", encoding="utf-8", newline="\n") as fh:
        fh.write("\n".join(lines) + "\n")
    return len(irreps), nops, len(couplings)


def main():
    if len(sys.argv) < 3:
        raise SystemExit(__doc__)
    src_lf_dir = sys.argv[1]
    out_dir = sys.argv[2]
    groups = sys.argv[3:] if len(sys.argv) > 3 else SUPPORTED_POINT_GROUPS

    os.makedirs(out_dir, exist_ok=True)
    version, sha = read_contract(src_lf_dir)
    print("shell-contract %s (SHA-256 verified)" % version)

    with open(os.path.join(out_dir, "CONTRACT"), "w", encoding="utf-8", newline="\n") as fh:
        fh.write("shell-contract %s\n" % version)
        fh.write("source LeanFS commit 1078201 (Apache-2.0)\n")
        fh.write("reference hexpr_shell commit ef0ceae (MIT)\n")

    for g in groups:
        ni, no, nc = convert_group(src_lf_dir, out_dir, g, version, sha)
        print("  %-5s : nops=%2d  nirr=%2d  ncoup=%3d" % (g, no, ni, nc))


if __name__ == "__main__":
    main()
