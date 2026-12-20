#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
# Copyright (c) 2026 Hiroaki Honda and Takeshi Noro
"""
gint_codegen_sp.py — Modern Python + SymPy counterpart to Prof. Fukashi Sasaki's
REDUCE 2 symbolic Fortran code generator for (s, p)-pair two-electron integrals
(archived in docs/Note_Sasaki_GINT_lecture_note.pdf, p. 9).

For bra pair type K in 1..10 and ket pair type L in 1..10 (covering all Cartesian
pair-angular-momentum types up to L_pair <= 2: s, px, py, pz, dxx, dxy, dxz,
dyy, dyz, dzz; 100 cases total, maximum Boys order m = 4), this script applies
Sasaki's radial differentiation rule:

    d H_k(S) / d T = T * H_{k+1}(S),   T in {SX, SY, SZ},

with positive derivatives on the bra pair (D0..D3) and sign-flipped derivatives
on the ket pair (E0..E3), collects the result by Boys-scaled quantities F0..F4,
and emits either Fortran 77 (matching Sasaki's original REDUCE ON FORT output)
or C11 code (with optional common subexpression elimination).

Usage examples:
    python3 tools/gint_codegen_sp.py --verify
    python3 tools/gint_codegen_sp.py --case 10 4 --format fortran --raw-vars
    python3 tools/gint_codegen_sp.py --case 10 4 --format c --cse
    python3 tools/gint_codegen_sp.py --format c --cse -o gint_sp_100.inc
    python3 tools/gint_codegen_sp.py --format fortran -o gint_sp_100.f
    python3 tools/gint_codegen_sp.py --stats
"""

from __future__ import annotations

import argparse
import math
import random
import sys
from typing import Dict, List, Sequence, Tuple

import sympy as sp

# Symbolic variables matching Sasaki's REDUCE 2 program
SX, SY, SZ = sp.symbols("SX SY SZ")
D0, D1, D2, D3 = sp.symbols("D0 D1 D2 D3")
E0, E1, E2, E3 = sp.symbols("E0 E1 E2 E3")
F = sp.symbols("F0:5")  # F0, F1, F2, F3, F4  (representing (-2*mu)^m * F_m(mu*S^2))

PAIR_LABELS: Dict[int, str] = {
    1: "s",
    2: "px",
    3: "py",
    4: "pz",
    5: "dxx",
    6: "dxy",
    7: "dxz",
    8: "dyy",
    9: "dyz",
    10: "dzz",
}


def df(expr: sp.Expr, t: sp.Symbol, order: int = 1) -> sp.Expr:
    """Apply Sasaki's 4-line REDUCE differentiation rule:
        FOR ALL T LET DF(G0,T)=T*G1, DF(G1,T)=T*G2, DF(G2,T)=T*G3, DF(G3,T)=T*G4;
    """
    for _ in range(order):
        res = sp.diff(expr, t)
        for k in range(4):
            res += sp.diff(expr, F[k]) * t * F[k + 1]
        expr = sp.expand(res)
    return expr


def build_bra(K: int) -> sp.Expr:
    """Bra-side differential operator W(K) acting on G0 = F0 (positive derivatives)."""
    G0 = F[0]
    if K == 1:
        W = G0
    elif K in (2, 6, 7):
        W = D0 * G0 + D1 * df(G0, SX)
    elif K in (3, 9):
        W = D0 * G0 + D1 * df(G0, SY)
    elif K == 4:
        W = D0 * G0 + D1 * df(G0, SZ)
    elif K == 5:
        W = D0 * G0 + D1 * df(G0, SX) + D2 * df(G0, SX, 2)
    elif K == 8:
        W = D0 * G0 + D1 * df(G0, SY) + D2 * df(G0, SY, 2)
    elif K == 10:
        W = D0 * G0 + D1 * df(G0, SZ) + D2 * df(G0, SZ, 2)
    else:
        raise ValueError(f"K must be in 1..10, got {K}")

    # Factored mixed-axis d-type operators (dxy, dxz, dyz)
    if K == 6:
        W = D2 * W + D3 * df(W, SY)
    elif K in (7, 9):
        W = D2 * W + D3 * df(W, SZ)
    return W


def build_ket(L: int, W: sp.Expr) -> sp.Expr:
    """Ket-side differential operator Q(K, L) acting on W (sign-flipped derivatives)."""
    if L == 1:
        Q = W
    elif L in (2, 6, 7):
        Q = E0 * W - E1 * df(W, SX)
    elif L in (3, 9):
        Q = E0 * W - E1 * df(W, SY)
    elif L == 4:
        Q = E0 * W - E1 * df(W, SZ)
    elif L == 5:
        Q = E0 * W - E1 * df(W, SX) + E2 * df(W, SX, 2)
    elif L == 8:
        Q = E0 * W - E1 * df(W, SY) + E2 * df(W, SY, 2)
    elif L == 10:
        Q = E0 * W - E1 * df(W, SZ) + E2 * df(W, SZ, 2)
    else:
        raise ValueError(f"L must be in 1..10, got {L}")

    # Factored mixed-axis d-type operators (dxy, dxz, dyz)
    if L == 6:
        Q = E2 * Q - E3 * df(Q, SY)
    elif L in (7, 9):
        Q = E2 * Q - E3 * df(Q, SZ)
    return sp.collect(sp.expand(Q), F)


def build_case(K: int, L: int) -> sp.Expr:
    """Return the Boys-collected symbolic expression Q(K, L) for (K, L) in 1..10."""
    return build_ket(L, build_bra(K))


from sympy.printing.c import C99CodePrinter
from sympy.printing.precedence import PRECEDENCE


class _FastC11Printer(C99CodePrinter):
    """C11 printer that replaces small integer powers with explicit multiplications."""

    def _print_Pow(self, expr: sp.Pow) -> str:
        if expr.exp.is_Integer and 2 <= int(expr.exp) <= 6:
            base = self.parenthesize(expr.base, PRECEDENCE["Mul"])
            n = int(expr.exp)
            return "(" + "*".join([base] * n) + ")"
        return super()._print_Pow(expr)


_C11_PRINTER = _FastC11Printer()


def _format_c_expr(expr: sp.Expr) -> str:
    """Emit clean C11 expression with explicit multiplications for small powers."""
    return _C11_PRINTER.doprint(expr)


def _format_fortran_expr(expr: sp.Expr) -> str:
    """Emit uppercase Fortran 77 expression matching REDUCE ON FORT style."""
    s = sp.fcode(expr, standard=77, source_format="free").replace("\n", "")
    return s.replace(" ", "")


def _wrap_fortran77_stmt(stmt: str, cont_char: str = "X") -> List[str]:
    """Wrap a Fortran 77 statement to columns 7..72 using continuation marker `cont_char`."""
    lines: List[str] = []
    width = 66  # columns 7..72
    pos = 0
    first = True
    while pos < len(stmt):
        chunk = stmt[pos : pos + width]
        prefix = "      " if first else f"     {cont_char}"
        lines.append(prefix + chunk)
        pos += width
        first = False
    return lines


def _apply_dw_subs(s: str, style: str) -> str:
    """Replace D0..D3, E0..E3 with DW(I)..DW(I+3), DW(J)..DW(J+3) (Fortran or C)."""
    if style == "fortran":
        repl = [
            ("D0", "DW(I)"), ("D1", "DW(I+1)"), ("D2", "DW(I+2)"), ("D3", "DW(I+3)"),
            ("E0", "DW(J)"), ("E1", "DW(J+1)"), ("E2", "DW(J+2)"), ("E3", "DW(J+3)"),
        ]
    else:
        repl = [
            ("D0", "dw_i[0]"), ("D1", "dw_i[1]"), ("D2", "dw_i[2]"), ("D3", "dw_i[3]"),
            ("E0", "dw_j[0]"), ("E1", "dw_j[1]"), ("E2", "dw_j[2]"), ("E3", "dw_j[3]"),
        ]
    for old, new in repl:
        s = s.replace(old, new)
    return s


def emit_fortran_case(K: int, L: int, raw_vars: bool = False) -> str:
    """Emit Fortran 77 block for (K, L), reproducing Sasaki's REDUCE ON FORT layout."""
    Q = build_case(K, L)
    M = L + 10 * K + 4989
    terms: List[str] = []
    for m in range(5):
        c = sp.factor_terms(Q.coeff(F[m]))
        if c == 0:
            continue
        c_str = _format_fortran_expr(c)
        if c == 1:
            terms.append(f"F{m}")
        elif c == -1:
            terms.append(f"-F{m}")
        elif isinstance(c, sp.Add):
            terms.append(f"F{m}*({c_str})")
        elif c_str.startswith("-"):
            terms.append(f"-F{m}*{c_str[1:]}")
        else:
            terms.append(f"F{m}*{c_str}")
    rhs = "+".join(terms).replace("+-", "-")
    stmt = f"ANS={rhs}"
    if not raw_vars:
        stmt = _apply_dw_subs(stmt, "fortran")

    out = [f"C     K={K} ({PAIR_LABELS[K]}), L={L} ({PAIR_LABELS[L]})"]
    out.append(f" {M:4d} CONTINUE")
    out.extend(_wrap_fortran77_stmt(stmt))
    return "\n".join(out)


def emit_c_case(K: int, L: int, use_cse: bool = False, raw_vars: bool = False) -> str:
    """Emit C11 expression/block for (K, L) with optional SymPy CSE."""
    Q = build_case(K, L)
    idx = (K - 1) * 10 + (L - 1)  # 0..99
    if use_cse:
        repls, (reduced,) = sp.cse(
            Q, symbols=sp.numbered_symbols("t"), optimizations="basic"
        )
        lines = [f"case {idx}: {{ /* K={K} ({PAIR_LABELS[K]}), L={L} ({PAIR_LABELS[L]}) */"]
        for sym, sub_expr in repls:
            rhs = _format_c_expr(sub_expr)
            if not raw_vars:
                rhs = _apply_dw_subs(rhs, "c")
            lines.append(f"    const double {sym} = {rhs};")
        ans = _format_c_expr(reduced)
        if not raw_vars:
            ans = _apply_dw_subs(ans, "c")
        lines.append(f"    return {ans};")
        lines.append("}")
        return "\n".join(lines)

    terms: List[str] = []
    for m in range(5):
        c = sp.factor_terms(Q.coeff(F[m]))
        if c == 0:
            continue
        c_str = _format_c_expr(c)
        if c == 1:
            terms.append(f"F{m}")
        elif isinstance(c, sp.Add):
            terms.append(f"F{m} * ({c_str})")
        else:
            terms.append(f"F{m} * ({c_str})")
    rhs = " + ".join(terms)
    if not raw_vars:
        rhs = _apply_dw_subs(rhs, "c")
    return (
        f"case {idx}: /* K={K} ({PAIR_LABELS[K]}), L={L} ({PAIR_LABELS[L]}) */\n"
        f"    return {rhs};"
    )


# ---------------------------------------------------------------------------
# Independent numeric reference: Sasaki's general 1D FIAB + GINTA algorithm
# ---------------------------------------------------------------------------
def _pair_axis_polys(kind: int, coeffs: Sequence[float], ket: bool) -> Tuple[List[float], List[float], List[float]]:
    """Return 1D center-derivative polynomials (qx, qy, qz) for pair type 1..10."""
    c0, c1, c2, c3 = coeffs
    sgn = -1.0 if ket else 1.0
    if kind == 1:
        return [1.0], [1.0], [1.0]
    if kind == 2:
        return [c0, sgn * c1], [1.0], [1.0]
    if kind == 3:
        return [1.0], [c0, sgn * c1], [1.0]
    if kind == 4:
        return [1.0], [1.0], [c0, sgn * c1]
    if kind == 5:
        return [c0, sgn * c1, c2], [1.0], [1.0]
    if kind == 6:
        return [c0, sgn * c1], [c2, sgn * c3], [1.0]
    if kind == 7:
        return [c0, sgn * c1], [1.0], [c2, sgn * c3]
    if kind == 8:
        return [1.0], [c0, sgn * c1, c2], [1.0]
    if kind == 9:
        return [1.0], [c0, sgn * c1], [c2, sgn * c3]
    if kind == 10:
        return [1.0], [1.0], [c0, sgn * c1, c2]
    raise ValueError(f"Invalid pair kind {kind}")


def _poly_mul(a: Sequence[float], b: Sequence[float]) -> List[float]:
    out = [0.0] * (len(a) + len(b) - 1)
    for i, ai in enumerate(a):
        for j, bj in enumerate(b):
            out[i + j] += ai * bj
    return out


def _ginta_1d(g: Sequence[float], s_val: float) -> List[float]:
    """Convert 1D derivative polynomial sum_n g[n] (d/ds)^n into H(D_s) = sum_k h[k] D_s^k."""
    N = len(g) - 1
    h = [0.0] * (N + 1)
    for n, gn in enumerate(g):
        for p in range(n // 2 + 1):
            a_np = math.factorial(n) // ((2 ** p) * math.factorial(p) * math.factorial(n - 2 * p))
            k = n - p
            h[k] += gn * a_np * (s_val ** (n - 2 * p))
    return h


def reference_gint_eval(
    K: int,
    L: int,
    d_vals: Sequence[float],
    e_vals: Sequence[float],
    s_vals: Sequence[float],
    f_vals: Sequence[float],
) -> float:
    """Evaluate (K, L) via Sasaki's general H_x * H_y * H_z -> F_m contraction."""
    qx_a, qy_a, qz_a = _pair_axis_polys(K, d_vals, ket=False)
    qx_b, qy_b, qz_b = _pair_axis_polys(L, e_vals, ket=True)
    gx = _poly_mul(qx_a, qx_b)
    gy = _poly_mul(qy_a, qy_b)
    gz = _poly_mul(qz_a, qz_b)
    hx = _ginta_1d(gx, s_vals[0])
    hy = _ginta_1d(gy, s_vals[1])
    hz = _ginta_1d(gz, s_vals[2])
    h = _poly_mul(_poly_mul(hx, hy), hz)
    return sum(h[m] * f_vals[m] for m in range(len(h)))


def verify_all_100(trials: int = 5, seed: int = 2026) -> float:
    """Verify all 100 generated expressions against the general 1D FIAB + GINTA reference."""
    rng = random.Random(seed)
    syms = (D0, D1, D2, D3, E0, E1, E2, E3, SX, SY, SZ, *F)
    max_rel_err = 0.0
    for K in range(1, 11):
        W = build_bra(K)
        for L in range(1, 11):
            Q = build_ket(L, W)
            fn = sp.lambdify(syms, Q, "math")
            for _ in range(trials):
                d_vals = [rng.uniform(-1.5, 1.5) for _ in range(4)]
                e_vals = [rng.uniform(-1.5, 1.5) for _ in range(4)]
                s_vals = [rng.uniform(-1.2, 1.2) for _ in range(3)]
                f_vals = [rng.uniform(0.1, 1.5) for _ in range(5)]
                val_gen = fn(*d_vals, *e_vals, *s_vals, *f_vals)
                val_ref = reference_gint_eval(K, L, d_vals, e_vals, s_vals, f_vals)
                denom = max(1.0, abs(val_ref))
                rel_err = abs(val_gen - val_ref) / denom
                if rel_err > max_rel_err:
                    max_rel_err = rel_err
    return max_rel_err


def print_stats() -> None:
    """Compare raw Boys-collected vs. SymPy-CSE operation counts across all 100 cases."""
    raw_ops = 0
    cse_ops = 0
    worst_raw = (0, 0, 0)
    worst_cse = (0, 0, 0)
    for K in range(1, 11):
        W = build_bra(K)
        for L in range(1, 11):
            Q = build_ket(L, W)
            # Boys-factored form
            factored = sum(F[m] * sp.factor_terms(Q.coeff(F[m])) for m in range(5))
            n_raw = int(sp.count_ops(factored))
            repls, (red,) = sp.cse(Q, optimizations="basic")
            n_cse = sum(int(sp.count_ops(e)) for _, e in repls) + int(sp.count_ops(red))
            raw_ops += n_raw
            cse_ops += n_cse
            if n_raw > worst_raw[0]:
                worst_raw = (n_raw, K, L)
            if n_cse > worst_cse[0]:
                worst_cse = (n_cse, K, L)
    reduction = 100.0 * (1.0 - cse_ops / raw_ops)
    print(f"All 100 (s,p)-pair cases (K=1..10, L=1..10):")
    print(f"  Boys-factored total ops : {raw_ops:6d}  (max {worst_raw[0]} at K={worst_raw[1]} {PAIR_LABELS[worst_raw[1]]}, L={worst_raw[2]} {PAIR_LABELS[worst_raw[2]]})")
    print(f"  SymPy CSE total ops     : {cse_ops:6d}  (max {worst_cse[0]} at K={worst_cse[1]} {PAIR_LABELS[worst_cse[1]]}, L={worst_cse[2]} {PAIR_LABELS[worst_cse[2]]})")
    print(f"  Operation-count savings : {reduction:.1f}%")


def emit_full_file(fmt: str, use_cse: bool, raw_vars: bool) -> str:
    """Generate the complete 100-case Fortran 77 or C11 file."""
    blocks: List[str] = []
    if fmt == "fortran":
        blocks.append("C     Auto-generated by tools/gint_codegen_sp.py (SymGINT)")
        blocks.append("C     Reproduces F. Sasaki's REDUCE 2 (s,p)-pair 100-case generator")
        for K in range(1, 11):
            for L in range(1, 11):
                blocks.append(emit_fortran_case(K, L, raw_vars=raw_vars))
    else:
        blocks.append("/* Auto-generated by tools/gint_codegen_sp.py (SymGINT) */")
        blocks.append("/* 100-case (s,p)-pair primitive 2e contraction: idx = (K-1)*10 + (L-1) */")
        if raw_vars:
            sig = (
                "static inline double gint_sp_contract_raw(\n"
                "    int idx, double D0, double D1, double D2, double D3,\n"
                "    double E0, double E1, double E2, double E3,\n"
                "    double SX, double SY, double SZ,\n"
                "    double F0, double F1, double F2, double F3, double F4)\n{"
            )
        else:
            sig = (
                "static inline double gint_sp_contract(\n"
                "    int idx, const double dw_i[4], const double dw_j[4],\n"
                "    double SX, double SY, double SZ,\n"
                "    double F0, double F1, double F2, double F3, double F4)\n{"
            )
        blocks.append(sig)
        blocks.append("    switch (idx) {")
        for K in range(1, 11):
            for L in range(1, 11):
                case_code = emit_c_case(K, L, use_cse=use_cse, raw_vars=raw_vars)
                blocks.append("\n".join("    " + line for line in case_code.splitlines()))
        blocks.append("    default: return 0.0;")
        blocks.append("    }")
        blocks.append("}")
    return "\n".join(blocks) + "\n"


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description="SymPy counterpart to Sasaki's REDUCE 2 GINT (s,p)-pair code generator."
    )
    parser.add_argument(
        "--format", choices=("fortran", "c"), default="c",
        help="Target output language (default: c).",
    )
    parser.add_argument(
        "--cse", action="store_true",
        help="Apply SymPy common subexpression elimination (C output).",
    )
    parser.add_argument(
        "--raw-vars", action="store_true",
        help="Keep scalar variable names D0..D3, E0..E3 instead of DW(I)/dw_i[] arrays.",
    )
    parser.add_argument(
        "--case", nargs=2, type=int, metavar=("K", "L"),
        help="Emit only a single (K, L) case with 1 <= K, L <= 10.",
    )
    parser.add_argument(
        "--verify", action="store_true",
        help="Numerically verify all 100 cases against Sasaki's general FIAB+GINTA pipeline.",
    )
    parser.add_argument(
        "--stats", action="store_true",
        help="Print arithmetic operation counts (Boys-factored vs. CSE) across all 100 cases.",
    )
    parser.add_argument(
        "-o", "--output", type=str, default=None,
        help="Write generated code to a file instead of stdout.",
    )
    args = parser.parse_args(argv)

    if args.verify:
        max_err = verify_all_100()
        print(f"Verified 100/100 (s,p)-pair cases against general FIAB+GINTA: max_rel_err = {max_err:.3e}")
        if max_err > 1e-13:
            return 1
        if not args.stats and args.case is None and args.output is None:
            return 0

    if args.stats:
        print_stats()
        if args.case is None and args.output is None:
            return 0

    if args.case is not None:
        K, L = args.case
        text = (
            emit_fortran_case(K, L, raw_vars=args.raw_vars)
            if args.format == "fortran"
            else emit_c_case(K, L, use_cse=args.cse, raw_vars=args.raw_vars)
        ) + "\n"
    else:
        text = emit_full_file(args.format, use_cse=args.cse, raw_vars=args.raw_vars)

    if args.output:
        with open(args.output, "w", encoding="utf-8") as fh:
            fh.write(text)
        print(f"Wrote {args.output} ({len(text.splitlines())} lines)")
    else:
        sys.stdout.write(text)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
