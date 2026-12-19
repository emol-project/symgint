# `SymGINT` (`libsymgint`)

**Formally Verified Molecular Integrals for Linear and High-Symmetry Molecules**

`SymGINT` (installed as `libsymgint.so` / `libsymgint.a`) is a self-contained, zero-dependency molecular integral library implementing **Fukashi Sasaki's (1973) GINT** (Gaussian Integral) formulation, with **machine-checked Lean 4 + Mathlib formal proofs** of its mathematical core (`formal/GintFormal/`, 78 theorems across 8 modules, `0 sorry`, standard Lean axioms only) and exact spatial symmetry reduction for linear molecules and high-symmetry point groups.

### Highlights

1. **Exact Point-Group Symmetry (Linear $C_{\infty v}, D_{\infty h}$ + 35 Finite Groups) & Pluggable Backend**: Real-orthogonal SALC construction, Schur-block 1e/2e integral transformation ($h(a,d)$, $X^\kappa(ab;cd)$), and group-averaged skeleton Fock ($J/K$) assembly powered by verified [LeanFS](https://github.com/emol-project/leanfs) symmetry tables (`tables/*.gsym`). All symmetry integral calls route through `GintSymBackend` (`src/gint_sym_backend.c`), allowing drop-in substitution of alternative backends (e.g., Obara–Saika, DRK/Rys quadrature, or `libcint`).
2. **Formally Verified Mathematical Core (`formal/`)**: 78 theorems in Lean 4 (`v4.36.0`) + Mathlib verifying the Gaussian product theorem, `GLAD` expansion, 1D convolution, `GINTA` radial contraction, Boys function recurrences, 1e/2e Coulomb and contact $\delta(\bm{r}_{12})$ integrals, generalized Model Core Potentials (MCP), and a pure-Sasaki 1D `GINTA` sum-factorization Coulomb J-engine (`gint_mol_jengine` / `gint_ffi_jengine`).
3. **Pure C11, Zero Mutable Core Globals, Arbitrary $L$, Generalized MCP**: Zero mandatory external dependencies beyond `-lm` (optional LAPACK/BLAS via `USE_LAPACK=1`), arbitrary angular momentum $L$, arbitrary MCP radial powers $n_k \ge 0$, and spherical core projectors.
4. **Multi-Language Bindings**: Native **C11**, **Fortran 77** (`gint_*_`), **Fortran 90+** (`gint_mod`), **Python** (`ctypes`), **Ruby** (`fiddle`), and **Julia** (`ccall`), including `jengine` across all six languages.

---

## Quick Start

```bash
# Build static (libsymgint.a) and shared (libsymgint.so) libraries (strict C11, -lm only)
make

# Optional: link system LAPACK/BLAS instead of the built-in C11 Jacobi eigensolver
make USE_LAPACK=1

# Optional: install into PREFIX (default /usr/local)
make install PREFIX=/usr/local

# Run full test suite (C11, 113 symmetry checks, basis/MCP DB, J-engine, F77/F90/Python/Ruby/Julia)
make test
```

## Optional Public Basis Set Tables (Basis Set Exchange / Sapporo)

`tables/basis/` bundles `STO-3G.gbas` (H, C, N, O) and all **24 official Sapporo basis sets** (`Sapporo-{DZP,TZP,QZP}` and `Sapporo-DKH3-{DZP,TZP,QZP}`, with `2012` and `diffuse` variants), sourced from the **MolSSI Basis Set Exchange** (CC0 1.0) and included with the permission of Prof. Takeshi Noro (plus the synthetic unit-test MCP `tables/mcp/DEMO-MCP.gmcp`). See [`tables/basis/LICENSE_BASIS_DATA.md`](tables/basis/LICENSE_BASIS_DATA.md) for data licensing and citations.

To re-fetch or update the official **Sapporo** basis sets directly from the **MolSSI Basis Set Exchange** (CC0 1.0) into `tables/basis/`:

```bash
# Fetch all 24 official Sapporo basis sets politely (1 set per 60 seconds, resumable)
bash tools/fetch_all_sapporo_24.sh

# Or fetch the 12 Sapporo-(DKH3)-nZP-2012 sets directly
make fetch-sapporo
```

To convert any other Basis Set Exchange JSON (schema v0.1) into `.gbas`:

```bash
python3 tools/bse2gbas.py path/to/basis.json tables/basis/MyBasis.gbas --index tables/basis/INDEX
```

---

## Repository Layout

| Path | Description | License |
|------|-------------|---------|
| `include/`, `src/` | C11 core integral, J-engine, MCP, symmetry (`GintSymBackend`), basis DB, and FFI (5 headers + 21 C files) | Apache-2.0 |
| `adapters/emol/` | Optional legacy singleton adapter for EMOL integration (excluded from `libsymgint`) | Apache-2.0 |
| `bindings/` | Fortran 90 (`gint_mod.f90`), Python (`gint.py`), Ruby (`gint.rb`), Julia (`Gint.jl`) | Apache-2.0 |
| `formal/` | Lean 4 (`v4.36.0`) + Mathlib formalization (`GintFormal`, 78 theorems, 0 `sorry`) | Apache-2.0 |
| `tools/` | `bse2gbas.py`, `fetch_bse_sapporo.py`, `fetch_all_sapporo_24.sh`, `lf2gintsym.py`, `gms_*.py` | Apache-2.0 |
| `tests/` | C11, symmetry, basis/MCP DB, J-engine, Fortran 77/90, Python, Ruby, and Julia tests | Apache-2.0 |
| `tables/*.gsym` | 35 point-group tables converted from [LeanFS](https://github.com/emol-project/leanfs) (`shell-contract 1.46`) | Apache-2.0 (see `NOTICE`) |
| `tables/basis/` | Optional public basis set tables (`STO-3G`, Sapporo via BSE) | CC0 1.0 / BSE terms (separable) |
| `docs/` | Step-by-step formulation, GINT vs. MD comparison, and API Manual (English) | CC BY 4.0 |

---

## Documentation (`docs/`)

- **`docs/gint_formulation.pdf`**: Full textbook-level derivation of Sasaki's GINT formulation.
- **`docs/gint_vs_md.pdf`**: Detailed mathematical and algorithmic comparison of Sasaki GINT (1973) and McMurchie–Davidson (1978).
- **`docs/gint_manual.pdf`**: Standalone API reference and language bindings manual.

## Verifying the Lean 4 Formal Proofs (`formal/`)

```bash
cd formal
lake exe cache get
lake build
```

All 8 proof modules plus `GintFormal/Audit.lean` compile with zero errors, zero warnings, zero `sorry`, and depend exclusively on the three standard Lean axioms `[propext, Classical.choice, Quot.sound]`.

## Licensing

See [`LICENSE`](LICENSE), [`NOTICE`](NOTICE), and [`tables/basis/LICENSE_BASIS_DATA.md`](tables/basis/LICENSE_BASIS_DATA.md).
- Source code, bindings, tools, tests, Lean 4 proofs: **Apache-2.0**
- Symmetry tables (`tables/*.gsym`): **Apache-2.0** (from LeanFS)
- Optional basis data (`tables/basis/*.gbas`): **CC0 1.0 / Basis Set Exchange terms** (separable; not required to use `SymGINT`)
- Documentation (`docs/`): **CC BY 4.0**

## Authors

- **Hiroaki Honda** — ORCID: [0009-0004-7674-5540](https://orcid.org/0009-0004-7674-5540)
- **Takeshi Noro** — ORCID: [0009-0005-5486-0350](https://orcid.org/0009-0005-5486-0350)
