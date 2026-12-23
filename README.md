# `SymGINT` (`libsymgint`)

**Formally Verified Molecular Integrals for Linear and High-Symmetry Molecules**

`SymGINT` (installed as `libsymgint.so` / `libsymgint.a`) is a self-contained, zero-dependency molecular integral library based on **Fukashi Sasaki's GINT** (Gaussian Integral) formulation, together with **machine-checked Lean 4 + Mathlib formal proofs** of its mathematical core (`formal/GintFormal/`, **104 theorems across 9 modules**, `0 sorry`, standard Lean axioms only), a **unified four-component relativistic (RKB) molecular integral engine** (`include/gint_r4c.h` and `include/gint_rel.h`: finite Gaussian nucleus, $`W`$, $`(SS|LL)`$, $`(SS|SS)`$, Gaunt, Breit gauge, 5-component unified Coulomb J-engine, point-group skeleton Coulomb/Gaunt/Breit K, and magnetic/electric properties), and exact spatial symmetry reduction for linear molecules and high-symmetry point groups.

### Highlights

1. **Exact Point-Group Symmetry (Linear $`C_{\infty v}, D_{\infty h}`$ + 35 Finite Groups) & Pluggable Backend**: Real-orthogonal SALC construction, Schur-block 1e/2e integral transformation ($`h(a,d)`$, $`X^\kappa(ab;cd)`$), and group-averaged skeleton Fock ($`J/K`$) assembly powered by verified [LeanFS](https://github.com/emol-project/leanfs) symmetry tables (`tables/*.gsym`). All symmetry integral calls route through `GintSymBackend` (`src/gint_sym_backend.c`), allowing drop-in substitution of alternative backends (e.g., Obara–Saika, DRK/Rys quadrature, or `libcint`).
2. **Formally Verified Mathematical Core (`formal/`)**: **104 theorems** in Lean 4 (`v4.36.0`) + Mathlib verifying the Gaussian product theorem, `GLAD` expansion, 1D convolution, `GINTA` radial contraction, Boys function recurrences, 1e/2e Coulomb and contact $`\delta(\mathbf{r}_{12})`$ integrals, generalized Model Core Potentials (MCP), pure-Sasaki 1D `GINTA` sum-factorization Coulomb J-engine, and relativistic four-component identities (finite nucleus, Breit $`r_{12}`$ kernel, stable derivative identities `D10`/`D11`, Pauli/quaternion spin-trace algebra, RKB metric reduction, unified Hermite kernel, and 5-component unified J-engine in `GintFormal/Relativistic.lean`).
3. **Unified Four-Component / RKB Relativistic Engine (`include/gint_r4c.h`, `include/gint_rel.h`)**: Pure-C11 real spatial & quaternion integrals for Dirac–Coulomb, Dirac–Coulomb–Gaunt, Dirac–Coulomb–Breit, X2C, and Breit–Pauli Hamiltonians — featuring numerically stable smaller-exponent pair expansion (`gint_rpair.c`), single unified Coulomb/$`r_{12}`$ Hermite kernel (`gint_rkernel.c`, `gint_rint.c`), 5-component unified Coulomb J-engine + point-group skeleton Coulomb/Gaunt/Breit K + axial/polar group averaging + orbit-representative visitor `gint_sym_r2e_visit` (`gint_sym_rjk.c`), verified up to $`(hh|hh)`$ ($`l=5`$) and full 4c Dirac–Coulomb/Gaunt/Breit SCF against PySCF/`libcint`.
4. **Pure C11, Zero Mutable Core Globals, Arbitrary $`L`$, Generalized MCP**: Zero mandatory external dependencies beyond `-lm` (optional LAPACK/BLAS via `USE_LAPACK=1`), arbitrary angular momentum $`L`$, arbitrary MCP radial powers $`n_k \ge 0`$, and spherical core projectors.
5. **Multi-Language Bindings**: Native **C11**, **Fortran 77** (`gint_*_`), **Fortran 90+** (`gint_mod`), **Python** (`ctypes`), **Ruby** (`fiddle`), and **Julia** (`ccall`), including `jengine` across all six languages.

### Historical Origin

The core idea of Sasaki's `GINT` formulation dates back to **1973**, as documented in Prof. Emeritus Fukashi Sasaki's original Japanese handwritten note ([`docs/Note_Sasaki_GINT_formulation.pdf`](docs/Note_Sasaki_GINT_formulation.pdf)). The date **`48. 11. 27`** written at the top of the note follows the Japanese *Showa* era calendar (*Showa 1* = 1926, so *Showa 48* = 1973, i.e., **November 27, 1973**). Alongside this dated note, his Japanese handwritten lecture note ([`docs/Note_Sasaki_GINT_lecture_note.pdf`](docs/Note_Sasaki_GINT_lecture_note.pdf)) and English `Program GINT` manual ([`docs/Note_Sasaki_GINT_manual.pdf`](docs/Note_Sasaki_GINT_manual.pdf)) are archived in `docs/` with the author's permission.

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
| `include/`, `src/` | C11 core integral, J-engine, MCP, unified 4c relativistic (`gint_r4c.h`, `gint_rel.h`), symmetry (`GintSymBackend`), basis DB, and FFI (7 headers + 27 C files) | Apache-2.0 |
| `adapters/emol/` | Optional legacy singleton adapter for EMOL integration (excluded from `libsymgint`) | Apache-2.0 |
| `bindings/` | Fortran 90 (`gint_mod.f90`), Python (`gint.py`), Ruby (`gint.rb`), Julia (`Gint.jl`) | Apache-2.0 |
| `formal/` | Lean 4 (`v4.36.0`) + Mathlib formalization (`GintFormal`, 104 theorems across 9 modules, 0 `sorry`) | Apache-2.0 |
| `tools/` | `gint_codegen_sp.py`, `bse2gbas.py`, `fetch_bse_sapporo.py`, `fetch_all_sapporo_24.sh`, `lf2gintsym.py`, `gms_*.py` | Apache-2.0 |
| `tests/` | C11, symmetry, basis/MCP DB, J-engine, Fortran 77/90, Python, Ruby, and Julia tests | Apache-2.0 |
| `tables/*.gsym` | 35 point-group tables converted from [LeanFS](https://github.com/emol-project/leanfs) (`shell-contract 1.46`) | Apache-2.0 (see `NOTICE`) |
| `tables/basis/` | Optional public basis set tables (`STO-3G`, Sapporo via BSE) | CC0 1.0 / BSE terms (separable) |
| `docs/` | Formulation, GINT vs. MD comparison, symbolic codegen note, API Manual, and Sasaki's archived notes | CC BY 4.0 |

---

## Documentation (`docs/`)

- **`docs/gint_formulation.pdf`**: Full textbook-level derivation of Sasaki's GINT formulation.
- **`docs/gint_vs_md.pdf`**: Detailed mathematical and algorithmic comparison of Sasaki's GINT and McMurchie–Davidson methods.
- **`docs/gint_manual.pdf`**: Standalone API reference and language bindings manual.
- **`docs/gint_codegen.pdf`**: Analysis of Sasaki's REDUCE 2 symbolic code generator (`Note_Sasaki_GINT_lecture_note.pdf`, p. 9) and documentation of its modern Python/SymPy counterpart [`tools/gint_codegen_sp.py`](tools/gint_codegen_sp.py) (reproducing all 100 $`(s,p)`$-pair Fortran expressions verbatim and generating CSE-optimized C11 code, verified to $`2.5 \times 10^{-15}`$).
- **`docs/gint_relativistic.pdf`**: Formulation, C11 API (`include/gint_rel.h`), Lean 4 proofs (`GintFormal/Relativistic.lean`), and PySCF/`libcint` validation of the four-component relativistic integral extension (P1–P6).
- **`docs/Note_Sasaki_GINT_formulation.pdf`** (1 page): Original Japanese handwritten GINT formulation essence (*"GTO no tame no sekibun puroguramu"*, dated `48. 11. 27` = Showa 48, November 27, 1973) by Prof. Emeritus Fukashi Sasaki, archived with the author's permission for historical and academic reference.
- **`docs/Note_Sasaki_GINT_lecture_note.pdf`** (9 pages): Japanese handwritten lecture note (*"Genshi-Bunshi no Hikeikenteki Keisan"*) by Prof. Emeritus Fukashi Sasaki containing the full step-by-step derivation of `GLAD`, `GINTA`, the $A_{n,p}$ recurrence table, the $H_x H_y H_z$ algorithm, and REDUCE-based Fortran code generation (a third-party textbook excerpt on the right half of p. 5 has been masked; archived with the author's permission).
- **`docs/Note_Sasaki_GINT_manual.pdf`** (9 pages): Original English typewritten `Program GINT` manual and driver flowchart by Prof. Emeritus Fukashi Sasaki (archived with the author's permission).

## Verifying the Lean 4 Formal Proofs (`formal/`)

```bash
cd formal
lake exe cache get
lake build
```

All 9 proof modules plus `GintFormal/Audit.lean` compile with zero errors, zero warnings, zero `sorry`, and depend exclusively on the three standard Lean axioms `[propext, Classical.choice, Quot.sound]`.

## Licensing

See [`LICENSE`](LICENSE), [`NOTICE`](NOTICE), and [`tables/basis/LICENSE_BASIS_DATA.md`](tables/basis/LICENSE_BASIS_DATA.md).
- Source code, bindings, tools, tests, Lean 4 proofs: **Apache-2.0**
- Symmetry tables (`tables/*.gsym`): **Apache-2.0** (from LeanFS)
- Optional basis data (`tables/basis/*.gbas`): **CC0 1.0 / Basis Set Exchange terms** (separable; not required to use `SymGINT`)
- Documentation (`docs/`): **CC BY 4.0**

## Authors

- **Hiroaki Honda** — ORCID: [0009-0004-7674-5540](https://orcid.org/0009-0004-7674-5540)
- **Takeshi Noro** — ORCID: [0009-0005-5486-0350](https://orcid.org/0009-0005-5486-0350)
