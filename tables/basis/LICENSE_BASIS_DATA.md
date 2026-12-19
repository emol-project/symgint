# Licensing & Provenance of Basis Set Data (`tables/basis/`)

This directory holds optional Gaussian basis set tables (`.gbas`) for `SymGINT`.
These data files are **separable from the `SymGINT` software library** (which is licensed under the Apache License, Version 2.0):

- If you use `SymGINT` **without** the `.gbas` files in this directory (for example, by passing explicit `GintRawShell` arrays or your own basis files), only the Apache-2.0 license of `SymGINT` applies.
- If you use or redistribute the `.gbas` basis set data files in this directory, please follow the data provenance and citation terms below.

## Included / Supported Basis Data

1. **`STO-3G.gbas`** (H, C, N, O)
   - Source: Hehre, Stewart, and Pople, *J. Chem. Phys.* **51**, 2657 (1969), as distributed by the MolSSI Basis Set Exchange (https://www.basissetexchange.org/) under **CC0 1.0 Universal (Public Domain Dedication)**.

2. **`Sapporo-*.gbas`** (24 official Sapporo basis sets, fetched directly from the MolSSI Basis Set Exchange via `tools/fetch_bse_sapporo.py` / `tools/fetch_all_sapporo_24.sh`)
   - Source: MolSSI Basis Set Exchange (https://www.basissetexchange.org/) / official Sapporo Basis Set distribution (https://sapporo.riise.hiroshima-u.ac.jp/ or original Hokkaido University Sapporo Basis Set Library).
   - Redistribution permission: Included with the explicit permission of **Prof. Takeshi Noro**.
   - License & Citation: Basis Set Exchange distributes basis-set parameter files under **CC0 1.0 Universal** (see https://www.basissetexchange.org/ and the BSE Terms of Use). When publishing results obtained with Sapporo basis sets, please cite:
     - T. Noro, M. Sekiya, and T. Koga, *Theor. Chem. Acc.* **131**, 1124 (2012) (`Sapporo-(DKH3)-nZP-2012`, H–Ar & K–Xe)
     - T. Noro, M. Sekiya, and T. Koga, *Theor. Chem. Acc.* **132**, 1363 (2013) (`Sapporo-(DKH3)-nZP-2012`, Cs–Rn)
     - B. P. Pritchard, D. Altarawy, B. Didier, T. D. Gibson, and T. L. Windus, *J. Chem. Inf. Model.* **59**, 4814–4820 (2019) (Basis Set Exchange)
