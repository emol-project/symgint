#!/usr/bin/env python3
"""
fetch_bse_sapporo.py  --  Download official Sapporo basis sets from Basis Set Exchange (BSE)
                          and convert them to libgint_c `.gbas` format.

Provenance & Licensing:
  - Data source : MolSSI Basis Set Exchange REST API (https://www.basissetexchange.org/)
  - Basis sets  : Sapporo-(DKH3)-nZP-2012 series by T. Noro, M. Sekiya, T. Koga et al.
                  (included with permission of Prof. T. Noro; sourced exclusively from
                   Basis Set Exchange / official Sapporo Basis Set distribution, NEVER
                   from GAMESS-US).
  - License     : Basis Set Exchange distributes basis data under CC0 1.0 / BSE terms;
                  please cite the original Sapporo papers and BSE (Pritchard et al. 2019).

Usage:
  python3 tools/fetch_bse_sapporo.py
  python3 tools/fetch_bse_sapporo.py --all-sapporo
  python3 tools/fetch_bse_sapporo.py --names Sapporo-DZP-2012 Sapporo-TZP-2012
  python3 tools/fetch_bse_sapporo.py --out-dir tables/basis --cache-dir /tmp/bse_sapporo_json
"""
import argparse
import json
import os
import sys
import tempfile
import urllib.error
import urllib.parse
import urllib.request

# Import sibling converter bse2gbas.py
SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
if SCRIPT_DIR not in sys.path:
    sys.path.insert(0, SCRIPT_DIR)
import bse2gbas  # noqa: E402

BSE_API_BASE = "https://www.basissetexchange.org/api"
USER_AGENT = "libgint_c-fetch_bse_sapporo/1.0 (+https://www.basissetexchange.org/)"

DEFAULT_SAPPORO_2012 = [
    "Sapporo-DZP-2012",
    "Sapporo-TZP-2012",
    "Sapporo-QZP-2012",
    "Sapporo-DZP-2012-diffuse",
    "Sapporo-TZP-2012-diffuse",
    "Sapporo-QZP-2012-diffuse",
    "Sapporo-DKH3-DZP-2012",
    "Sapporo-DKH3-TZP-2012",
    "Sapporo-DKH3-QZP-2012",
    "Sapporo-DKH3-DZP-2012-diffuse",
    "Sapporo-DKH3-TZP-2012-diffuse",
    "Sapporo-DKH3-QZP-2012-diffuse",
]


def http_get_bytes(url: str, timeout: int = 30) -> bytes:
    req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT, "Accept": "application/json"})
    with urllib.request.urlopen(req, timeout=timeout) as resp:
        return resp.read()


def discover_all_sapporo() -> list:
    raw = http_get_bytes(f"{BSE_API_BASE}/metadata")
    meta = json.loads(raw.decode("utf-8"))
    names = []
    for key, info in sorted(meta.items()):
        disp = info.get("display_name", key)
        if "sapporo" in key.lower() or "sapporo" in disp.lower():
            names.append(disp)
    return names


def fetch_and_convert(names: list, out_dir: str, index_path: str, cache_dir: str | None) -> int:
    os.makedirs(out_dir, exist_ok=True)
    own_tmp = cache_dir is None
    work_dir = tempfile.mkdtemp(prefix="bse_sapporo_") if own_tmp else cache_dir
    os.makedirs(work_dir, exist_ok=True)

    ok = 0
    failed = []
    for name in names:
        slug = urllib.parse.quote(name, safe="")
        url = f"{BSE_API_BASE}/basis/{slug}/format/json"
        json_path = os.path.join(work_dir, f"{name}.json")
        gbas_path = os.path.join(out_dir, f"{name}.gbas")
        try:
            data = http_get_bytes(url)
            # Validate JSON before writing
            parsed = json.loads(data.decode("utf-8"))
            if "elements" not in parsed:
                raise ValueError("Missing 'elements' key in BSE response")
            with open(json_path, "wb") as f:
                f.write(data)
            bse2gbas.convert_bse(
                json_path,
                gbas_path,
                name_override=name,
                spherical_override=1,
                index_path=index_path,
            )
            ok += 1
        except (urllib.error.URLError, urllib.error.HTTPError, ValueError, KeyError) as exc:
            print(f"  [WARN] Failed to fetch {name} from {url}: {exc}", file=sys.stderr)
            failed.append(name)

    if own_tmp:
        for fn in os.listdir(work_dir):
            try:
                os.remove(os.path.join(work_dir, fn))
            except OSError:
                pass
        try:
            os.rmdir(work_dir)
        except OSError:
            pass

    print(f"\nSummary: converted {ok}/{len(names)} Sapporo basis sets into {out_dir}")
    if failed:
        print(f"Failed ({len(failed)}): {', '.join(failed)}", file=sys.stderr)
        return 1
    return 0


def main() -> int:
    ap = argparse.ArgumentParser(
        description="Fetch official Sapporo basis sets from Basis Set Exchange (CC0) into tables/basis/"
    )
    ap.add_argument(
        "--names",
        nargs="+",
        default=None,
        help="Specific BSE basis set names to fetch (default: Sapporo-*-2012 series)",
    )
    ap.add_argument(
        "--all-sapporo",
        action="store_true",
        help="Query BSE /api/metadata and fetch every Sapporo-* basis set available",
    )
    ap.add_argument(
        "--out-dir",
        default=os.path.join(os.path.dirname(SCRIPT_DIR), "tables", "basis"),
        help="Output directory for .gbas files (default: tables/basis)",
    )
    ap.add_argument(
        "--cache-dir",
        default=None,
        help="Optional directory to keep downloaded BSE JSON files",
    )
    args = ap.parse_args()

    if args.names:
        names = args.names
    elif args.all_sapporo:
        print("Querying Basis Set Exchange /api/metadata for all Sapporo basis sets...")
        names = discover_all_sapporo()
        print(f"Found {len(names)} Sapporo basis sets: {', '.join(names)}")
    else:
        names = DEFAULT_SAPPORO_2012

    index_path = os.path.join(args.out_dir, "INDEX")
    return fetch_and_convert(names, args.out_dir, index_path, args.cache_dir)


if __name__ == "__main__":
    sys.exit(main())
