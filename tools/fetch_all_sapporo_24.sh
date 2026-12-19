#!/usr/bin/env bash
# ============================================================================
# fetch_all_sapporo_24.sh
#   Fetch all 24 official Sapporo basis sets (all available elements per set)
#   directly from the MolSSI Basis Set Exchange (CC0 1.0), one basis set every
#   60 seconds to be polite to the BSE server.
#
# Usage:
#   bash tools/fetch_all_sapporo_24.sh
#   INTERVAL_SEC=60 bash tools/fetch_all_sapporo_24.sh
#   FORCE=1 bash tools/fetch_all_sapporo_24.sh        # re-download existing files
#   CACHE_DIR=bse_json bash tools/fetch_all_sapporo_24.sh  # keep raw BSE JSONs
#
# Resumable: already-downloaded tables/basis/<NAME>.gbas files are skipped
# unless FORCE=1 is set.
# ============================================================================
set -u

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ROOT_DIR="$(cd "${SCRIPT_DIR}/.." && pwd)"
OUT_DIR="${OUT_DIR:-${ROOT_DIR}/tables/basis}"
INTERVAL_SEC="${INTERVAL_SEC:-60}"
FORCE="${FORCE:-0}"
CACHE_DIR="${CACHE_DIR:-}"

BASIS_LIST=(
  "Sapporo-DZP"
  "Sapporo-DZP-2012"
  "Sapporo-DZP-2012-diffuse"
  "Sapporo-DZP-diffuse"
  "Sapporo-QZP"
  "Sapporo-QZP-2012"
  "Sapporo-QZP-2012-diffuse"
  "Sapporo-QZP-diffuse"
  "Sapporo-TZP"
  "Sapporo-TZP-2012"
  "Sapporo-TZP-2012-diffuse"
  "Sapporo-TZP-diffuse"
  "Sapporo-DKH3-DZP"
  "Sapporo-DKH3-DZP-2012"
  "Sapporo-DKH3-DZP-2012-diffuse"
  "Sapporo-DKH3-DZP-diffuse"
  "Sapporo-DKH3-QZP"
  "Sapporo-DKH3-QZP-2012"
  "Sapporo-DKH3-QZP-2012-diffuse"
  "Sapporo-DKH3-QZP-diffuse"
  "Sapporo-DKH3-TZP"
  "Sapporo-DKH3-TZP-2012"
  "Sapporo-DKH3-TZP-2012-diffuse"
  "Sapporo-DKH3-TZP-diffuse"
)

TOTAL="${#BASIS_LIST[@]}"
OK=0
SKIP=0
FAIL=0
FAILED_NAMES=()

mkdir -p "${OUT_DIR}"

echo "========================================================================"
echo " Basis Set Exchange (CC0 1.0) Sapporo Fetcher -- ${TOTAL} basis sets"
echo " Output dir   : ${OUT_DIR}"
echo " Interval     : ${INTERVAL_SEC} sec between requests"
echo " Force reload : ${FORCE}"
if [[ -n "${CACHE_DIR}" ]]; then
  echo " JSON cache   : ${CACHE_DIR}"
fi
echo "========================================================================"

idx=0
for name in "${BASIS_LIST[@]}"; do
  idx=$((idx + 1))
  target="${OUT_DIR}/${name}.gbas"

  if [[ "${FORCE}" != "1" && -s "${target}" ]]; then
    echo "[$(date '+%H:%M:%S')] (${idx}/${TOTAL}) [SKIP] ${name} already exists (${target})"
    SKIP=$((SKIP + 1))
    continue
  fi

  echo "[$(date '+%H:%M:%S')] (${idx}/${TOTAL}) Fetching ${name} (all elements) from basissetexchange.org ..."
  cmd=(python3 "${SCRIPT_DIR}/fetch_bse_sapporo.py" --names "${name}" --out-dir "${OUT_DIR}")
  if [[ -n "${CACHE_DIR}" ]]; then
    cmd+=(--cache-dir "${CACHE_DIR}")
  fi

  if "${cmd[@]}"; then
    OK=$((OK + 1))
  else
    echo "[$(date '+%H:%M:%S')] (${idx}/${TOTAL}) [WARN] Failed: ${name}" >&2
    FAIL=$((FAIL + 1))
    FAILED_NAMES+=("${name}")
  fi

  # Sleep between requests (except after the very last basis set)
  if [[ "${idx}" -lt "${TOTAL}" ]]; then
    echo "[$(date '+%H:%M:%S')] Waiting ${INTERVAL_SEC}s before next request..."
    sleep "${INTERVAL_SEC}"
  fi
done

echo "========================================================================"
echo " Done at $(date '+%Y-%m-%d %H:%M:%S')"
echo "   Downloaded : ${OK}"
echo "   Skipped    : ${SKIP}"
echo "   Failed     : ${FAIL}"
if [[ "${FAIL}" -gt 0 ]]; then
  echo "   Failed list: ${FAILED_NAMES[*]}"
  echo "   Tip: re-run the script to retry only the failed entries."
  exit 1
fi
echo "   Index file : ${OUT_DIR}/INDEX"
echo "========================================================================"
