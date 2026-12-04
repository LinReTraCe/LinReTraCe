#!/usr/bin/env bash
# End-to-end test on silicon: Wien2k output -> ldft (BoltzTraP2 interpolation)
# -> linretrace -> comparison of conductivity and Seebeck coefficient with
# testsuite/tests/Si_output_comparison.hdf5 (relative tolerance 1e-4).
#
# Usage (from anywhere):  testsuite/tests/run_si_test.sh [--plot]
#   --plot   additionally plot conductivity and Seebeck coefficient with lprint
#
# Exit status: 0 pass, 1 fail, 77 skipped (prerequisite missing).

set -u
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
PY="${PYTHON:-python3}"
BIN="${BIN:-bin/linretrace}"
cd "$ROOT" || exit 1

T=testsuite/tests
for f in "$T/Si" "$T/config.lrtc" "$T/Si_output_comparison.hdf5"; do
  if [ ! -e "$f" ]; then
    echo "SKIP  Si test: $f not found"
    exit 77
  fi
done
if ! "$PY" -c 'import BoltzTraP2' >/dev/null 2>&1; then
  echo "SKIP  Si test: BoltzTraP2 not installed (pip install -e .[interpolation])"
  exit 77
fi
if [ ! -x "$BIN" ]; then
  echo "FAIL  Si test: kernel $BIN not found (make linretrace)"
  exit 1
fi

rm -f "$T/Si_input.hdf5" "$T/Si_output.hdf5" "$T/Si_output.txt"
"$PY" ./ldft "$T/Si" --interp 3 --output "$T/Si_input.hdf5" || { echo "FAIL  Si test: ldft"; exit 1; }
"$BIN" "$T/config.lrtc" || { echo "FAIL  Si test: linretrace"; exit 1; }
bash "$T/comparison.sh"
status=$?

if [ "$#" -gt 0 ] && [ "$1" = "--plot" ]; then
  "$PY" ./lprint -p "$T/Si_output.hdf5" c-intra xx yy zz
  "$PY" ./lprint -p "$T/Si_output.hdf5" s-intra xx yy zz
fi
exit $status
