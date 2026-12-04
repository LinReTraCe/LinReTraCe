#!/usr/bin/env bash
# Run every test group of LinReTraCe and print a summary.
#
# Groups (in this order):
#   validate   compiler precision and HDF5 library    (make validate; needs make_include)
#   python     Python test suite                       (testsuite/run_python_tests.sh)
#   kernel     Fortran kernel consistency checks       (testsuite/kernel/kernel_consistency.py)
#   si         end-to-end silicon test                 (testsuite/tests/run_si_test.sh)
#
# Usage (from anywhere):
#   testsuite/run_all_tests.sh              # all groups
#   testsuite/run_all_tests.sh kernel si    # selected groups
#
# Environment:
#   PYTHON   interpreter (default: python3 on PATH)
#   BIN      kernel binary (default: bin/linretrace)
#   MPIBIN   MPI build of the kernel; with MPIRUN enables the MPI consistency check
#   MPIRUN   MPI launcher, e.g. "mpirun -np 3"
#   WORK     scratch folder of the kernel checks (default: /tmp/lrtc_kernel_consistency)
#
# A group that lacks a prerequisite (BoltzTraP2, Si data, kernel binary) is
# reported as SKIP. Exit status 0 only if no group failed.

set -u
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$ROOT" || exit 2
export PYTHON="${PYTHON:-python3}"
export BIN="${BIN:-bin/linretrace}"
WORK="${WORK:-/tmp/lrtc_kernel_consistency}"

GROUPS_ALL=(validate python kernel si)
if [ "$#" -gt 0 ]; then SELECTED=("$@"); else SELECTED=("${GROUPS_ALL[@]}"); fi

run_validate() {
  [ -f make_include ] || { echo "SKIP  validate: no make_include"; return 77; }
  make -s validate
}

run_python() {
  bash testsuite/run_python_tests.sh
}

run_kernel() {
  [ -x "$BIN" ] || { echo "SKIP  kernel: $BIN not found (make linretrace)"; return 77; }
  local mpi=()
  if [ -n "${MPIBIN:-}" ] && [ -n "${MPIRUN:-}" ]; then
    mpi=(--mpi-binary "$MPIBIN" --mpirun "$MPIRUN")
  fi
  "$PYTHON" testsuite/kernel/kernel_consistency.py --binary "$BIN" --work "$WORK" "${mpi[@]}"
}

run_si() {
  bash testsuite/tests/run_si_test.sh
}

declare -A STATUS
for g in "${SELECTED[@]}"; do
  case " ${GROUPS_ALL[*]} " in
    *" $g "*) ;;
    *) echo "unknown test group: $g (available: ${GROUPS_ALL[*]})"; exit 2 ;;
  esac
  echo
  echo "=============================== $g"
  start=$SECONDS
  "run_$g"
  rc=$?
  case $rc in
    0)  STATUS[$g]="PASS" ;;
    77) STATUS[$g]="SKIP" ;;
    *)  STATUS[$g]="FAIL" ;;
  esac
  STATUS[$g]+=" ($((SECONDS-start)) s)"
done

echo
echo "=============================== summary"
nfail=0
for g in "${SELECTED[@]}"; do
  printf '  %-10s %s\n' "$g" "${STATUS[$g]}"
  [[ "${STATUS[$g]}" == FAIL* ]] && nfail=$((nfail+1))
done
exit $(( nfail > 0 ))
