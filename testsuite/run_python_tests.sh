#!/usr/bin/env bash
# Run every Python test in testsuite/tests with the active interpreter.
# Exit status 0 only if all tests pass. Advisory tests (ADVISORY below) report
# WARN instead of FAIL and do not change the exit status: test_openmp measures
# BLAS thread scaling, which depends on the machine and its load, not on the
# correctness of LinReTraCe.
#
# Usage (from anywhere):
#   testsuite/run_python_tests.sh            # all tests
#   testsuite/run_python_tests.sh units dft  # only tests whose file name contains a pattern
#
# The interpreter is $PYTHON if set, else python3 on PATH, i.e. the one of the
# activated virtual environment. Tests that need BoltzTraP2 skip that part if
# it is not installed.

set -u
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
PY="${PYTHON:-python3}"
cd "$ROOT" || exit 2
export PYTHONPATH="$ROOT${PYTHONPATH:+:$PYTHONPATH}"

echo "interpreter: $("$PY" -c 'import sys; print(sys.executable, sys.version.split()[0])')"
"$PY" - <<'EOF'
import importlib
for name in ('numpy', 'scipy', 'h5py', 'matplotlib', 'ase', 'spglib'):
    try:
        print('  {:11s} {}'.format(name, importlib.import_module(name).__version__))
    except Exception as e:
        print('  {:11s} not importable ({})'.format(name, type(e).__name__))
try:
    from BoltzTraP2.version import PROGRAM_VERSION
    print('  {:11s} {}'.format('BoltzTraP2', PROGRAM_VERSION))
except Exception:
    print('  {:11s} not installed (optional)'.format('BoltzTraP2'))
EOF

ADVISORY=(test_openmp)

failed=()
warned=()
log="$(mktemp)"
for test in testsuite/tests/test_*.py; do
  name="$(basename "$test" .py)"
  if [ "$#" -gt 0 ]; then
    match=0
    for pattern in "$@"; do [[ "$name" == *"$pattern"* ]] && match=1; done
    [ "$match" -eq 1 ] || continue
  fi
  start=$SECONDS
  if "$PY" "$test" >"$log" 2>&1 </dev/null; then
    printf '  PASS  %-30s %4ds\n' "$name" $((SECONDS-start))
  elif [[ " ${ADVISORY[*]} " == *" $name "* ]]; then
    printf '  WARN  %-30s %4ds  (advisory, does not fail the suite)\n' "$name" $((SECONDS-start))
    sed 's/^/        | /' "$log" | grep -v '^        | *$' | tail -40
    warned+=("$name")
  else
    printf '  FAIL  %-30s %4ds\n' "$name" $((SECONDS-start))
    sed 's/^/        | /' "$log" | tail -15
    failed+=("$name")
  fi
done
rm -f "$log"

note=""
[ "${#warned[@]}" -gt 0 ] && note=" (${#warned[@]} warning(s): ${warned[*]})"
if [ "${#failed[@]}" -gt 0 ]; then
  echo "${#failed[@]} test file(s) failed: ${failed[*]}${note}"
  exit 1
fi
echo "All test files passed${note}."
