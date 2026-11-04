#!/usr/bin/env bash
set -euo pipefail
cd -- "$(dirname -- "$0")"

work_dir=$(mktemp -d)
trap 'rm -rf -- "$work_dir"' EXIT
program="$work_dir/Deconvolution"

g++ -std=c++11 Main_Deconvolution.cpp Deconvolution.cpp -o "$program"

check_mass() {
    local expected=$1 tolerance=$2
    shift 2
    "$program" "$@" | awk -v expected="$expected" -v tolerance="$tolerance" '
        /^Computed Final Mass Mass/ {
            delta = $6 - expected
            if (delta < 0) delta = -delta
            printf "Expected %.2f Da, got %.2f Da\n", expected, $6
            found = 1
        }
        END { if (!found || delta > tolerance) exit 1 }
    '
}

# Original example, passed in a different order to exercise sorting.
check_mass 14178.29 0.02 1576.3 1091.7 1773.3 1290.0 1182.5 1418.8

# Synthetic 6000 Da protein at charge states 5, 6 and 7.
check_mass 6000 0.02 1201.00739 1001.00739 858.15025

if "$program" 1091.7 invalid > /dev/null 2>&1; then
    echo "FAIL: accepted a nonnumeric peak" >&2
    exit 1
fi

echo "Smoke test passed."