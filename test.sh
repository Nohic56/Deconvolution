#!/usr/bin/env bash
set -euo pipefail
cd -- "$(dirname -- "$0")"

work_dir=$(mktemp -d)
trap 'rm -rf -- "$work_dir"' EXIT
program="$work_dir/Deconvolution"

g++ -std=c++11 -O2 -Wall -Wextra -Wpedantic Main_Deconvolution.cpp Deconvolution.cpp -o "$program"

check_mass() {
    local expected=$1 tolerance=$2
    shift 2
    "$program" "$@" | awk -v expected="$expected" -v tolerance="$tolerance" '
        /^Neutral mass \(Da\):/ {
            delta = $4 - expected
            if (delta < 0) delta = -delta
            printf "Expected %.2f Da, got %.2f Da\n", expected, $4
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

# Verify every charge assignment in the original example.
"$program" 1091.7 1182.5 1290.0 1418.8 1576.3 1773.3 | awk '
    /^m\/z/ { table = 1; next }
    table && NF == 0 { exit }
    table {
        if ($2 != 8 + count) exit 1
        count++
    }
    END { if (count != 6) exit 1 }
'

# Reject non-finite, non-positive and incomplete input.
for value in nan inf 0 -1 1091abc; do
    if "$program" 1091.7 "$value" > /dev/null 2>&1; then
        echo "FAIL: accepted invalid peak $value" >&2
        exit 1
    fi
done
if "$program" 1091.7 > /dev/null 2>&1; then
    echo "FAIL: accepted a single peak" >&2
    exit 1
fi

echo "Smoke test passed."

g++ -std=c++11 -O2 -Wall -Wextra -Wpedantic \
    test_isotope_consistency.cpp Deconvolution.cpp -o "$work_dir/isotope-tests"
"$work_dir/isotope-tests"

# Three peaks at 6000 Da and one peak one isotope rank heavier.
"$program" 1201.0073914201 1001.0073914201 858.1502485629571 751.1328107951 | awk '
    /Possible isotope shift: \+1/ { found = 1 }
    END { if (!found) exit 1 }
'
echo "Isotope CLI test passed."
