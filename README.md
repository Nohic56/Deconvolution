# Protein charge-state deconvolution

A small C++ tool for assigning consecutive positive charge states and estimating
protein neutral mass from selected electrospray ionization mass spectrometry
(ESI-MS) peaks. The search follows the approach described by Winkler (2010).

## Build and run

With a C++11 compiler and CMake installed, run from the repository root:

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build
./build/Deconvolution 1091.7 1182.5 1290.0 1418.8 1576.3 1773.3
```

Alternatively, compile directly with GCC:

```bash
g++ -std=c++11 -O3 Main_Deconvolution.cpp Deconvolution.cpp -o Deconvolution
./Deconvolution 1091.7 1182.5 1290.0 1418.8 1576.3 1773.3
```

The commands above target Linux or Windows through WSL. The source uses the
C++ standard library and has no third-party runtime dependencies.

## Example output

```text
Neutral mass (Da): 14178.289
Mass SD (Da): 0.568

m/z     Charge  Neutral mass (Da)
1773.300        8       14178.341
1576.300        9       14177.633
1418.800        10      14177.926
1290.000        11      14178.919
1182.500        12      14177.911
1091.700        13      14179.004
```

Table columns are tab-separated. The reported SD is the sample standard
deviation across the assigned peak mass estimates, in Da.

## Method

1. Sort the supplied m/z values in descending order.
2. Try each starting charge from 1 to 49. Assign consecutive charges to the
   sorted peaks and calculate each neutral mass estimate using
   `mass = charge * (mz - mass_offset)`.
3. Select the assignment minimizing the sum of squared deviations from the
   candidate mean. Every candidate has the same number of peaks, so this
   selects the same minimum as the sample standard deviation.
4. Return the winning assignment, mean neutral mass and sample SD.

The starting-charge limit applies to the first peak. Charges assigned to later
peaks may exceed 49. Exact score ties retain the lower starting charge.

For reproducibility with the original prototype, `mass_offset` retains its
original expression, `1.00794 - 0.0005485799`. This historical approximation
should be reviewed before using the tool for high-accuracy mass estimation.

## Input assumptions and interpretation

Supply at least two finite, positive m/z values from one molecular species
with consecutive charge states. Input order is arbitrary.

Peak picking, isotope correction, missing charge states and overlapping
species require additional processing. The current tool reports the best
assignment within its model. The spread summarizes agreement across peak
estimates and provides no calibrated confidence or uncertainty interval.
The implementation remains a research prototype with example-based checks.

## Reuse from C++

`Deconvolution.h` declares `deconvolve()`, which accepts a vector of m/z values
and returns a `DeconvolutionResult`. The result contains the mean mass,
sample SD and a vector of `PeakAssignment` records in descending m/z order.
The function validates its input and leaves the caller's vector intact.

`Main_Deconvolution.cpp` handles command-line parsing, errors and printing.
For repeated calculations, call `deconvolve()` directly within one process.
Sorting costs O(n log n) and charge search costs O(49n), with O(n) working
memory for n peaks. Throughput has not been benchmarked.

## Smoke test

With GCC, Bash and awk installed:

```bash
bash test.sh
```

The script checks the original six-peak example, a synthetic 6,000 Da example,
charge assignments, and rejection of malformed, non-finite, non-positive
and incomplete inputs. It compiles into a temporary directory.

## Reference

Winkler, R. (2010). *ESIprot: a universal tool for charge state determination
and molecular weight calculation of proteins from electrospray ionization
mass spectrometry data*. Rapid Communications in Mass Spectrometry, 24,
285–294. <https://doi.org/10.1002/rcm.4384>

## Relative isotope consistency check

After deconvolution, `check_isotope_consistency(result, mass_tolerance_da)`
compares the individual neutral mass estimates. Its default tolerance is
**0.02 Da in neutral-mass space**, chosen as an adjustable example setting.
Adapt it to the measurement precision of your input. It is not a tolerance
in m/z or ppm.

The check sorts the masses and finds the largest group whose full mass span
fits within the tolerance. The group must contain more than half the peaks
and at least two peaks. Equal-size competing groups, including overlapping
windows, remain ambiguous. The reference is the mean of the selected group.
Each input peak is then compared with that reference. Differences near
integer multiples of **1.003355 Da**, up to **three ranks in either direction**,
are labelled as possible relative isotope shifts.

For example, run:

```bash
./build/Deconvolution 1201.0073914201 1001.0073914201 858.1502485629571 751.1328107951
```

The first three masses agree at 6000 Da. The fourth is approximately
6001.003 Da and receives `Possible isotope shift: +1`. The original all-peak
mean remains approximately 6000.251 Da. The check reports a separate reference
mass of 6000 Da and preserves the original deconvolution output.

Available annotations are `Consistent with reference`,
`Possible isotope shift: +1` (or another signed rank), and
`Unexplained mass difference`. If the reference is ambiguous, no per-peak
isotope annotation is assigned.

To change the tolerance from C++:

```cpp
const IsotopeConsistencyResult check = check_isotope_consistency(result, 0.05);
```

The command-line program sets its tolerance in the named constant
`isotope_tolerance_da` in `Main_Deconvolution.cpp`. Accepted tolerances are
finite, positive and smaller than half the assumed isotope spacing.

This is a relative check conditional on the assigned charges. It cannot
establish the absolute isotope index or confirm an elemental composition.
It makes no automatic mass or charge corrections. The full-precision
calculation precedes display rounding. Reference detection uses simple
loops with O(n squared) worst-case work, intended for small peak lists.

`test_isotope_consistency.cpp` exercises shifted peaks, unexplained offsets,
ambiguous groups and tolerance validation. `bash test.sh` runs these checks
along with the existing smoke tests and a command-line example.
