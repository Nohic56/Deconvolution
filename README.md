# Protein charge-state deconvolution

An early C++ prototype for estimating protein charge states and neutral
molecular mass from a series of electrospray ionization mass spectrometry
(ESI-MS) peaks.

The approach is adapted from the ESIprot method described by Winkler (2010).

## Method

The program sorts the supplied m/z values and evaluates candidate assignments
of consecutive charge states. For each assignment, it calculates a neutral
mass from each peak and measures the agreement between these estimates.

The assignment giving the lowest standard deviation is selected. The program
reports the assigned charge states, individual mass estimates, mean mass
and standard deviation.

## Current status

This repository contains a research prototype with a hardcoded example.
It is not a complete spectrum-processing pipeline.

Current limitations:

- Input m/z values are defined directly in `Deconvolution.cpp`.
- There is no command-line interface or input-file parser.
- The method assumes that the supplied peaks represent consecutive charge
  states of the same molecular species.
- Isotope correction is not implemented.
- Automated tests and systematic validation are not yet included.

## Build and run

The current source contains Unix-specific headers. These instructions target
Linux or Windows through WSL with GCC and CMake installed.

### Using CMake

From the repository root:

```bash
cmake -S . -B build
cmake --build build
./build/Deconvolution
```

### Using GCC directly

```bash
g++ -std=gnu++11 Main_Deconvolution.cpp Deconvolution.cpp -o Deconvolution
./Deconvolution
```

## Included example

The example uses the following m/z values:

```text
1091.7, 1182.5, 1290.0, 1418.8, 1576.3, 1773.3
```

Running the current implementation assigns charge states from 8 to 13
and returns approximately:

```text
Mean neutral mass: 14178.29 Da
Standard deviation across mass estimates: 0.568 Da
```

This example demonstrates the program's current behaviour; it does not
constitute independent validation of its accuracy.

## Source files

- `Main_Deconvolution.cpp`: program entry point.
- `Deconvolution.h`: class and data-structure declarations.
- `Deconvolution.cpp`: charge-state search and mass calculations.
- `CMakeLists.txt`: build configuration.
- `Deconvolution_Config.h.in`: configuration-header template.

## Reference

Winkler, R. (2010).
ESIprot: a universal tool for charge state determination and molecular
weight calculation of proteins from electrospray ionization mass
spectrometry data.
*Rapid Communications in Mass Spectrometry*, 24, 285–294.
https://doi.org/10.1002/rcm.4384