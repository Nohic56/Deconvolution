#ifndef DECONVOLUTION_H
#define DECONVOLUTION_H

#include <vector>

struct PeakAssignment {
    double mz;
    int charge;
    double neutral_mass_da;
};

struct DeconvolutionResult {
    std::vector<PeakAssignment> peaks;
    double mean_mass_da;
    double mass_sd_da;
};

// Assign consecutive positive charge states to peaks from one molecular species.
// Input order is arbitrary. Results are ordered by descending m/z.
DeconvolutionResult deconvolve(const std::vector<double>& mz_values);

#endif
