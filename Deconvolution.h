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

struct IsotopeAnnotation {
    double mass_difference_da;
    int isotope_shift;
    bool explained;
};

struct IsotopeConsistencyResult {
    bool has_reference;
    double reference_mass_da;
    std::size_t reference_peak_count;
    std::vector<IsotopeAnnotation> peaks;
};

// Find a unique majority group and check relative shifts of up to three ranks.
// The tolerance is an absolute neutral-mass tolerance in Da, not an m/z tolerance.
IsotopeConsistencyResult check_isotope_consistency(
    const DeconvolutionResult& result, double mass_tolerance_da = 0.02);

#endif
