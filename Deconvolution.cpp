#include "Deconvolution.h"

#include <algorithm>
#include <cmath>
#include <functional>
#include <limits>
#include <stdexcept>

DeconvolutionResult deconvolve(const std::vector<double>& mz_values)
{
    if (mz_values.size() < 2) {
        throw std::invalid_argument("Provide at least two m/z values.");
    }
    for (double mz : mz_values) {
        if (!std::isfinite(mz) || mz <= 0.0) {
            throw std::invalid_argument("Each m/z value must be finite and positive.");
        }
    }

    // Retain the original prototype's mass offset for reproducibility.
    constexpr double mass_offset = 1.00794 - 0.0005485799;
    // This bounds the first charge. Later peaks may receive charges above 49.
    constexpr int max_starting_charge = 49;
    if (mz_values.size() - 1 > static_cast<std::size_t>(
            std::numeric_limits<int>::max() - max_starting_charge)) {
        throw std::invalid_argument("Too many peaks for integer charge assignment.");
    }

    // For a common neutral mass, higher m/z corresponds to lower charge.
    std::vector<double> sorted_mz(mz_values);
    std::sort(sorted_mz.begin(), sorted_mz.end(), std::greater<double>());

    const std::size_t peak_count = sorted_mz.size();
    std::vector<double> candidate_masses(peak_count);
    double best_squared_deviation = std::numeric_limits<double>::infinity();
    double best_mean = 0.0;
    int best_start = 0;

    for (int start = 1; start <= max_starting_charge; ++start) {
        double sum = 0.0;
        for (std::size_t i = 0; i < peak_count; ++i) {
            const int charge = start + static_cast<int>(i);
            candidate_masses[i] = (sorted_mz[i] - mass_offset) * charge;
            sum += candidate_masses[i];
        }

        const double mean = sum / peak_count;
        double squared_deviation = 0.0;
        for (double mass : candidate_masses) {
            const double residual = mass - mean;
            squared_deviation += residual * residual;
        }

        // With a fixed sample size, minimizing squared deviation also minimizes
        // sample SD. Compute the square root only for the winning assignment.
        // A strict comparison retains the lower starting charge for exact ties.
        if (squared_deviation < best_squared_deviation) {
            best_squared_deviation = squared_deviation;
            best_mean = mean;
            best_start = start;
        }
    }

    if (best_start == 0) {
        throw std::overflow_error("Could not calculate a finite mass score.");
    }

    DeconvolutionResult result{};
    result.mean_mass_da = best_mean;
    result.mass_sd_da = std::sqrt(best_squared_deviation / (peak_count - 1));
    result.peaks.reserve(peak_count);
    for (std::size_t i = 0; i < peak_count; ++i) {
        const int charge = best_start + static_cast<int>(i);
        result.peaks.push_back({sorted_mz[i], charge,
                                (sorted_mz[i] - mass_offset) * charge});
    }
    return result;
}
