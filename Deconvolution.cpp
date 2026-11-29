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

IsotopeConsistencyResult check_isotope_consistency(
    const DeconvolutionResult& result, double mass_tolerance_da)
{
    // Approximate isotope spacing for this relative consistency check.
    constexpr double isotope_spacing_da = 1.003355;
    constexpr int max_isotope_shift = 3;
    if (!std::isfinite(mass_tolerance_da) || mass_tolerance_da <= 0.0 ||
        mass_tolerance_da >= isotope_spacing_da / 2.0) {
        throw std::invalid_argument(
            "Mass tolerance must be finite, positive and below half the isotope spacing.");
    }

    std::vector<double> masses;
    masses.reserve(result.peaks.size());
    for (const PeakAssignment& peak : result.peaks) {
        if (!std::isfinite(peak.neutral_mass_da)) {
            throw std::invalid_argument("Neutral masses must be finite.");
        }
        masses.push_back(peak.neutral_mass_da);
    }
    std::sort(masses.begin(), masses.end());

    // A reference group must fit entirely inside one tolerance-wide window.
    // Equal-size competing windows are treated conservatively as ambiguous.
    std::size_t best_begin = 0;
    std::size_t best_count = 0;
    bool ambiguous = false;
    for (std::size_t begin = 0; begin < masses.size(); ++begin) {
        std::size_t end = begin;
        while (end < masses.size() &&
               masses[end] - masses[begin] <= mass_tolerance_da) {
            ++end;
        }
        const std::size_t count = end - begin;
        if (count > best_count) {
            best_count = count;
            best_begin = begin;
            ambiguous = false;
        } else if (count == best_count) {
            ambiguous = true;
        }
    }

    IsotopeConsistencyResult check{};
    if (ambiguous || best_count < 2 || best_count <= masses.size() / 2) {
        return check;
    }

    check.has_reference = true;
    check.reference_peak_count = best_count;
    double sum_offsets = 0.0;
    for (std::size_t i = best_begin; i < best_begin + best_count; ++i) {
        sum_offsets += masses[i] - masses[best_begin];
    }
    check.reference_mass_da = masses[best_begin] + sum_offsets / best_count;

    check.peaks.reserve(result.peaks.size());
    for (const PeakAssignment& peak : result.peaks) {
        const double difference = peak.neutral_mass_da - check.reference_mass_da;
        const double nearest_shift = std::round(difference / isotope_spacing_da);
        IsotopeAnnotation annotation{difference, 0, false};
        if (std::abs(nearest_shift) <= max_isotope_shift &&
            std::abs(difference - nearest_shift * isotope_spacing_da) <=
                mass_tolerance_da) {
            annotation.isotope_shift = static_cast<int>(nearest_shift);
            annotation.explained = true;
        }
        check.peaks.push_back(annotation);
    }
    return check;
}
