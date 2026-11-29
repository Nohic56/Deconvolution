#include "Deconvolution.h"

#include <cmath>
#include <iostream>
#include <limits>
#include <stdexcept>

namespace {
void require(bool condition, const char* message)
{
    if (!condition) {
        throw std::runtime_error(message);
    }
}

DeconvolutionResult make_result(const std::vector<double>& masses)
{
    DeconvolutionResult result{};
    for (double mass : masses) {
        result.peaks.push_back({0.0, 1, mass});
    }
    return result;
}
}

int main()
{
    try {
        const DeconvolutionResult original =
            make_result({6000.002, 5999.998, 6000.001, 6001.005});
        const IsotopeConsistencyResult shifted = check_isotope_consistency(original);
        require(shifted.has_reference && shifted.reference_peak_count == 3,
                "Expected a three-peak reference group.");
        require(shifted.peaks[3].explained && shifted.peaks[3].isotope_shift == 1,
                "Expected a possible +1 isotope shift.");
        require(original.peaks[3].neutral_mass_da == 6001.005,
                "The check changed an input mass.");

        const IsotopeConsistencyResult negative = check_isotope_consistency(
            make_result({6000, 6000.001, 5999.999, 5998.996645}));
        require(negative.peaks[3].explained && negative.peaks[3].isotope_shift == -1,
                "Expected a possible -1 isotope shift.");
        const IsotopeConsistencyResult two = check_isotope_consistency(
            make_result({6000, 6000.001, 5999.999, 6002.006710}));
        require(two.peaks[3].explained && two.peaks[3].isotope_shift == 2,
                "Expected a possible +2 isotope shift.");

        for (double outlier : {6000.3, 6004.013420}) {
            const IsotopeConsistencyResult unexplained = check_isotope_consistency(
                make_result({6000, 6000.001, 5999.999, outlier}));
            require(!unexplained.peaks[3].explained,
                    "An unsupported difference was labelled as an isotope shift.");
        }
        require(!check_isotope_consistency(
                    make_result({6000, 6000.001, 6001.003, 6001.004})).has_reference,
                "A two-versus-two split must remain ambiguous.");
        require(!check_isotope_consistency(
                    make_result({6000, 6000.015, 6000.030})).has_reference,
                "Competing overlapping groups must remain ambiguous.");
        require(!check_isotope_consistency(make_result({})).has_reference,
                "An empty result cannot supply a reference.");
        require(!check_isotope_consistency(make_result({6000})).has_reference,
                "A single peak cannot supply a reference.");
        const DeconvolutionResult noisy = make_result({6000, 6000.03, 5999.97, 6001.003});
        require(!check_isotope_consistency(noisy).has_reference &&
                    check_isotope_consistency(noisy, 0.08).has_reference,
                "Changing the tolerance should change reference eligibility.");

        for (double tolerance : {0.0, -0.01, 0.6,
                                 std::numeric_limits<double>::quiet_NaN()}) {
            bool rejected = false;
            try {
                check_isotope_consistency(original, tolerance);
            } catch (const std::invalid_argument&) {
                rejected = true;
            }
            require(rejected, "An invalid tolerance was accepted.");
        }
        std::cout << "Isotope consistency tests passed.\n";
    } catch (const std::exception& error) {
        std::cerr << "Test failed: " << error.what() << '\n';
        return 1;
    }
}
