#include "Deconvolution.h"

#include <exception>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

int main(int argc, char* argv[])
{
    if (argc < 3) {
        std::cerr << "Usage: " << argv[0] << " <mz1> <mz2> [mz3 ...]\n";
        return 1;
    }

    try {
        std::vector<double> mz_values;
        mz_values.reserve(argc - 1);
        for (int i = 1; i < argc; ++i) {
            const std::string argument(argv[i]);
            std::size_t parsed = 0;
            const double mz = std::stod(argument, &parsed);
            if (parsed != argument.size()) {
                throw std::invalid_argument("Invalid m/z value: " + argument);
            }
            mz_values.push_back(mz);
        }

        const DeconvolutionResult result = deconvolve(mz_values);
        std::cout << std::fixed << std::setprecision(3)
                  << "Neutral mass (Da): " << result.mean_mass_da << '\n'
                  << "Mass SD (Da): " << result.mass_sd_da << "\n\n"
                  << "m/z\tCharge\tNeutral mass (Da)\n";
        for (const PeakAssignment& peak : result.peaks) {
            std::cout << peak.mz << '\t' << peak.charge << '\t'
                      << peak.neutral_mass_da << '\n';
        }

        constexpr double isotope_tolerance_da = 0.02;
        const IsotopeConsistencyResult check =
            check_isotope_consistency(result, isotope_tolerance_da);
        std::cout << "\nIsotope consistency check (tolerance: "
                  << isotope_tolerance_da << " Da)\n";
        if (!check.has_reference) {
            std::cout << "No unique majority reference group. Isotope shifts are ambiguous.\n";
        } else {
            std::cout << "Reference mass (Da): " << check.reference_mass_da
                      << " (" << check.reference_peak_count << "/"
                      << result.peaks.size() << " peaks)\n"
                      << "m/z\tCharge\tDifference (Da)\tAnnotation\n";
            for (std::size_t i = 0; i < result.peaks.size(); ++i) {
                const IsotopeAnnotation& annotation = check.peaks[i];
                std::cout << result.peaks[i].mz << '\t' << result.peaks[i].charge
                          << '\t' << annotation.mass_difference_da << '\t';
                if (!annotation.explained) {
                    std::cout << "Unexplained mass difference";
                } else if (annotation.isotope_shift == 0) {
                    std::cout << "Consistent with reference";
                } else {
                    std::cout << "Possible isotope shift: "
                              << (annotation.isotope_shift > 0 ? "+" : "")
                              << annotation.isotope_shift;
                }
                std::cout << '\n';
            }
        }
    } catch (const std::exception& error) {
        std::cerr << "Error: " << error.what() << '\n';
        return 1;
    }
    return 0;
}
