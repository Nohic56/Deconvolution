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
    } catch (const std::exception& error) {
        std::cerr << "Error: " << error.what() << '\n';
        return 1;
    }
    return 0;
}
