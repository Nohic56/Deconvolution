#include "Deconvolution.h"

#include <exception>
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
        for (int i = 1; i < argc; ++i) {
            const std::string argument(argv[i]);
            std::size_t parsed = 0;
            const double mz = std::stod(argument, &parsed);
            if (parsed != argument.size()) {
                throw std::invalid_argument("Invalid m/z value: " + argument);
            }
            mz_values.push_back(mz);
        }

        Deconvolution result(mz_values);
    } catch (const std::exception& error) {
        std::cerr << "Error: " << error.what() << '\n';
        return 1;
    }
}