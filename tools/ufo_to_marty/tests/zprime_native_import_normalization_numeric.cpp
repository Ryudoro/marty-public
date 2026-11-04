#include "ufo_zprime_native_import_normalization.h"

#include <algorithm>
#include <cmath>
#include <cctype>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string>
#include <string_view>

namespace {

using namespace ufo_zprime_native_import_normalization;

constexpr double kParentMass = 1000.0;
constexpr double kMuonMass = 0.105658;
constexpr double kLeftCoupling = 0.2;
constexpr double kRightCoupling = 0.1;
constexpr double kTolerance = 1.0e-9;

std::string normalizedName(std::string_view name)
{
    std::string result;
    result.reserve(name.size());
    for (unsigned char character : name) {
        if (std::isalnum(character))
            result.push_back(static_cast<char>(std::tolower(character)));
    }
    return result;
}

void initializeToZero(param_t &parameters)
{
    for (auto const &[name, parameter] : parameters.realParams) {
        (void)name;
        *parameter = 0.0;
    }
    for (auto const &[name, parameter] : parameters.complexParams) {
        (void)name;
        *parameter = complex_t{0.0, 0.0};
    }
}

void initializePhysicalPoint(param_t &parameters)
{
    initializeToZero(parameters);

    for (auto const &[name, parameter] : parameters.realParams) {
        const std::string normalized = normalizedName(name);

        if (normalized == "mzp" || normalized == "mzpnative")
            *parameter = kParentMass;
        else if (normalized == "mmu" || normalized == "mmunative")
            *parameter = kMuonMass;
        else if (normalized == "gl" || normalized == "glnative")
            *parameter = kLeftCoupling;
        else if (normalized == "gr" || normalized == "grnative")
            *parameter = kRightCoupling;
    }
}

void printParameters(param_t const &parameters)
{
    std::cout << "[synthetic Zp normalization] generated real parameters:";
    for (auto const &[name, parameter] : parameters.realParams) {
        (void)parameter;
        std::cout << ' ' << name;
    }
    std::cout << '\n';
}

double integratedTwoBodyWidth(
    std::string const &function,
    param_t &parameters)
{
    Kinematics kinematics(
        kParentMass,
        {kMuonMass, kMuonMass},
        &parameters);
    Integrator integrator(function, kinematics);
    integrator.integrate();

    if (integrator.get_integral_error() != 0.0) {
        throw std::runtime_error(
            function + ": a 1->2 integral unexpectedly has nonzero error");
    }
    return integrator.get_integral_value();
}

double relativeError(double lhs, double rhs)
{
    const double scale = std::max({1.0e-30, std::abs(lhs), std::abs(rhs)});
    return std::abs(lhs - rhs) / scale;
}

} // namespace

int main(int argc, char **argv)
{
    try {
        const bool assertEquivalent
            = argc == 2 && std::string(argv[1]) == "--assert-equivalent";
        if (argc > 2 || (argc == 2 && !assertEquivalent)) {
            std::cerr << "Usage: " << argv[0]
                      << " [--assert-equivalent]\n";
            return 2;
        }

        param_t parameters;
        initializePhysicalPoint(parameters);
        printParameters(parameters);

        const double nativeWidth = integratedTwoBodyWidth(
            "native_zp_mumu_M2",
            parameters);
        const double importedWidth = integratedTwoBodyWidth(
            "imported_zp_mumu_M2",
            parameters);

        if (!std::isfinite(nativeWidth)
            || !std::isfinite(importedWidth)
            || nativeWidth <= 0.0) {
            std::cerr
                << "[synthetic Zp normalization] ERROR: non-finite or zero "
                   "numerical width\n";
            return 1;
        }

        const double widthRatio = importedWidth / nativeWidth;
        const double amplitudeRatio
            = widthRatio >= 0.0 ? std::sqrt(widthRatio) : NAN;
        const double relative = relativeError(importedWidth, nativeWidth);
        const bool equivalent = relative < kTolerance;

        std::cout << std::setprecision(17)
                  << "[synthetic Zp normalization] native width="
                  << nativeWidth << '\n'
                  << "[synthetic Zp normalization] imported width="
                  << importedWidth << '\n'
                  << "[synthetic Zp normalization] imported/native width="
                  << widthRatio << '\n'
                  << "[synthetic Zp normalization] imported/native amplitude="
                  << amplitudeRatio << '\n'
                  << "[synthetic Zp normalization] relative difference="
                  << relative << '\n'
                  << "[synthetic Zp normalization] RESULT: "
                  << (equivalent ? "EQUIVALENT" : "MISMATCH") << '\n';

        return assertEquivalent && !equivalent ? 1 : 0;
    }
    catch (std::exception const &error) {
        std::cerr << "[synthetic Zp normalization] ERROR: "
                  << error.what() << '\n';
        return 1;
    }
}
