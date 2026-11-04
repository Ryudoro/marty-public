#include "ufo_decay_widths.h"

#include <algorithm>
#include <array>
#include <cctype>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <initializer_list>
#include <iostream>
#include <numbers>
#include <stdexcept>
#include <string>
#include <string_view>
#include <vector>

namespace {

using namespace ufo_decay_widths;

constexpr double kTolerance = 2.0e-8;
constexpr double kScalingTolerance = 5.0e-10;
constexpr double kElectronMass = 0.000510999;
constexpr double kMuonMass = 0.1056583745;
constexpr double kTauMass = 1.77686;
constexpr double kHeavyNAEWM1 = 127.9;
constexpr double kHeavyNFermiConstant = 1.16637e-5;
constexpr double kHeavyNZMass = 91.1876;
constexpr double kHeavyNHiggsMass = 125.0;

struct DarkPhotonPoint {
    double mass;
    double coupling;
};

struct HeavyNPoint {
    double mass;
    double mixing;
};

constexpr std::array<DarkPhotonPoint, 4> kDarkPhotonElectronPoints{{
    {2.05 * kElectronMass, 1.0e-3},
    {1.0, 1.0e-3},
    {10.0, 2.0e-3},
    {100.0, 4.0e-4},
}};

constexpr std::array<DarkPhotonPoint, 3> kDarkPhotonMuonPoints{{
    {2.05 * kMuonMass, 1.2e-3},
    {1.0, 1.0e-3},
    {25.0, 3.0e-4},
}};

constexpr std::array<DarkPhotonPoint, 3> kDarkPhotonTauPoints{{
    {2.05 * kTauMass, 8.0e-4},
    {10.0, 1.0e-3},
    {100.0, 4.0e-4},
}};

constexpr std::array<HeavyNPoint, 4> kHeavyNPoints{{
    {150.0, 1.0},
    {300.0, 0.3},
    {750.0, 0.05},
    {1500.0, 0.01},
}};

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

bool setRealParameter(
    param_t &parameters,
    std::initializer_list<std::string_view> aliases,
    double value)
{
    std::vector<std::string> normalizedAliases;
    normalizedAliases.reserve(aliases.size());
    for (std::string_view alias : aliases)
        normalizedAliases.push_back(normalizedName(alias));

    bool found = false;
    for (auto const &[name, parameter] : parameters.realParams) {
        const std::string normalized = normalizedName(name);
        if (std::find(
                normalizedAliases.begin(),
                normalizedAliases.end(),
                normalized)
            == normalizedAliases.end()) {
            continue;
        }
        *parameter = value;
        found = true;
    }
    return found;
}

void requireRealParameter(
    param_t &parameters,
    std::initializer_list<std::string_view> aliases,
    double value,
    std::string_view label)
{
    if (setRealParameter(parameters, aliases, value))
        return;

    std::cerr << "[quantitative width] available real parameters:";
    for (auto const &[name, parameter] : parameters.realParams) {
        (void)parameter;
        std::cerr << ' ' << name;
    }
    std::cerr << '\n';
    throw std::runtime_error(
        "generated library has no parameter matching " + std::string(label));
}

void printRealParameters(param_t const &parameters)
{
    std::cout << "[quantitative width] generated real parameters:";
    for (auto const &[name, parameter] : parameters.realParams) {
        (void)parameter;
        std::cout << ' ' << name;
    }
    std::cout << '\n';
}

void setDarkPhotonParameters(
    param_t &parameters,
    DarkPhotonPoint const &point)
{
    requireRealParameter(parameters, {"GV"}, point.coupling, "GV");
    requireRealParameter(
        parameters,
        {"MAp", "Mdp", "MZp", "massAp", "massDp"},
        point.mass,
        "Dark Photon mass");
    requireRealParameter(
        parameters,
        {"Me", "ME", "massElectron", "masse"},
        kElectronMass,
        "electron mass");
    requireRealParameter(
        parameters,
        {"MMU", "Mmu", "massMuon", "massmu"},
        kMuonMass,
        "muon mass");
    requireRealParameter(
        parameters,
        {"MTA", "Mtau", "massTau", "massta"},
        kTauMass,
        "tau mass");
}

void setHeavyNParameters(
    param_t &parameters,
    HeavyNPoint const &point)
{
    requireRealParameter(parameters, {"VeN1"}, point.mixing, "VeN1");
    requireRealParameter(parameters, {"aEWM1"}, kHeavyNAEWM1, "aEWM1");
    requireRealParameter(
        parameters,
        {"Gf", "GF"},
        kHeavyNFermiConstant,
        "Gf");
    requireRealParameter(
        parameters,
        {"MZ", "massZ"},
        kHeavyNZMass,
        "MZ");
    // The Higgs mass can disappear from |M|^2 and remain purely kinematic.
    // Set it when LibraryGenerator retains it, but do not require it.
    (void)setRealParameter(
        parameters,
        {"MH", "massH"},
        kHeavyNHiggsMass);
    (void)setRealParameter(
        parameters,
        {"mN1", "MN1", "massN1"},
        point.mass);
}

double heavyNWMass()
{
    const double alphaEW = 1.0 / kHeavyNAEWM1;
    const double zMassSquared = kHeavyNZMass * kHeavyNZMass;
    return std::sqrt(
        zMassSquared / 2.0
        + std::sqrt(
            zMassSquared * zMassSquared / 4.0
            - alphaEW * std::numbers::pi_v<double> * zMassSquared
                / (kHeavyNFermiConstant * std::sqrt(2.0))));
}

double integratedTwoBodyWidth(
    std::string const &function,
    double parentMass,
    double firstMass,
    double secondMass,
    param_t &parameters)
{
    if (parentMass <= firstMass + secondMass)
        throw std::runtime_error(function + ": closed two-body decay");

    Kinematics kinematics(parentMass, {firstMass, secondMass}, &parameters);
    Integrator integrator(function, kinematics);
    integrator.integrate();

    if (integrator.get_integral_error() != 0.0) {
        throw std::runtime_error(
            function + ": a 1->2 integral unexpectedly has nonzero error");
    }
    return integrator.get_integral_value();
}

double integratedTwoBodyWidthOrZero(
    std::string const &function,
    double parentMass,
    double firstMass,
    double secondMass,
    param_t &parameters)
{
    if (parentMass <= firstMass + secondMass)
        return 0.0;
    return integratedTwoBodyWidth(
        function, parentMass, firstMass, secondMass, parameters);
}

double relativeError(double lhs, double rhs)
{
    const double scale = std::max({1.0e-30, std::abs(lhs), std::abs(rhs)});
    return std::abs(lhs - rhs) / scale;
}

bool checkValue(
    std::string const &label,
    double imported,
    double analytic,
    double tolerance = kTolerance)
{
    const double error = relativeError(imported, analytic);
    std::cout << "  " << label
              << ": integrated=" << std::setprecision(15) << imported
              << " analytic=" << analytic
              << " rel=" << error << '\n';

    return std::isfinite(imported)
        && std::isfinite(analytic)
        && error < tolerance;
}

double darkPhotonAnalyticWidth(
    double parentMass,
    double leptonMass,
    double coupling)
{
    if (parentMass <= 2.0 * leptonMass)
        return 0.0;
    const double ratio
        = leptonMass * leptonMass / (parentMass * parentMass);
    return coupling * coupling * parentMass
        / (12.0 * std::numbers::pi_v<double>)
        * (1.0 + 2.0 * ratio)
        * std::sqrt(1.0 - 4.0 * ratio);
}

template <class Points>
bool testDarkPhotonChannel(
    std::string_view label,
    std::string const &function,
    double leptonMass,
    Points const &points)
{
    bool passed = true;
    std::cout << "[quantitative width] Dark Photon Ap -> " << label << '\n';
    for (std::size_t i = 0; i < points.size(); ++i) {
        param_t parameters;
        initializeToZero(parameters);
        setDarkPhotonParameters(parameters, points[i]);
        const double integrated = integratedTwoBodyWidth(
            function,
            points[i].mass,
            leptonMass,
            leptonMass,
            parameters);
        const double analytic = darkPhotonAnalyticWidth(
            points[i].mass, leptonMass, points[i].coupling);
        passed &= checkValue(
            "point " + std::to_string(i), integrated, analytic);
    }
    std::cout << "  RESULT: " << (passed ? "PASS" : "FAIL") << "\n\n";
    return passed;
}

bool testDarkPhotonScaling()
{
    constexpr double mass = 12.0;
    constexpr double coupling = 7.0e-4;
    DarkPhotonPoint point{mass, coupling};
    DarkPhotonPoint doubled{mass, 2.0 * coupling};

    param_t firstParameters;
    initializeToZero(firstParameters);
    setDarkPhotonParameters(firstParameters, point);
    const double first = integratedTwoBodyWidth(
        "M2_Ap_mumu", mass, kMuonMass, kMuonMass, firstParameters);

    param_t secondParameters;
    initializeToZero(secondParameters);
    setDarkPhotonParameters(secondParameters, doubled);
    const double second = integratedTwoBodyWidth(
        "M2_Ap_mumu", mass, kMuonMass, kMuonMass, secondParameters);

    const bool passed = checkValue(
        "Dark Photon coupling scaling Gamma(2g)/Gamma(g)",
        second / first,
        4.0,
        kScalingTolerance);
    std::cout << "  RESULT: " << (passed ? "PASS" : "FAIL") << "\n\n";
    return passed;
}

double heavyNChargedWidth(
    double massN,
    double massW,
    double mixing)
{
    if (massN <= massW)
        return 0.0;
    const double x = massW * massW / (massN * massN);
    return kHeavyNFermiConstant * mixing * mixing * massN * massN * massN
        / (8.0 * std::sqrt(2.0) * std::numbers::pi_v<double>)
        * (1.0 - x) * (1.0 - x) * (1.0 + 2.0 * x);
}

double heavyNNeutralVectorWidth(
    double massN,
    double massZ,
    double mixing)
{
    if (massN <= massZ)
        return 0.0;
    const double x = massZ * massZ / (massN * massN);
    return kHeavyNFermiConstant * mixing * mixing * massN * massN * massN
        / (16.0 * std::sqrt(2.0) * std::numbers::pi_v<double>)
        * (1.0 - x) * (1.0 - x) * (1.0 + 2.0 * x);
}

double heavyNNeutralScalarWidth(
    double massN,
    double massH,
    double mixing)
{
    if (massN <= massH)
        return 0.0;
    const double x = massH * massH / (massN * massN);
    return kHeavyNFermiConstant * mixing * mixing * massN * massN * massN
        / (16.0 * std::sqrt(2.0) * std::numbers::pi_v<double>)
        * (1.0 - x) * (1.0 - x);
}

bool testHeavyN()
{
    const double massW = heavyNWMass();
    bool passed = true;
    std::cout << "[quantitative width] HeavyN charged and neutral two-body widths\n";
    std::cout << "  UFO-derived MW=" << std::setprecision(15) << massW << '\n';

    for (std::size_t i = 0; i < kHeavyNPoints.size(); ++i) {
        param_t parameters;
        initializeToZero(parameters);
        setHeavyNParameters(parameters, kHeavyNPoints[i]);

        const double negative = integratedTwoBodyWidth(
            "M2_N1_em_Wp",
            kHeavyNPoints[i].mass,
            0.0,
            massW,
            parameters);
        const double positive = integratedTwoBodyWidth(
            "M2_N1_ep_Wm",
            kHeavyNPoints[i].mass,
            0.0,
            massW,
            parameters);
        const double neutrinoZ = integratedTwoBodyWidth(
            "M2_N1_ve_Z",
            kHeavyNPoints[i].mass,
            0.0,
            kHeavyNZMass,
            parameters);
        const double antineutrinoZ = integratedTwoBodyWidth(
            "M2_N1_veb_Z",
            kHeavyNPoints[i].mass,
            0.0,
            kHeavyNZMass,
            parameters);
        const double neutrinoH = integratedTwoBodyWidth(
            "M2_N1_ve_H",
            kHeavyNPoints[i].mass,
            0.0,
            kHeavyNHiggsMass,
            parameters);
        const double antineutrinoH = integratedTwoBodyWidth(
            "M2_N1_veb_H",
            kHeavyNPoints[i].mass,
            0.0,
            kHeavyNHiggsMass,
            parameters);

        const double analyticW = heavyNChargedWidth(
            kHeavyNPoints[i].mass, massW, kHeavyNPoints[i].mixing);
        const double analyticZ = heavyNNeutralVectorWidth(
            kHeavyNPoints[i].mass,
            kHeavyNZMass,
            kHeavyNPoints[i].mixing);
        const double analyticH = heavyNNeutralScalarWidth(
            kHeavyNPoints[i].mass,
            kHeavyNHiggsMass,
            kHeavyNPoints[i].mixing);

        const std::string prefix = "point " + std::to_string(i) + " ";
        passed &= checkValue(prefix + "e- W+", negative, analyticW);
        passed &= checkValue(prefix + "e+ W-", positive, analyticW);
        passed &= checkValue(prefix + "charged equality", negative, positive);
        passed &= checkValue(prefix + "ve Z", neutrinoZ, analyticZ);
        passed &= checkValue(
            prefix + "ve~ Z", antineutrinoZ, analyticZ);
        passed &= checkValue(
            prefix + "neutral-Z equality", neutrinoZ, antineutrinoZ);
        passed &= checkValue(prefix + "ve H", neutrinoH, analyticH);
        passed &= checkValue(
            prefix + "ve~ H", antineutrinoH, analyticH);
        passed &= checkValue(
            prefix + "neutral-H equality", neutrinoH, antineutrinoH);
        passed &= checkValue(
            prefix + "Majorana charged sum", negative + positive, 2.0 * analyticW);
        passed &= checkValue(
            prefix + "Majorana Z sum", neutrinoZ + antineutrinoZ, 2.0 * analyticZ);
        passed &= checkValue(
            prefix + "Majorana H sum", neutrinoH + antineutrinoH, 2.0 * analyticH);
    }

    const HeavyNPoint first{400.0, 0.015};
    const HeavyNPoint doubled{400.0, 0.030};
    param_t firstParameters;
    initializeToZero(firstParameters);
    setHeavyNParameters(firstParameters, first);
    const double firstWidth = integratedTwoBodyWidth(
        "M2_N1_em_Wp", first.mass, 0.0, massW, firstParameters);
    param_t secondParameters;
    initializeToZero(secondParameters);
    setHeavyNParameters(secondParameters, doubled);
    const double secondWidth = integratedTwoBodyWidth(
        "M2_N1_em_Wp", doubled.mass, 0.0, massW, secondParameters);
    passed &= checkValue(
        "HeavyN mixing scaling Gamma(2V)/Gamma(V)",
        secondWidth / firstWidth,
        4.0,
        kScalingTolerance);

    std::cout << "  RESULT: " << (passed ? "PASS" : "FAIL") << "\n\n";
    return passed;
}

std::vector<double> logarithmicGrid(double minimum, double maximum, int count)
{
    if (minimum <= 0.0 || maximum <= minimum || count < 2)
        throw std::runtime_error("invalid logarithmic scan grid");
    std::vector<double> values;
    values.reserve(static_cast<std::size_t>(count));
    const double logMinimum = std::log(minimum);
    const double step = (std::log(maximum) - logMinimum) / (count - 1);
    for (int i = 0; i < count; ++i)
        values.push_back(std::exp(logMinimum + i * step));
    return values;
}

void writeScan(std::filesystem::path const &path)
{
    std::filesystem::create_directories(path.parent_path());
    std::ofstream output(path);
    if (!output)
        throw std::runtime_error("cannot open scan output " + path.string());
    output << "model,mass,coupling,channel,integrated,analytic,relative_error\n";
    output << std::setprecision(17);

    constexpr double darkCoupling = 1.0e-3;
    for (double mass : logarithmicGrid(1.001 * 2.0 * kElectronMass, 200.0, 160)) {
        const DarkPhotonPoint point{mass, darkCoupling};
        param_t parameters;
        initializeToZero(parameters);
        setDarkPhotonParameters(parameters, point);
        struct Channel {
            char const *name;
            char const *function;
            double mass;
        };
        const std::array<Channel, 3> channels{{
            {"ee", "M2_Ap_ee", kElectronMass},
            {"mumu", "M2_Ap_mumu", kMuonMass},
            {"tautau", "M2_Ap_tata", kTauMass},
        }};
        for (auto const &channel : channels) {
            const double integrated = integratedTwoBodyWidthOrZero(
                channel.function, mass, channel.mass, channel.mass, parameters);
            const double analytic = darkPhotonAnalyticWidth(
                mass, channel.mass, darkCoupling);
            output << "dark_photon," << mass << ',' << darkCoupling << ','
                   << channel.name << ',' << integrated << ',' << analytic << ','
                   << relativeError(integrated, analytic) << '\n';
        }
    }

    constexpr double mixing = 1.0e-2;
    const double massW = heavyNWMass();
    for (double mass : logarithmicGrid(1.001 * massW, 3000.0, 140)) {
        const HeavyNPoint point{mass, mixing};
        param_t parameters;
        initializeToZero(parameters);
        setHeavyNParameters(parameters, point);
        struct Channel {
            char const *name;
            char const *function;
            double daughterMass;
            double (*analytic)(double, double, double);
        };
        const std::array<Channel, 6> channels{{
            {"e-W+", "M2_N1_em_Wp", massW, heavyNChargedWidth},
            {"e+W-", "M2_N1_ep_Wm", massW, heavyNChargedWidth},
            {"veZ", "M2_N1_ve_Z", kHeavyNZMass, heavyNNeutralVectorWidth},
            {"vebarZ", "M2_N1_veb_Z", kHeavyNZMass, heavyNNeutralVectorWidth},
            {"veH", "M2_N1_ve_H", kHeavyNHiggsMass, heavyNNeutralScalarWidth},
            {"vebarH", "M2_N1_veb_H", kHeavyNHiggsMass, heavyNNeutralScalarWidth},
        }};
        for (auto const &channel : channels) {
            const double integrated = integratedTwoBodyWidthOrZero(
                channel.function, mass, 0.0, channel.daughterMass, parameters);
            const double analytic = channel.analytic(
                mass, channel.daughterMass, mixing);
            output << "heavy_n," << mass << ',' << mixing << ','
                   << channel.name << ',' << integrated << ',' << analytic << ','
                   << relativeError(integrated, analytic) << '\n';
        }
    }

    std::cout << "[quantitative width] wrote scan to " << path << '\n';
}

} // namespace

int main(int argc, char **argv)
{
    try {
        std::filesystem::path scanPath;
        if (argc == 3 && std::string_view(argv[1]) == "--write-scan")
            scanPath = argv[2];
        else if (argc != 1) {
            std::cerr << "Usage: " << argv[0] << " [--write-scan FILE]\n";
            return 2;
        }

        param_t parameterProbe;
        printRealParameters(parameterProbe);

        const bool darkPhotonPassed
            = testDarkPhotonChannel(
                  "e- e+",
                  "M2_Ap_ee",
                  kElectronMass,
                  kDarkPhotonElectronPoints)
              && testDarkPhotonChannel(
                  "mu- mu+",
                  "M2_Ap_mumu",
                  kMuonMass,
                  kDarkPhotonMuonPoints)
              && testDarkPhotonChannel(
                  "ta- ta+",
                  "M2_Ap_tata",
                  kTauMass,
                  kDarkPhotonTauPoints)
              && testDarkPhotonScaling();
        const bool heavyNPassed = testHeavyN();
        const bool passed = darkPhotonPassed && heavyNPassed;
        std::cout << "[quantitative width] overall: "
                  << (passed ? "PASS" : "FAIL") << '\n';

        if (passed && !scanPath.empty())
            writeScan(scanPath);
        return passed ? 0 : 1;
    }
    catch (std::exception const &error) {
        std::cerr << "[quantitative width] ERROR: " << error.what() << '\n';
        return 1;
    }
}
