#include "ufo_public_decay_references.h"

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <tuple>
#include <vector>

namespace {

using namespace ufo_public_decay_references;

constexpr double kRelativeTolerance = 2.0e-7;
constexpr double kAbsoluteTolerance = 1.0e-13;

struct Channel {
    std::string function;
    std::string model;
    std::string parent;
    std::string first;
    std::string second;
    double parentMass{};
    double firstMass{};
    double secondMass{};
    double reference{};
    bool noSimplify{};
};

struct Options {
    std::string referenceCsv;
    std::string resultCsv;
    std::set<std::string> onlyModels;
    std::set<std::string> excludedModels;
    bool allowFailures{};
    bool expectFailures{};
};

std::vector<std::string> split(std::string const &line)
{
    std::vector<std::string> fields;
    std::stringstream stream(line);
    std::string field;
    while (std::getline(stream, field, ','))
        fields.push_back(field);
    return fields;
}

Options parseOptions(int argc, char **argv)
{
    if (argc < 2)
        throw std::runtime_error(
            "Usage: ufo_public_decay_reference REFERENCE_CSV [RESULT_CSV] "
            "[--only-model MODEL] [--exclude-model MODEL] "
            "[--allow-failures|--expect-failures]");

    Options options;
    options.referenceCsv = argv[1];
    int index = 2;
    if (index < argc && std::string(argv[index]).rfind("--", 0) != 0)
        options.resultCsv = argv[index++];

    while (index < argc) {
        const std::string argument = argv[index++];
        if (argument == "--only-model" && index < argc) {
            options.onlyModels.insert(argv[index++]);
        }
        else if (argument == "--exclude-model" && index < argc) {
            options.excludedModels.insert(argv[index++]);
        }
        else if (argument == "--allow-failures") {
            options.allowFailures = true;
        }
        else if (argument == "--expect-failures") {
            options.expectFailures = true;
        }
        else {
            throw std::runtime_error("unknown or incomplete option: " + argument);
        }
    }

    if (options.allowFailures && options.expectFailures)
        throw std::runtime_error(
            "--allow-failures and --expect-failures are mutually exclusive");
    return options;
}

std::vector<Channel> readChannels(std::string const &path)
{
    std::ifstream input(path);
    if (!input)
        throw std::runtime_error("cannot open reference CSV " + path);
    std::string line;
    if (!std::getline(input, line))
        throw std::runtime_error("empty reference CSV " + path);

    std::vector<Channel> channels;
    std::set<std::tuple<
        std::string,
        std::string,
        std::string,
        std::string,
        double,
        double,
        double,
        double,
        bool>> seen;
    std::size_t duplicates = 0;

    while (std::getline(input, line)) {
        if (line.empty())
            continue;
        auto fields = split(line);
        if (fields.size() != 10)
            throw std::runtime_error("invalid reference CSV row: " + line);
        Channel channel{
            fields[0], fields[1], fields[2], fields[3], fields[4],
            std::stod(fields[5]), std::stod(fields[6]), std::stod(fields[7]),
            std::stod(fields[8]), fields[9] == "1",
        };
        auto key = std::make_tuple(
            channel.model,
            channel.parent,
            channel.first,
            channel.second,
            channel.parentMass,
            channel.firstMass,
            channel.secondMass,
            channel.reference,
            channel.noSimplify);
        if (!seen.insert(std::move(key)).second) {
            ++duplicates;
            continue;
        }
        channels.push_back(std::move(channel));
    }

    if (duplicates != 0)
        std::cout << "[public decay reference] ignored " << duplicates
                  << " duplicate physical channel row(s)\n";
    return channels;
}

bool selected(Channel const &channel, Options const &options)
{
    if (!options.onlyModels.empty()
        && options.onlyModels.find(channel.model) == options.onlyModels.end())
        return false;
    return options.excludedModels.find(channel.model)
        == options.excludedModels.end();
}

double integrate(Channel const &channel)
{
    param_t parameters;
    Kinematics kinematics(
        channel.parentMass,
        {channel.firstMass, channel.secondMass},
        &parameters);
    Integrator integrator(channel.function, kinematics);
    integrator.integrate();
    if (integrator.get_integral_error() != 0.0)
        throw std::runtime_error(channel.function + ": nonzero error for 1->2 integral");
    return integrator.get_integral_value();
}

double relativeError(double lhs, double rhs)
{
    return std::abs(lhs - rhs) / std::max({1.0e-30, std::abs(lhs), std::abs(rhs)});
}

} // namespace

int main(int argc, char **argv)
{
    try {
        const Options options = parseOptions(argc, argv);
        const auto allChannels = readChannels(options.referenceCsv);
        if (allChannels.empty())
            throw std::runtime_error("reference CSV contains no channels");

        bool passed = true;
        std::size_t evaluated = 0;
        std::size_t failures = 0;
        std::ofstream resultOutput;
        if (!options.resultCsv.empty()) {
            resultOutput.open(options.resultCsv);
            if (!resultOutput)
                throw std::runtime_error(
                    "cannot open result CSV " + options.resultCsv);
            resultOutput << "model,parent,first,second,integrated,reference,relative_error,no_simplify,status\n";
            resultOutput << std::setprecision(17);
        }

        std::cout << std::setprecision(16);
        for (auto const &channel : allChannels) {
            if (!selected(channel, options))
                continue;
            ++evaluated;
            const double imported = integrate(channel);
            const double relative = relativeError(imported, channel.reference);
            const double absolute = std::abs(imported - channel.reference);
            const bool channelPassed
                = relative <= kRelativeTolerance || absolute <= kAbsoluteTolerance;
            passed = passed && channelPassed;
            if (!channelPassed)
                ++failures;
            if (resultOutput) {
                resultOutput << channel.model << ',' << channel.parent << ','
                             << channel.first << ',' << channel.second << ','
                             << imported << ',' << channel.reference << ','
                             << relative << ',' << (channel.noSimplify ? 1 : 0)
                             << ',' << (channelPassed ? "PASS" : "FAIL") << '\n';
            }
            std::cout
                << "[public decay reference] " << (channelPassed ? "PASS " : "FAIL ")
                << channel.model << ' ' << channel.parent << " -> "
                << channel.first << ' ' << channel.second
                << " integrated=" << imported
                << " UFO-decays.py=" << channel.reference
                << " rel=" << relative
                << (channel.noSimplify ? " [no-amplitude-simplify]" : "")
                << '\n';
        }

        if (evaluated == 0)
            throw std::runtime_error("model filters selected no reference channels");

        std::cout << "[public decay reference] evaluated=" << evaluated
                  << " failures=" << failures << '\n';
        std::cout << "[public decay reference] overall: "
                  << (passed ? "PASS" : "FAIL") << '\n';

        if (options.allowFailures)
            return 0;
        if (options.expectFailures)
            return failures != 0 ? 0 : 1;
        return passed ? 0 : 1;
    }
    catch (std::exception const &error) {
        std::cerr << "[public decay reference] ERROR: " << error.what() << '\n';
        return 1;
    }
}
