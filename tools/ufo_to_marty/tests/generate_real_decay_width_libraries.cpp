#include "dark_photon.h"
#include "heavy_n_majorana.h"

#include <marty.h>

#include <filesystem>
#include <initializer_list>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <string_view>
#include <vector>

namespace {

std::string expressionText(csl::Expr const &expression)
{
    std::ostringstream output;
    output << expression;
    return output.str();
}

bool containsRawIndexedObjects(csl::Expr const &expression)
{
    const std::string text = expressionText(expression);
    return text.find("gamma_{") != std::string::npos
        || text.find("g_Minko_{") != std::string::npos
        || text.find("p_1_") != std::string::npos
        || text.find("p_2_") != std::string::npos
        || text.find("p_3_") != std::string::npos
        || text.find("p_4_") != std::string::npos;
}

void makeRuntimeLiteral(csl::Expr const &expression, std::string const &label)
{
    if (!expression
        || expression->getPrimaryType() != csl::PrimaryType::Literal) {
        throw std::runtime_error(
            label + " is absent or is not a CSL literal");
    }

    expression->setValue(CSL_UNDEF);
    if (expression->getValued()) {
        throw std::runtime_error(
            label + " could not be converted to a runtime parameter");
    }

    std::cout << "[width library] exposing runtime parameter "
              << expression->getName() << " (" << label << ")\n";
}

template <class Model>
void makeUFOParameterRuntime(
    Model &model,
    std::initializer_list<std::string_view> aliases,
    std::string_view label)
{
    for (std::string_view alias : aliases) {
        try {
            makeRuntimeLiteral(
                model.getUFOParameter(alias),
                "UFO parameter '" + std::string(alias) + "'");
            return;
        }
        catch (std::out_of_range const &) {
        }
    }

    throw std::runtime_error(
        "cannot find UFO parameter for " + std::string(label));
}

template <class Model>
void makeUFOParticleMassRuntime(
    Model &model,
    std::string_view particle)
{
    makeRuntimeLiteral(
        model.getUFOParticle(particle)->getMass(),
        "mass of UFO particle '" + std::string(particle) + "'");
}

template <class Model>
csl::Expr squaredAmplitude(
    Model &model,
    std::string_view parent,
    std::string_view first,
    std::string_view second,
    std::size_t expectedAmplitudes = 1)
{
    auto amplitude = model.computeAmplitude(
        mty::Order::TreeLevel,
        {
            model.getUFOInsertion(parent, true),
            model.getUFOInsertion(first, false),
            model.getUFOInsertion(second, false),
        });

    if (amplitude.size() != expectedAmplitudes) {
        throw std::runtime_error(
            std::string(parent) + " -> " + std::string(first) + " + "
            + std::string(second) + ": expected "
            + std::to_string(expectedAmplitudes) + " amplitude(s), found "
            + std::to_string(amplitude.size()));
    }

    csl::Expr squared = model.computeSquaredAmplitude(amplitude);
    if (containsRawIndexedObjects(squared)) {
        throw std::runtime_error(
            std::string(parent) + " -> " + std::string(first) + " + "
            + std::string(second)
            + ": squared amplitude still contains raw indexed tensors");
    }
    return squared;
}

} // namespace

int main(int argc, char **argv)
{
    try {
        if (argc != 2) {
            std::cerr << "Usage: " << argv[0] << " OUTPUT_ROOT\n";
            return 2;
        }

        const std::filesystem::path outputRoot
            = std::filesystem::absolute(argv[1]);
        const std::filesystem::path libraryDirectory
            = outputRoot / "ufo_decay_widths";

        std::filesystem::remove_all(libraryDirectory);
        std::filesystem::create_directories(outputRoot);

        mty::option::displayAbbreviations = false;
        csl::LibraryGenerator::setQuadruplePrecision(false);

        mty::ufo::Dark_photon darkPhoton;
        mty::ufo::Heavy_n_majorana heavyN;

        std::ostringstream validation;
        if (!darkPhoton.validateImportedModel(validation)
            || !heavyN.validateImportedModel(validation)) {
            throw std::runtime_error(
                "imported-model validation failed:\n" + validation.str());
        }

        // UFO external inputs are created as named CSL constants carrying
        // numerical defaults.  LibraryGenerator deliberately evaluates valued
        // literals, which would freeze the defaults into |M|^2 and leave only
        // s_ij in param_t.  Clear the values before computing the amplitudes so
        // the ordinary MARTY pipeline retains the physical inputs as runtime
        // parameters of the generated numerical library.
        makeUFOParameterRuntime(darkPhoton, {"GV"}, "Dark Photon coupling");
        makeUFOParticleMassRuntime(darkPhoton, "Ap");
        makeUFOParticleMassRuntime(darkPhoton, "e-");
        makeUFOParticleMassRuntime(darkPhoton, "mu-");
        makeUFOParticleMassRuntime(darkPhoton, "ta-");

        // In the public HeavyN UFO, aEW, MW, sw2, sw and ee are internal
        // definitions.  Expose their independent external leaves instead of
        // trying to turn Sum/Prod expressions into CSL literals.
        makeUFOParameterRuntime(heavyN, {"VeN1"}, "HeavyN mixing");
        makeUFOParameterRuntime(
            heavyN,
            {"aEWM1"},
            "inverse electromagnetic coupling");
        makeUFOParameterRuntime(heavyN, {"Gf"}, "Fermi constant");
        makeUFOParameterRuntime(heavyN, {"MZ"}, "Z-boson mass");
        makeUFOParticleMassRuntime(heavyN, "N1");
        makeUFOParticleMassRuntime(heavyN, "H");

        std::cout
            << "[width library] computing generic Dark Photon Ap -> e- e+ M2\n";
        const csl::Expr darkPhotonSquared = squaredAmplitude(
            darkPhoton,
            "Ap",
            "e-",
            "e+");
        std::cout
            << "[width library] computing generic Dark Photon Ap -> mu- mu+ M2\n";
        const csl::Expr darkPhotonMuonSquared = squaredAmplitude(
            darkPhoton,
            "Ap",
            "mu-",
            "mu+");
        std::cout
            << "[width library] computing generic Dark Photon Ap -> ta- ta+ M2\n";
        const csl::Expr darkPhotonTauSquared = squaredAmplitude(
            darkPhoton,
            "Ap",
            "ta-",
            "ta+");

        std::cout
            << "[width library] computing generic HeavyN N1 -> e- W+ M2\n";
        const csl::Expr heavyNNegativeSquared = squaredAmplitude(
            heavyN,
            "N1",
            "e-",
            "W+");

        std::cout
            << "[width library] computing generic HeavyN N1 -> e+ W- M2\n";
        const csl::Expr heavyNPositiveSquared = squaredAmplitude(
            heavyN,
            "N1",
            "e+",
            "W-");

        std::cout
            << "[width library] computing generic HeavyN N1 -> ve Z M2\n";
        const csl::Expr heavyNZNeutrinoSquared = squaredAmplitude(
            heavyN,
            "N1",
            "ve",
            "Z");
        std::cout
            << "[width library] computing generic HeavyN N1 -> ve~ Z M2\n";
        const csl::Expr heavyNZAntineutrinoSquared = squaredAmplitude(
            heavyN,
            "N1",
            "ve~",
            "Z");
        std::cout
            << "[width library] computing generic HeavyN N1 -> ve H M2\n";
        const csl::Expr heavyNHNeutrinoSquared = squaredAmplitude(
            heavyN,
            "N1",
            "ve",
            "H");
        std::cout
            << "[width library] computing generic HeavyN N1 -> ve~ H M2\n";
        const csl::Expr heavyNHAntineutrinoSquared = squaredAmplitude(
            heavyN,
            "N1",
            "ve~",
            "H");

        csl::LibraryGenerator library(
            "ufo_decay_widths",
            outputRoot.string());
        library.setOptimization(false);
#ifdef UFO_MARTY_SOURCE_INCLUDE
        library.addIPath(UFO_MARTY_SOURCE_INCLUDE);
#endif

        // The expressions have already passed MARTY's standard
        // computeSquaredAmplitude simplifier and are scalar functions of
        // parameters and kinematic invariants.  They are intentionally handed
        // unchanged to the normal generated-library pipeline.
        library.addFunction("M2_Ap_ee", darkPhotonSquared, true);
        library.addFunction("M2_Ap_mumu", darkPhotonMuonSquared, true);
        library.addFunction("M2_Ap_tata", darkPhotonTauSquared, true);
        library.addFunction("M2_N1_em_Wp", heavyNNegativeSquared, true);
        library.addFunction("M2_N1_ep_Wm", heavyNPositiveSquared, true);
        library.addFunction("M2_N1_ve_Z", heavyNZNeutrinoSquared, true);
        library.addFunction("M2_N1_veb_Z", heavyNZAntineutrinoSquared, true);
        library.addFunction("M2_N1_ve_H", heavyNHNeutrinoSquared, true);
        library.addFunction("M2_N1_veb_H", heavyNHAntineutrinoSquared, true);

        std::cout << "[width library] writing numerical library to "
                  << libraryDirectory << '\n';
        library.print();
        std::cout << "[width library] generation complete\n";
        return 0;
    }
    catch (std::exception const &error) {
        std::cerr << "[width library] ERROR: " << error.what() << '\n';
        return 1;
    }
    catch (int code) {
        std::cerr << "[width library] ERROR: CSL threw legacy integer code "
                  << code << '\n';
        return 1;
    }
    catch (...) {
        std::cerr << "[width library] ERROR: unknown non-standard exception\n";
        return 1;
    }
}
