#include "dark_photon.h"
#include "heavy_n_majorana.h"

#include <marty.h>

#include <filesystem>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <string_view>
#include <vector>

namespace {

using namespace csl;
using namespace mty;

struct NativeDarkPhoton {
    Model model;
    Particle electron;
    Particle darkPhoton;

    NativeDarkPhoton()
    {
        model.init();

        electron = diracfermion_s("native_e- ; native_e^-", model);
        electron->setSelfConjugate(false);
        electron->setMass(constant_s("native_Me", float_s(0.000510999L)));

        darkPhoton = vectorboson_s("native_Ap", model);
        darkPhoton->setSelfConjugate(true);
        darkPhoton->setMass(constant_s("native_MAp", float_s(10.0L)));

        model.addParticles({electron, darkPhoton});

        Expr GV = constant_s("native_GV", float_s(0.001L));
        Index alpha = DiracIndex();
        Index beta = DiracIndex();
        Index mu = MinkowskiIndex();

        Expr current
            = GV * darkPhoton(mu) * GetComplexConjugate(electron(alpha))
              * dirac4.gamma({+mu, alpha, beta}) * electron(beta);

        // The vector current is Hermitian for real GV; do not add it twice.
        model.addLagrangianTerm(current, false);
        model.refresh();
    }
};

std::string expressionText(csl::Expr const &expr)
{
    std::ostringstream out;
    out << expr;
    return out.str();
}

bool containsRawIndexedObjects(std::string const &text)
{
    return text.find("gamma_{") != std::string::npos
        || text.find("g_Minko_{") != std::string::npos
        || text.find("p_1_") != std::string::npos
        || text.find("p_2_") != std::string::npos
        || text.find("p_3_") != std::string::npos;
}

void dumpRuleFields(
    std::string const &label,
    std::vector<mty::FeynmanRule> const &rules)
{
    std::cout << "\n[decay-square diagnostic] " << label
              << " rules=" << rules.size() << '\n';

    for (std::size_t i = 0; i < rules.size(); ++i) {
        std::cout << "  rule " << i << '\n';
        auto const &fields = rules[i].getFieldProduct();
        for (std::size_t leg = 0; leg < fields.size(); ++leg) {
            auto const &field = fields[leg];
            std::cout
                << "    leg " << leg
                << " parent=" << field.getQuantumParent()->getName()
                << " external=" << field.isExternal()
                << " incoming=" << field.isIncoming()
                << " conjugated=" << field.isComplexConjugate()
                << '\n';
        }
        std::cout << rules[i] << '\n';
    }
}

mty::Amplitude nativeDarkPhotonAmplitude(NativeDarkPhoton &native)
{
    return native.model.computeAmplitude(
        TreeLevel,
        {
            Incoming(native.darkPhoton),
            Outgoing(native.electron),
            Outgoing(AntiPart(native.electron)),
        });
}

mty::Amplitude importedDarkPhotonAmplitude(mty::ufo::Dark_photon &model)
{
    return model.computeAmplitude(
        TreeLevel,
        {
            model.getUFOInsertion("Ap", true),
            model.getUFOInsertion("e-", false),
            model.getUFOInsertion("e+", false),
        });
}

mty::Amplitude importedHeavyNAmplitude(mty::ufo::Heavy_n_majorana &model)
{
    return model.computeAmplitude(
        TreeLevel,
        {
            model.getUFOInsertion("N1", true),
            model.getUFOInsertion("e-", false),
            model.getUFOInsertion("W+", false),
        });
}

void generateLibrary(
    std::filesystem::path const &root,
    std::string const &name,
    std::string const &function,
    csl::Expr const &square)
{
    std::cout << "[decay-square diagnostic] generating " << name << '\n';
    csl::LibraryGenerator library(name, root.string());
    library.setOptimization(false);
#ifdef UFO_MARTY_SOURCE_INCLUDE
    library.addIPath(UFO_MARTY_SOURCE_INCLUDE);
#endif
    library.addFunction(function, square, true);
    library.print();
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
        std::filesystem::remove_all(outputRoot);
        std::filesystem::create_directories(outputRoot);

        mty::option::displayAbbreviations = false;
        csl::LibraryGenerator::setQuadruplePrecision(false);

        NativeDarkPhoton native;
        mty::ufo::Dark_photon importedDarkPhoton;
        mty::ufo::Heavy_n_majorana importedHeavyN;

        std::ostringstream validation;
        if (!importedDarkPhoton.validateImportedModel(validation)
            || !importedHeavyN.validateImportedModel(validation)) {
            throw std::runtime_error(
                "imported-model validation failed:\n" + validation.str());
        }

        auto nativeAmplitude = nativeDarkPhotonAmplitude(native);
        auto importedAmplitude = importedDarkPhotonAmplitude(importedDarkPhoton);
        auto heavyNAmplitude = importedHeavyNAmplitude(importedHeavyN);

        std::cout << "[decay-square diagnostic] amplitude counts"
                  << " native-DP=" << nativeAmplitude.size()
                  << " imported-DP=" << importedAmplitude.size()
                  << " imported-HNL=" << heavyNAmplitude.size() << '\n';

        if (nativeAmplitude.size() != 1
            || importedAmplitude.size() != 1
            || heavyNAmplitude.size() != 1) {
            throw std::runtime_error("unexpected amplitude count");
        }

        const csl::Expr nativeSquare
            = native.model.computeSquaredAmplitude(nativeAmplitude);
        const csl::Expr importedSquare
            = importedDarkPhoton.computeSquaredAmplitude(importedAmplitude);
        const csl::Expr heavyNSquare
            = importedHeavyN.computeSquaredAmplitude(heavyNAmplitude);

        const std::string nativeText = expressionText(nativeSquare);
        const std::string importedText = expressionText(importedSquare);
        const std::string heavyNText = expressionText(heavyNSquare);

        std::cout << "\n[decay-square diagnostic] native Dark Photon square\n"
                  << nativeSquare << '\n';
        std::cout << "\n[decay-square diagnostic] imported Dark Photon square\n"
                  << importedSquare << '\n';
        std::cout << "\n[decay-square diagnostic] imported HeavyN control square\n"
                  << heavyNSquare << '\n';

        std::cout << "\n[decay-square diagnostic] raw-index summary\n"
                  << "  native Dark Photon: "
                  << (containsRawIndexedObjects(nativeText) ? "RAW" : "SCALAR")
                  << '\n'
                  << "  imported Dark Photon: "
                  << (containsRawIndexedObjects(importedText) ? "RAW" : "SCALAR")
                  << '\n'
                  << "  imported HeavyN: "
                  << (containsRawIndexedObjects(heavyNText) ? "RAW" : "SCALAR")
                  << '\n';

        if (containsRawIndexedObjects(nativeText)
            || containsRawIndexedObjects(importedText)
            || containsRawIndexedObjects(heavyNText)) {
            std::cerr
                << "[decay-square diagnostic] FAIL: a squared amplitude "
                   "still contains raw indexed tensors.\n";
            return 1;
        }

        dumpRuleFields(
            "native Dark Photon",
            native.model.getFeynmanRules());
        dumpRuleFields(
            "imported Dark Photon",
            importedDarkPhoton.getImportedRules("Ap", 0));

        generateLibrary(
            outputRoot,
            "native_dark_photon_square",
            "M2_native_Ap_ee",
            nativeSquare);
        generateLibrary(
            outputRoot,
            "ufo_dark_photon_square",
            "M2_ufo_Ap_ee",
            importedSquare);
        generateLibrary(
            outputRoot,
            "ufo_heavyn_square_control",
            "M2_ufo_N1_em_Wp",
            heavyNSquare);

        std::cout
            << "\n[decay-square diagnostic] generated sources under "
            << outputRoot << '\n'
            << "Inspect them with:\n"
            << "  grep -RInE 'gamma\\[\\{|g_Minko\\[\\{|p_[123]\\[\\{' "
            << outputRoot << '\n';

        return 0;
    }
    catch (std::exception const &error) {
        std::cerr << "[decay-square diagnostic] ERROR: "
                  << error.what() << '\n';
        return 1;
    }
    catch (int code) {
        std::cerr << "[decay-square diagnostic] CSL legacy exception "
                  << code << '\n';
        return 1;
    }
    catch (...) {
        std::cerr << "[decay-square diagnostic] unknown exception\n";
        return 1;
    }
}
