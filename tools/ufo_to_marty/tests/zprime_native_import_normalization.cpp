#include "zprime.h"

#include <marty.h>

#include <filesystem>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>

namespace {

csl::Expr cc(csl::Expr const &expression)
{
    return csl::GetComplexConjugate(expression);
}

mty::Amplitude nativeAmplitude(
    mty::Model &model,
    mty::Particle const &zprime,
    mty::Particle const &muon)
{
    return model.computeAmplitude(
        mty::Order::TreeLevel,
        {
            mty::Incoming(zprime),
            mty::Outgoing(muon),
            mty::Outgoing(mty::AntiPart(muon)),
        });
}

mty::Amplitude importedAmplitude(
    mty::ufo::generated_tests::ZPrime &model)
{
    return model.computeAmplitude(
        mty::Order::TreeLevel,
        {
            model.getUFOInsertion("zp", true),
            model.getUFOInsertion("mu-", false),
            model.getUFOInsertion("mu+", false),
        });
}

} // namespace

int main(int argc, char **argv)
{
    try {
        if (argc != 2) {
            std::cerr << "Usage: " << argv[0] << " OUTPUT_ROOT\n";
            return 2;
        }

        constexpr long double parentMass = 1000.0L;
        constexpr long double fermionMass = 0.105658L;
        constexpr long double gLeft = 0.2L;
        constexpr long double gRight = 0.1L;

        const std::filesystem::path outputRoot
            = std::filesystem::absolute(argv[1]);
        const std::filesystem::path libraryDirectory
            = outputRoot / "ufo_zprime_native_import_normalization";
        std::filesystem::remove_all(libraryDirectory);
        std::filesystem::create_directories(outputRoot);

        mty::option::displayAbbreviations = false;

        mty::Model nativeModel;
        nativeModel.init();

        mty::Particle muon = mty::diracfermion_s("mu- ; mu^-", nativeModel);
        muon->setSelfConjugate(false);
        muon->setMass(
            csl::constant_s("Mmu_native", csl::float_s(fermionMass)));

        mty::Particle zprime = mty::vectorboson_s("zp ; Z'", nativeModel);
        zprime->setSelfConjugate(true);
        zprime->setMass(
            csl::constant_s("MZp_native", csl::float_s(parentMass)));

        nativeModel.addParticles({muon, zprime});

        csl::Expr nativeGL
            = csl::constant_s("gL_native", csl::float_s(gLeft));
        csl::Expr nativeGR
            = csl::constant_s("gR_native", csl::float_s(gRight));

        csl::Index alpha = mty::DiracIndex();
        csl::Index beta = mty::DiracIndex();
        csl::Index gammaIndex = mty::DiracIndex();
        csl::Index mu = mty::MinkowskiIndex();

        csl::Expr interaction
            = zprime(mu)
              * cc(muon(alpha))
              * mty::dirac4.gamma({+mu, alpha, beta})
              * (
                  nativeGL * mty::dirac4.P_L({beta, gammaIndex})
                  + nativeGR * mty::dirac4.P_R({beta, gammaIndex}))
              * muon(gammaIndex);

        // The neutral chiral current is hermitian for real gL/gR; adding its
        // hermitian conjugate would duplicate the physical interaction.
        nativeModel.addLagrangianTerm(interaction, false);
        nativeModel.refresh();

        mty::ufo::generated_tests::ZPrime importedModel;
        std::ostringstream validation;
        if (!importedModel.validateImportedModel(validation)) {
            throw std::runtime_error(
                "synthetic Z' import validation failed:\n"
                + validation.str());
        }

        const mty::Amplitude native = nativeAmplitude(
            nativeModel,
            zprime,
            muon);
        const mty::Amplitude imported = importedAmplitude(importedModel);

        if (native.empty() || imported.empty())
            throw std::runtime_error("one of the Z' decay amplitudes is empty");

        const csl::Expr nativeSquared
            = nativeModel.computeSquaredAmplitude(native);
        const csl::Expr importedSquared
            = importedModel.computeSquaredAmplitude(imported);

        std::cout
            << "[synthetic Zp normalization] native diagrams=" << native.size()
            << " imported diagrams=" << imported.size() << '\n';

        csl::LibraryGenerator::setQuadruplePrecision(false);
        csl::LibraryGenerator library(
            "ufo_zprime_native_import_normalization",
            outputRoot.string());
        library.setOptimization(false);
#ifdef UFO_MARTY_SOURCE_INCLUDE
        library.addIPath(UFO_MARTY_SOURCE_INCLUDE);
#endif
        library.addFunction("native_zp_mumu_M2", nativeSquared, true);
        library.addFunction("imported_zp_mumu_M2", importedSquared, true);
        library.print();

        std::cout
            << "[synthetic Zp normalization] wrote numerical library to "
            << libraryDirectory << '\n';
        return 0;
    }
    catch (std::exception const &error) {
        std::cerr << "[synthetic Zp normalization] ERROR: "
                  << error.what() << '\n';
        return 1;
    }
    catch (int code) {
        std::cerr << "[synthetic Zp normalization] ERROR: CSL code "
                  << code << '\n';
        return 1;
    }
}
