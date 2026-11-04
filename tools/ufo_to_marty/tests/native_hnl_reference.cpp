#include <marty.h>

#include <exception>
#include <iostream>
#include <string>
#include <utility>
#include <vector>

namespace {

using namespace csl;
using namespace mty;

csl::Expr cc(csl::Expr const &expr)
{
    return csl::GetComplexConjugate(expr);
}

void squarePerDiagram(
    mty::Model &model,
    mty::Amplitude const &amplitude,
    std::string const &label
)
{
    std::size_t failures = 0;
    for (std::size_t i = 0; i < amplitude.size(); ++i) {
        std::vector<mty::FeynmanDiagram> oneDiagram{
            amplitude.getDiagrams().at(i)};
        mty::Amplitude oneAmplitude(
            amplitude.getOptions(),
            std::move(oneDiagram),
            amplitude.getKinematics());
        try {
            const csl::Expr squared = model.computeSquaredAmplitude(oneAmplitude);
            std::cout << "[native HNL " << label << " diagram " << i
                      << "] PASS\n"
                      << squared << '\n';
        } catch (std::exception const &error) {
            ++failures;
            std::cout << "[native HNL " << label << " diagram " << i
                      << "] FAIL\n"
                      << error.what() << '\n';
        }
    }
    std::cout << "[native HNL " << label << " per-diagram] "
              << (amplitude.size() - failures) << " PASS, "
              << failures << " FAIL\n";
}

void runProcess(
    mty::Model &model,
    std::vector<mty::Insertion> process,
    std::string const &label
)
{
    std::cout << "\n[native HNL " << label << "]\n";
    auto amplitude = model.computeAmplitude(mty::TreeLevel, process);
    std::cout << "[native HNL " << label << "] diagrams: "
              << amplitude.size() << '\n';
    mty::Display(amplitude);
    squarePerDiagram(model, amplitude, label);

    try {
        const csl::Expr squared = model.computeSquaredAmplitude(amplitude);
        std::cout << "[native HNL " << label << " full square] PASS\n"
                  << squared << '\n';
    } catch (std::exception const &error) {
        std::cout << "[native HNL " << label << " full square] FAIL\n"
                  << error.what() << '\n';
    }
}

} // namespace

int main()
{
    using namespace csl;
    using namespace mty;

    Model model;
    model.init();

    Particle electron = diracfermion_s("e- ; e^-", model);
    electron->setSelfConjugate(false);
    electron->setMass(constant_s("Me", float_s(0.000511L)));

    Particle majorana = diracfermion_s("N", model);
    majorana->setSelfConjugate(true);
    majorana->setMass(constant_s("MN", float_s(50.0L)));

    Particle W = vectorboson_s("W+ ; W^+", model);
    W->setSelfConjugate(false);
    W->setMass(constant_s("MW", float_s(80.379L)));

    model.addParticles({electron, majorana, W});

    Expr gw = constant_s("gw", float_s(0.65L));
    Expr UeN = constant_s("UeN", ComplexProperty::Complex);

    Index alpha = DiracIndex();
    Index beta  = DiracIndex();
    Index gammaIndex = DiracIndex();
    Index mu = MinkowskiIndex();

    // Native MARTY charged-current interaction matching the UFO fixture.
    // The W+ side must be written as
    //
    //   (gw / sqrt(2)) UeN^* W+_mu \bar N gamma^mu P_L e
    //
    // and the hermitian conjugate is
    //
    //   (gw / sqrt(2)) UeN W-_mu \bar e gamma^mu P_L N.
    //
    // This orientation is essential for the lepton-number-violating
    // crossings e- W+ -> e+ W- and its conjugate.
    Expr chargedCurrent
        = gw * cc(UeN) / sqrt_s(2)
          * W(mu)
          * cc(majorana(alpha))
          * dirac4.gamma({+mu, alpha, beta})
          * dirac4.P_L({beta, gammaIndex})
          * electron(gammaIndex);

    // true adds the W- hermitian-conjugate interaction.
    model.addLagrangianTerm(chargedCurrent, true);
    model.refresh();

    std::cout << "[native HNL rules]\n";
    mty::Display(model.getFeynmanRules());

    // First validate the two elementary charged-current decays.
    runProcess(
        model,
        {Incoming(majorana), Outgoing(electron), Outgoing(W)},
        "N_to_e-W+");
    runProcess(
        model,
        {Incoming(majorana),
         Outgoing(AntiPart(electron)),
         Outgoing(AntiPart(W))},
        "N_to_e+W-");

    // Same orientation that currently squares successfully after UFO import:
    // e- + W+ -> e+ + W-
    runProcess(
        model,
        {Incoming(electron),
         Incoming(W),
         Outgoing(AntiPart(electron)),
         Outgoing(AntiPart(W))},
        "e-W+_to_e+W-");

    // Conjugate orientation that currently leaves C matrices in the UFO
    // imported amplitude and fails during Dirac trace evaluation:
    // e+ + W- -> e- + W+
    runProcess(
        model,
        {Incoming(AntiPart(electron)),
         Incoming(AntiPart(W)),
         Outgoing(electron),
         Outgoing(W)},
        "e+W-_to_e-W+");

    return 0;
}
