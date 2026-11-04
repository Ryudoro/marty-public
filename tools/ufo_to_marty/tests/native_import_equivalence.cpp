#include "hnl.h"

#include <marty.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <exception>
#include <iomanip>
#include <iostream>
#include <map>
#include <optional>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

namespace {

using namespace csl;
using namespace mty;
using mty::ufo::generated_tests::HNL;

csl::Expr cc(csl::Expr const &expr)
{
    return csl::GetComplexConjugate(expr);
}

using LiteralValues = std::map<std::string, long double>;
using ExternalMasses = std::array<long double, 4>;

long double kallen(long double x, long double y, long double z)
{
    return x * x + y * y + z * z
           - 2.0L * (x * y + x * z + y * z);
}

LiteralValues physicalKinematicPoint(
    ExternalMasses const &masses,
    int point
)
{
    static constexpr std::array<long double, 3> cosTheta{
        -0.55L, 0.10L, 0.65L};

    const long double m1 = masses[0];
    const long double m2 = masses[1];
    const long double m3 = masses[2];
    const long double m4 = masses[3];
    const long double threshold
        = std::max(m1 + m2, m3 + m4);
    const long double scale = std::max(50.0L, threshold);
    const long double sqrtS
        = threshold + (0.8L + 0.35L * point) * scale;
    const long double S = sqrtS * sqrtS;

    const long double m1sq = m1 * m1;
    const long double m2sq = m2 * m2;
    const long double m3sq = m3 * m3;
    const long double m4sq = m4 * m4;

    const long double lambdaIn
        = std::max(0.0L, kallen(S, m1sq, m2sq));
    const long double lambdaOut
        = std::max(0.0L, kallen(S, m3sq, m4sq));
    const long double pIn = std::sqrt(lambdaIn) / (2.0L * sqrtS);
    const long double pOut = std::sqrt(lambdaOut) / (2.0L * sqrtS);

    const long double E1 = (S + m1sq - m2sq) / (2.0L * sqrtS);
    const long double E2 = (S + m2sq - m1sq) / (2.0L * sqrtS);
    const long double E3 = (S + m3sq - m4sq) / (2.0L * sqrtS);
    const long double E4 = (S + m4sq - m3sq) / (2.0L * sqrtS);
    const long double c = cosTheta.at(static_cast<std::size_t>(point));

    return {
        {"s_12", (S - m1sq - m2sq) / 2.0L},
        {"s_13", E1 * E3 - pIn * pOut * c},
        {"s_14", E1 * E4 + pIn * pOut * c},
        {"s_23", E2 * E3 + pIn * pOut * c},
        {"s_24", E2 * E4 - pIn * pOut * c},
        {"s_34", (S - m3sq - m4sq) / 2.0L},
        {"reg_prop", 0.0L},
    };
}

void substituteThroughAbbreviations(
    csl::Expr &expr,
    LiteralValues const &values
)
{
    csl::applyThroughAbbreviations(
        expr,
        [&values](csl::Expr const &sub, bool predicate)
            -> std::optional<csl::Expr> {
            if (sub->getPrimaryType() != csl::PrimaryType::Literal)
                return std::nullopt;
            auto const found = values.find(sub->getName());
            if (found == values.end())
                return std::nullopt;
            if (predicate)
                return sub;
            return csl::float_s(found->second);
        });
}

long double numericalValue(
    csl::Expr const &source,
    ExternalMasses const &masses,
    int point
)
{
    // The full squared amplitude can be very large.  For the equivalence
    // regression we only evaluate small square/interference components.  Work
    // on a private copy, substitute a physical 2->2 point through
    // abbreviations, let MARTY's library evaluator contract indexed products,
    // and only then extract the real numerical value.
    csl::Expr expr = csl::DeepCopy(source);
    substituteThroughAbbreviations(
        expr, physicalKinematicPoint(masses, point));
    expr = csl::Evaluated(expr, csl::eval::abbreviation);
    csl::LibEvalSession::parseExpression(expr, false);
    csl::Evaluate(expr, csl::eval::literal | csl::eval::numerical);
    expr = csl::GetRealPart(expr);
    csl::Evaluate(expr, csl::eval::literal | csl::eval::numerical);
    return expr->evaluateScalar();
}

mty::Amplitude oneDiagramAmplitude(
    mty::Amplitude const &amplitude,
    std::size_t index
)
{
    std::vector<mty::FeynmanDiagram> diagrams{
        amplitude.getDiagrams().at(index)};
    return mty::Amplitude(
        amplitude.getOptions(),
        std::move(diagrams),
        amplitude.getKinematics());
}

struct SquareComponent {
    std::string label;
    csl::Expr expr;
};

std::vector<SquareComponent> squareComponents(
    mty::Model &model,
    mty::Amplitude const &amplitude
)
{
    std::vector<mty::Amplitude> singles;
    singles.reserve(amplitude.size());
    for (std::size_t i = 0; i < amplitude.size(); ++i)
        singles.push_back(oneDiagramAmplitude(amplitude, i));

    std::vector<SquareComponent> components;
    for (std::size_t i = 0; i < singles.size(); ++i) {
        components.push_back({
            "|M" + std::to_string(i) + "|^2",
            model.computeSquaredAmplitude(singles[i])});
    }

    for (std::size_t i = 0; i < singles.size(); ++i) {
        for (std::size_t j = i + 1; j < singles.size(); ++j) {
            csl::Expr cross = model.computeSquaredAmplitude(
                singles[i], singles[j]);
            csl::Expr interference = csl::sum_s({
                cross,
                csl::GetHermitianConjugate(cross, &mty::dirac4)});
            components.push_back({
                "2Re(M" + std::to_string(i) + " M"
                    + std::to_string(j) + "*)",
                std::move(interference)});
        }
    }
    return components;
}

bool compareSquared(
    std::string const &label,
    mty::Model &nativeModel,
    mty::Amplitude const &nativeAmplitude,
    mty::Model &ufoModel,
    mty::Amplitude const &ufoAmplitude,
    std::size_t expectedDiagrams,
    ExternalMasses const &masses
)
{
    std::cout << "\n[native/UFO equivalence] " << label << '\n';
    std::cout << "  diagrams native=" << nativeAmplitude.size()
              << " UFO=" << ufoAmplitude.size() << '\n';

    if (nativeAmplitude.size() != expectedDiagrams
        || ufoAmplitude.size() != expectedDiagrams) {
        std::cout << "  RESULT: FAIL (unexpected diagram count)\n";
        return false;
    }

    std::vector<SquareComponent> nativeComponents;
    std::vector<SquareComponent> ufoComponents;
    try {
        nativeComponents = squareComponents(nativeModel, nativeAmplitude);
        ufoComponents = squareComponents(ufoModel, ufoAmplitude);
    }
    catch (std::exception const &error) {
        std::cout << "  RESULT: FAIL while squaring amplitudes: "
                  << error.what() << '\n';
        return false;
    }

    if (nativeComponents.size() != ufoComponents.size()) {
        std::cout << "  RESULT: FAIL (square-component count differs)\n";
        return false;
    }

    constexpr long double tolerance = 1.0e-9L;
    constexpr long double floor = 1.0e-30L;
    bool ok = true;

    for (int point = 0; point < 3; ++point) {
        long double nativeTotal = 0.0L;
        long double ufoTotal = 0.0L;

        for (std::size_t c = 0; c < nativeComponents.size(); ++c) {
            try {
                const long double nativeValue = numericalValue(
                    nativeComponents[c].expr, masses, point);
                const long double ufoValue = numericalValue(
                    ufoComponents[c].expr, masses, point);

                nativeTotal += nativeValue;
                ufoTotal += ufoValue;

                const long double scale = std::max(
                    {floor, std::abs(nativeValue), std::abs(ufoValue)});
                const long double relative
                    = std::abs(nativeValue - ufoValue) / scale;

                std::cout << std::setprecision(12)
                          << "  point " << point << ' '
                          << nativeComponents[c].label
                          << ": native=" << nativeValue
                          << " UFO=" << ufoValue
                          << " rel=" << relative << '\n';

                if (!std::isfinite(nativeValue)
                    || !std::isfinite(ufoValue)
                    || relative > tolerance) {
                    ok = false;
                }
            }
            catch (std::exception const &error) {
                std::cout << "  point " << point << ' '
                          << nativeComponents[c].label
                          << " FAIL: " << error.what() << '\n';
                ok = false;
            }
        }

        const long double scale = std::max(
            {floor, std::abs(nativeTotal), std::abs(ufoTotal)});
        const long double relative
            = std::abs(nativeTotal - ufoTotal) / scale;
        std::cout << std::setprecision(12)
                  << "  point " << point
                  << " total: native=" << nativeTotal
                  << " UFO=" << ufoTotal
                  << " rel=" << relative << '\n';
        if (!std::isfinite(nativeTotal)
            || !std::isfinite(ufoTotal)
            || relative > tolerance) {
            ok = false;
        }
    }

    std::cout << "  RESULT: " << (ok ? "PASS" : "FAIL") << '\n';
    return ok;
}

template <class ImportedModel>
bool validateUFOModel(std::string const &label, ImportedModel &model)
{
    std::ostringstream diagnostic;
    if (model.validateImportedModel(diagnostic))
        return true;
    std::cout << "[native/UFO equivalence] " << label
              << " imported-model validation failed:\n"
              << diagnostic.str();
    return false;
}

bool testHNL()
{
    Model native;
    native.init();

    Particle electron = diracfermion_s("native_hnl_e", native);
    electron->setSelfConjugate(false);
    electron->setMass(constant_s("native_hnl_Me", float_s(0.000511L)));

    Particle majorana = diracfermion_s("native_N", native);
    majorana->setSelfConjugate(true);
    majorana->setMass(constant_s("native_MN", float_s(50.0L)));
    majorana->setWidth(constant_s("native_WN", float_s(0.001L)));

    Particle W = vectorboson_s("native_W+", native);
    W->setSelfConjugate(false);
    W->setMass(constant_s("native_MW", float_s(80.379L)));

    native.addParticles({electron, majorana, W});

    Expr gw = constant_s("native_gw", float_s(0.65L));
    Expr UeN = constant_s(
        "native_UeN",
        float_s(0.01L) + CSL_I * float_s(0.0L),
        ComplexProperty::Complex);

    Index alpha = DiracIndex();
    Index beta = DiracIndex();
    Index gamma = DiracIndex();
    Index mu = MinkowskiIndex();
    Expr chargedCurrent
        = gw * cc(UeN) / sqrt_s(2) * W(mu) * cc(majorana(alpha))
          * dirac4.gamma({+mu, alpha, beta})
          * dirac4.P_L({beta, gamma}) * electron(gamma);
    native.addLagrangianTerm(chargedCurrent, true);
    native.refresh();

    HNL ufo;
    if (!validateUFOModel("HNL", ufo))
        return false;

    auto nativeLeft = native.computeAmplitude(
        TreeLevel,
        {Incoming(electron),
         Incoming(W),
         Outgoing(AntiPart(electron)),
         Outgoing(AntiPart(W))});
    auto ufoLeft = ufo.computeAmplitude(
        TreeLevel,
        {ufo.getUFOInsertion("e-", true),
         ufo.getUFOInsertion("W+", true),
         ufo.getUFOInsertion("e+", false),
         ufo.getUFOInsertion("W-", false)});

    bool ok = compareSquared(
        "HNL e- W+ -> e+ W-",
        native,
        nativeLeft,
        ufo,
        ufoLeft,
        2,
        {0.000511L, 80.379L, 0.000511L, 80.379L});

    auto nativeRight = native.computeAmplitude(
        TreeLevel,
        {Incoming(AntiPart(electron)),
         Incoming(AntiPart(W)),
         Outgoing(electron),
         Outgoing(W)});
    auto ufoRight = ufo.computeAmplitude(
        TreeLevel,
        {ufo.getUFOInsertion("e+", true),
         ufo.getUFOInsertion("W-", true),
         ufo.getUFOInsertion("e-", false),
         ufo.getUFOInsertion("W+", false)});

    return compareSquared(
               "HNL e+ W- -> e- W+",
               native,
               nativeRight,
               ufo,
               ufoRight,
               2,
               {0.000511L, 80.379L, 0.000511L, 80.379L})
           && ok;
}

} // namespace

int main()
{
    mty::Propagator::Peps->setValue(CSL_0);

    bool ok = true;
    ok = testHNL() && ok;

    std::cout << "\n[native/UFO equivalence] overall: "
              << (ok ? "PASS" : "FAIL") << '\n';
    return ok ? 0 : 1;
}
