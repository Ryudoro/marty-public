// This file is part of MARTY.
//
// MARTY is free software: you can redistribute it and/or modify
// it under the terms of the GNU General Public License as published by
// the Free Software Foundation, either version 3 of the License, or
// (at your option) any later version.
//
// MARTY is distributed in the hope that it will be useful,
// but WITHOUT ANY WARRANTY; without even the implied warranty of
// MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
// GNU General Public License for more details.
//
// You should have received a copy of the GNU General Public License
// along with MARTY. If not, see <https://www.gnu.org/licenses/>.

#include "feynOptions.h"
#include "feynmanDiagram.h"
#include "feynmanRule.h"
#include <algorithm>

namespace mty {

FeynOptions::FeynOptions()
{
    loopOrder = std::make_shared<int>();
    initDefaultFilters();
}

FeynOptions::FeynOptions(FeynOptions const &other) : FeynOptions()
{
    *this = other;
}

FeynOptions &FeynOptions::operator=(FeynOptions const &other)
{
    if (this == &other)
        return *this;

    // Prepare user callbacks before changing the destination. A throwing copy
    // must not leave the destination with predicates bound to the source.
    auto newDiagramFilters = other.dfilters;
    bindDefaultDiagramFilters(newDiagramFilters);
    auto newLagrangianFilters = other.lfilters;
    auto newFermionOrder = other.fermionOrder;

    orderInsertions = other.orderInsertions;
    excludeExternalLegCorrections = other.excludeExternalLegCorrections;
    orderExternalFermions = other.orderExternalFermions;
    simplifyAmplitudes = other.simplifyAmplitudes;
    discardLowerOrders = other.discardLowerOrders;
    verboseAmplitude = other.verboseAmplitude;
    partialCalculation = other.partialCalculation;
    feynRuleCalculation = other.feynRuleCalculation;
    // Preserve the existing shared loop-order contract of partial amplitudes.
    loopOrder = other.loopOrder;
    expansionOrder = other.expansionOrder;
    topology = other.topology;
    fermionOrder = std::move(newFermionOrder);
    lfilters = std::move(newLagrangianFilters);
    dfilters = std::move(newDiagramFilters);
    wilsonOperatorCoefficient = other.wilsonOperatorCoefficient;
    wilsonOperatorBasis = other.wilsonOperatorBasis;
    return *this;
}

void FeynOptions::setLoopOrder(int t_loopOrder, int nExternalLegs)
{
    *loopOrder     = t_loopOrder;
    expansionOrder = 2 * (*loopOrder - 1) + nExternalLegs;
}

void FeynOptions::setTopology(int t_topology)
{
    topology = t_topology;
}

void FeynOptions::setFermionOrder(std::vector<int> const &order)
{
    fermionOrder = order;
}

void FeynOptions::setWilsonOperatorCoefficient(csl::Expr const &factor)
{
    wilsonOperatorCoefficient = csl::DeepCopy(factor);
}

void FeynOptions::setWilsonOperatorBasis(OperatorBasis basis)
{
    wilsonOperatorBasis = basis;
}

void FeynOptions::setFeynmanRuleMode()
{
    *loopOrder          = 0;
    expansionOrder      = 1;
    feynRuleCalculation = true;
    verboseAmplitude    = false;
}

std::vector<FeynmanRule const *>
FeynOptions::applyFilters(std::vector<FeynmanRule> const &lagrangian) const
{
    std::vector<FeynmanRule const *> filtered(lagrangian.size());
    for (size_t i = 0; i != lagrangian.size(); ++i)
        filtered[i] = &lagrangian[i];
    applyFilters(filtered, [=](FeynmanRule const *term) {
        return std::any_of(
            begin(lfilters), end(lfilters), [&](LagrangianFilter const &f) {
                return !f(*term->getInteractionTerm());
            });
    });
    return filtered;
}

void FeynOptions::applyFilters(
    std::vector<Lagrangian::TermType> &lagrangian) const
{
    applyFilters(lagrangian, [=](Lagrangian::TermType const &term) {
        return std::any_of(
            begin(lfilters), end(lfilters), [&](LagrangianFilter const &f) {
                return !f(*term);
            });
    });
}

bool FeynOptions::passFilters(FeynmanDiagram const &diagram) const
{
    const size_t lastFilter
        = (!partialCalculation) ? dfilters.size() : nDefaultDiagramFilters;
    return std::all_of(begin(dfilters),
                       begin(dfilters) + lastFilter,
                       [&](DiagramFilter const &d) { return d(diagram); });
}

void FeynOptions::applyFilters(std::vector<FeynmanDiagram> &diagrams,
                               bool                         forceFilters) const
{
    const size_t lastFilter = (forceFilters || !partialCalculation)
                                  ? dfilters.size()
                                  : nDefaultDiagramFilters;
    applyFilters(diagrams, [=](FeynmanDiagram const &diagram) {
        return std::any_of(
            begin(dfilters),
            begin(dfilters) + lastFilter,
            [&](DiagramFilter const &d) { return !d(diagram); });
    });
}

void FeynOptions::resetFilters()
{
    lfilters.clear();
    dfilters.clear();
    initDefaultFilters();
}

void FeynOptions::addLagrangianFilters(
    std::initializer_list<LagrangianFilter> filters)
{
    for (auto const &f : filters) {
        lfilters.push_back(f);
    }
}

void FeynOptions::addDiagramFilters(
    std::initializer_list<DiagramFilter> filters)
{
    for (auto const &f : filters) {
        dfilters.push_back(f);
    }
}

void FeynOptions::initDefaultFilters()
{
    addLagrangianFilter([](InteractionTerm const &term) {
        for (const auto &field : term.getContent())
            if (!field.getQuantumParent()->isEnabledInDiagrams())
                return false;
        return true;
    });
    dfilters.resize(2);
    bindDefaultDiagramFilters(dfilters);
}

void FeynOptions::bindDefaultDiagramFilters(std::vector<DiagramFilter> &filters)
{
    filters[0] = [this](FeynmanDiagram const &diagram) {
        if (diagram.getNLoops() != *loopOrder) {
            if (*loopOrder < diagram.getNLoops())
                return false;
            return discardLowerOrders;
        }
        return true;
    };
    filters[1] = [this](FeynmanDiagram const &diagram) {
        if (excludeExternalLegCorrections
            && diagram.hasExternalLegCorrections()) {
            return false;
        }
        return true;
    };
}

} // namespace mty
