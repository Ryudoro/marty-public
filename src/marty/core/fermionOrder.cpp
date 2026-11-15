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

#include "fermionOrder.h"
#include "insertion.h"
#include "mrtError.h"
#include "quantumField.h"
#include <algorithm>
#include <numeric>

namespace mty {

bool ordered(mty::Insertion const &left, mty::Insertion const &right)
{
    auto shouldBeFirst = [](mty::Insertion const &field) {
        return field.isIncomingAntiParticle() || field.isOutgoingParticle();
    };
    const bool leftFirst  = shouldBeFirst(left);
    const bool rightFirst = shouldBeFirst(right);
    if (leftFirst ^ rightFirst) // Standard situation, conjugate on the left
        return leftFirst;
    const bool leftMajorana  = left.getField()->isSelfConjugate();
    const bool rightMajorana = right.getField()->isSelfConjugate();
    if (leftMajorana ^ rightMajorana) // Non-majorana in priority
        return !leftMajorana;

    // If no field is lower than the other there is no order
    return false;
}

std::vector<mty::Insertion const *>
fermionsOf(std::vector<mty::Insertion> const &fields)
{
    std::vector<mty::Insertion const *> qfields;
    qfields.reserve(fields.size());
    for (auto &f : fields) {
        if (f.getField()->isFermionic())
            qfields.push_back(&f);
    }

    return qfields;
}

std::vector<mty::Insertion *> fermionsOf(std::vector<mty::Insertion> &fields)
{
    std::vector<mty::Insertion *> qfields;
    qfields.reserve(fields.size());
    for (auto &f : fields) {
        if (f.getField()->isFermionic())
            qfields.push_back(&f);
    }

    return qfields;
}

// The default pairing is a stable *heuristic*: it chooses the first usable
// partner for each remaining field and orients each pair if possible. It is
// not a Fierz/canonical EFT operator basis. Never mutate a vector through
// an iterator invalidated by erase() (the previous implementation did).
std::vector<int>
defaultFermionOrder(std::vector<mty::Insertion const *> const &fields)
{
    std::vector<int> remaining(fields.size());
    std::iota(remaining.begin(), remaining.end(), 0);
    if (fields.size() % 2 != 0)
        return remaining;

    std::vector<int> result;
    result.reserve(fields.size());
    while (!remaining.empty()) {
        const int first = remaining.front();
        size_t partnerPos = 1;
        // Prefer the existing adjacent pair when it admits an orientation.
        // Otherwise, choose the first remaining compatible partner.
        if (!ordered(*fields[first], *fields[remaining[partnerPos]])
            && !ordered(*fields[remaining[partnerPos]], *fields[first])) {
            for (size_t j = 2; j < remaining.size(); ++j) {
                if (ordered(*fields[first], *fields[remaining[j]])
                    || ordered(*fields[remaining[j]], *fields[first])) {
                    partnerPos = j;
                    break;
                }
            }
        }
        const int second = remaining[partnerPos];
        if (ordered(*fields[second], *fields[first])) {
            result.push_back(second);
            result.push_back(first);
        }
        else {
            result.push_back(first);
            result.push_back(second);
        }
        remaining.erase(remaining.begin() + partnerPos);
        remaining.erase(remaining.begin());
    }
    return result;
}

void applyFermionOrder(std::vector<mty::Insertion> &insertions,
                       std::vector<int> const &     order)
{
    std::vector<mty::Insertion *> fermions = fermionsOf(insertions);
    HEPAssert(fermions.size() == order.size(),
              mty::error::ValueError,
              "Fermion order size does not match the external fermion count: "
                  + std::to_string(order.size()) + " vs "
                  + std::to_string(fermions.size()))
    HEPAssert(order.size() % 2 == 0,
              mty::error::ValueError,
              "Fermion order must contain an even number of entries.")
    auto sortedOrder = order;
    std::sort(sortedOrder.begin(), sortedOrder.end());
    for (size_t i = 0; i < sortedOrder.size(); ++i) {
        HEPAssert(sortedOrder[i] == static_cast<int>(i),
                  mty::error::ValueError,
                  "Fermion order must be a permutation of 0..N-1.")
    }
    for (size_t i = 0; i != order.size() / 2; ++i) {
        const int i1 = order[2 * i];
        const int i2 = order[2 * i + 1];
        HEPAssert(i1 >= 0 && i1 < static_cast<int>(fermions.size()),
                  mty::error::ValueError,
                  "Fermion order index " + std::to_string(i1)
                      + " out of bounds for external fermions (size "
                      + std::to_string(fermions.size()) + ")")
            HEPAssert(i2 >= 0 && i2 < static_cast<int>(fermions.size()),
                      mty::error::ValueError,
                      "Fermion order index " + std::to_string(i2)
                          + " out of bounds for external fermions (size "
                          + std::to_string(fermions.size()) + ")") fermions[i1]
                ->setPartnerShip({i1, i2, true});
        fermions[i2]->setPartnerShip({i2, i1, false});
    }
}

void applyDefaultFermionOrder(std::vector<mty::Insertion> &insertions)
{
    applyFermionOrder(insertions, defaultFermionOrder(insertions));
}
} // namespace mty
