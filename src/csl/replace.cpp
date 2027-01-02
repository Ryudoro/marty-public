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

#include "replace.h"
#include "abreviation.h"
#include "algo.h"
#include "error.h"
#include "indicial.h"
#include "options.h"
#include "space.h"
#include "interface.h"
#include "support.h"
#include "utils.h"

namespace csl {

///////////////////////////////////////////////////
// Expression replacements
///////////////////////////////////////////////////

void Replace(csl::Expr &expr, csl::Expr const &from, csl::Expr const &to)
{
    Replace(expr, std::vector<csl::Expr>{from}, std::vector<csl::Expr>{to});
}

void Replace(csl::Expr &expr, csl::Parent const &from, csl::Parent const &to)
{
    csl::Replace(
        expr, std::vector<csl::Parent>{from}, std::vector<csl::Parent>{to});
}

void Replace(csl::Expr         &expr,
             csl::Parent const &from,
             csl::Expr const   &to_init)
{
    csl::Replace(
        expr, std::vector<csl::Parent>{from}, std::vector<csl::Expr>{to_init});
}

void Replace(csl::Expr                      &expr,
             std::vector<csl::Parent> const &from,
             std::vector<csl::Parent> const &to)
{
    if (from.empty())
        return;
    CSL_ASSERT_SPEC(from.size() == to.size(),
                    CSLError::ValueError,
                    "Expecting vectors of the same size, vectors of size "
                        + toString(from.size()) + " and " + toString(to.size())
                        + " given.")
    csl::WeakDeepCopy(expr);
    applyThroughAbbreviations(
        expr, [&](csl::Expr const &sub, bool isPredicate) {
            return tensorReplacement(sub, from, to, isPredicate);
        });
}

void Replace(csl::Expr                    &expr,
             std::vector<csl::Expr> const &from,
             std::vector<csl::Expr> const &to)
{
    if (from.empty())
        return;
    CSL_ASSERT_SPEC(from.size() == to.size(),
                    CSLError::ValueError,
                    "Expecting vectors of the same size, vectors of size "
                        + toString(from.size()) + " and " + toString(to.size())
                        + " given.")
    if (from[0]->getFreeIndexStructure().size() > 0) {
        ReplaceIndicial(expr, from, to);
        return;
    }
    csl::WeakDeepCopy(expr);
    auto conditionalCC = [&](csl::Expr const &sub) {
        if (sub->isComplexConjugate())
            return CSL_UNDEF;
        return csl::GetComplexConjugate(sub);
    };
    std::vector<csl::Expr> ccFrom(from.size());
    std::transform(from.begin(), from.end(), ccFrom.begin(), conditionalCC);
    applyThroughAbbreviations(
        expr, [&](csl::Expr const &sub, bool isPredicate) {
            return scalarReplacement(sub, from, ccFrom, to, isPredicate);
        });
}

void ReplaceIndicial(csl::Expr                    &expr,
                     std::vector<csl::Expr> const &from,
                     std::vector<csl::Expr> const &to)
{
    if (from.empty())
        return;
    CSL_ASSERT_SPEC(from.size() == to.size(),
                    CSLError::ValueError,
                    "Expecting vectors of the same size, vectors of size "
                        + toString(from.size()) + " and " + toString(to.size())
                        + " given.")
    csl::WeakDeepCopy(expr);

    // Getting parents from from
    std::vector<csl::Parent_info> parentFrom(from.size());
    std::transform(
        from.begin(),
        from.end(),
        parentFrom.begin(),
        [&](csl::Expr const &sub) { return sub->getParent_info(); });

    // Asserting the correctness of replacements
    for (size_t i = 0; i != from.size(); ++i) {
        CSL_ASSERT_SPEC(parentFrom[i],
                        CSLError::TypeError,
                        "Expected indicial tensor in replace, "
                            + toString(expr) + " given.");
        CSL_ASSERT_SPEC(from[i]->getFreeIndexStructure()
                            == to[i]->getFreeIndexStructure(),
                        CSLError::ValueError,
                        "Expected same index structures in replace for "
                            + toString(from[i]) + " and " + toString(to[i]));
    }

    applyThroughAbbreviations(
        expr, [&](csl::Expr const &sub, bool isPredicate) {
            return indicialReplacement(sub, from, parentFrom, to, isPredicate);
        });
}

void Replace(csl::Expr                      &expr,
             std::vector<csl::Parent> const &from,
             std::vector<csl::Expr> const   &to_init,
             bool                            refresh)
{
    if (from.empty())
        return;
    CSL_ASSERT_SPEC(from.size() == to_init.size(),
                    CSLError::ValueError,
                    "Expecting vectors of the same size, vectors of size "
                        + toString(from.size()) + " and "
                        + toString(to_init.size()) + " given.")
    // Getting copies with dummy indices reset from to_init
    csl::WeakDeepCopy(expr);
    std::vector<csl::Expr> to(to_init.size());
    std::transform(to_init.begin(),
                   to_init.end(),
                   to.begin(),
                   [&](csl::Expr const &expr) {
                       csl::Expr cpy = csl::DeepCopy(expr);
                       csl::ResetDummyIndices(cpy);
                       csl::DeepRefresh(cpy);
                       return cpy;
                   });

    ResetDummyIndices(expr);

    applyThroughAbbreviations(
        expr, [&](csl::Expr const &sub, bool isPredicate) {
            return tensorExpressionReplacement(sub, from, to, isPredicate);
        });
    if (refresh)
        csl::DeepRefresh(expr);
}

///////////////////////////////////////////////////
// Index replacements
///////////////////////////////////////////////////

csl::Expr Replaced(csl::Expr const  &expr,
                   csl::Index const &from,
                   csl::Index const &to,
                   bool              refresh)
{
    return expr->replaceIndex(from, to, refresh).value_or(expr);
}

csl::Expr Replaced(csl::Expr const               &expr,
                   std::vector<csl::Index> const &from,
                   std::vector<csl::Index> const &to,
                   bool                           refresh)
{
    // A literal identity on a complete local signed dummy pair is a no-op.
    // In permissive mode, independently renaming the two equal labels via
    // intermediates can otherwise collapse their opposite variances.
    if (csl::option::permissiveCovariantIndices && from.size() == 2
        && to.size() == 2 && expr
        && (expr->getType() == csl::Type::TensorElement
            || expr->getType() == csl::Type::TensorFieldElement)) {
        auto sameLabel = [](Index const &a, Index const &b) {
            return a.getType() != cslIndex::Fixed
                   && b.getType() != cslIndex::Fixed
                   && a.getSpace() == b.getSpace() && a.getID() == b.getID()
                   && a.getName() == b.getName();
        };
        auto signedDummy = [](Index const &i) {
            return i.getType() == cslIndex::Dummy && i.getSpace()
                   && i.getSpace()->getSignedIndex();
        };
        if (signedDummy(from[0]) && signedDummy(from[1])
            && signedDummy(to[0]) && signedDummy(to[1])
            && sameLabel(from[0], from[1])
            && from[0].getSign() != from[1].getSign()
            && sameLabel(from[0], to[0]) && sameLabel(from[1], to[1])
            && from[0].getSign() == to[0].getSign()
            && from[1].getSign() == to[1].getSign()) {
            size_t positive = 0, negative = 0;
            bool isolated = true;
            for (const auto &slot : expr->getIndexStructureView()) {
                if (!sameLabel(slot, from[0]))
                    continue;
                if (!signedDummy(slot)) {
                    isolated = false;
                    break;
                }
                if (slot.getSign())
                    ++positive;
                else
                    ++negative;
            }
            if (isolated && positive == 1 && negative == 1)
                return expr;
        }
    }
    // A local signed dummy pair must retain opposite variances when a
    // singleton public request targets the same label. Literal identity
    // needs no intermediate; the return hop uses the scalar rename route.
    if (csl::option::permissiveCovariantIndices && from.size() == 1
        && to.size() == 1 && expr
        && (expr->getType() == csl::Type::TensorElement
            || expr->getType() == csl::Type::TensorFieldElement)
        && from[0].getType() == cslIndex::Dummy
        && to[0].getType() == cslIndex::Dummy
        && from[0].getSpace() && from[0].getSpace()->getSignedIndex()
        && from[0].exactMatch(to[0])) {
        size_t positive = 0, negative = 0;
        bool isolated = true;
        for (const auto &slot : expr->getIndexStructureView()) {
            if (slot.getType() == cslIndex::Fixed
                || slot.getSpace() != from[0].getSpace()
                || slot.getID() != from[0].getID()
                || slot.getName() != from[0].getName())
                continue;
            if (slot.getType() != cslIndex::Dummy) {
                isolated = false;
                break;
            }
            if (slot.getSign())
                ++positive;
            else
                ++negative;
        }
        if (isolated && positive == 1 && negative == 1) {
            if (from[0].getSign() == to[0].getSign())
                return expr;
            const auto intermediate = from[0].rename();
            return csl::Replaced(
                csl::Replaced(expr, from, std::vector<Index>{intermediate}, refresh),
                intermediate, to[0], refresh);
        }
    }
    // A literal, disjoint free-index identity is not a collision for an
    // isolated fresh signed dummy pair. Keep the two explicit pair rules
    // together instead of renaming every rule through independent labels.
    if (csl::option::permissiveCovariantIndices && from.size() == 3
        && to.size() == 3 && expr
        && (expr->getType() == csl::Type::TensorElement
            || expr->getType() == csl::Type::TensorFieldElement)) {
        auto sameLabel = [](Index const &a, Index const &b) {
            return a.getType() != cslIndex::Fixed
                   && b.getType() != cslIndex::Fixed
                   && a.getSpace() == b.getSpace()
                   && a.getID() == b.getID() && a.getName() == b.getName();
        };
        auto isPair = [&](Index const &a, Index const &b) {
            return a.getType() == cslIndex::Dummy
                   && b.getType() == cslIndex::Dummy
                   && a.getSpace() && a.getSpace()->getSignedIndex()
                   && sameLabel(a, b) && a.getSign() != b.getSign();
        };
        for (size_t t = 0; t < 3; ++t) {
            const size_t a = t == 0 ? 1 : 0, b = t == 2 ? 1 : 2;
            const auto &key = from[a], &dest = to[a];
            const auto &spectator = from[t], &identity = to[t];
            if (!isPair(key, from[b]) || !isPair(dest, to[b])
                || key.getSpace() != dest.getSpace() || sameLabel(key, dest)
                || spectator.getType() != cslIndex::Free
                || identity.getType() != cslIndex::Free
                || spectator.getSpace() != key.getSpace()
                || !sameLabel(spectator, identity)
                || spectator.getSign() != identity.getSign()
                || sameLabel(spectator, key) || sameLabel(spectator, dest))
                continue;
            size_t positive = 0, negative = 0, freeCount = 0;
            bool isolated = true;
            for (const auto &slot : expr->getIndexStructureView()) {
                if (sameLabel(slot, dest)) {
                    isolated = false;
                    break;
                }
                if (sameLabel(slot, key)) {
                    if (slot.getType() != cslIndex::Dummy) {
                        isolated = false;
                        break;
                    }
                    if (slot.getSign())
                        ++positive;
                    else
                        ++negative;
                }
                if (sameLabel(slot, spectator)) {
                    if (slot.getType() != cslIndex::Free
                        || slot.getSign() != spectator.getSign()) {
                        isolated = false;
                        break;
                    }
                    ++freeCount;
                }
            }
            if (isolated && positive == 1 && negative == 1 && freeCount == 1)
                return csl::Replaced(expr,
                                     std::vector<Index>{from[a], from[b]},
                                     std::vector<Index>{to[a], to[b]},
                                     refresh);
        }
    }
    // A reciprocal local signed dummy exchange must pass through one
    // shared fresh label, not two independent labels. Keep any independent
    // free rule separate and refresh only on the last hop.
    if (csl::option::permissiveCovariantIndices && from.size() == to.size()
        && (from.size() == 2 || from.size() == 3) && expr
        && (expr->getType() == csl::Type::TensorElement
            || expr->getType() == csl::Type::TensorFieldElement)) {
        auto sameLabel = [](Index const &a, Index const &b) {
            return a.getType() != cslIndex::Fixed
                   && b.getType() != cslIndex::Fixed
                   && a.getSpace() == b.getSpace() && a.getID() == b.getID()
                   && a.getName() == b.getName();
        };
        auto signedDummy = [](Index const &i) {
            return i.getType() == cslIndex::Dummy && !i.getFree()
                   && i.getSpace() && i.getSpace()->getSignedIndex();
        };
        const size_t n = from.size();
        for (size_t t = 0; t < (n == 2 ? 1u : n); ++t) {
            const size_t a = n == 2 || t != 0 ? 0 : 1;
            const size_t b = n == 2 || t == 2 ? 1 : 2;
            if (!signedDummy(from[a]) || !signedDummy(from[b])
                || !signedDummy(to[a]) || !signedDummy(to[b])
                || !sameLabel(from[a], from[b])
                || !sameLabel(from[a], to[a]) || !sameLabel(from[b], to[b])
                || from[a].getSign() == from[b].getSign()
                || from[a].getSign() == to[a].getSign()
                || from[b].getSign() == to[b].getSign())
                continue;
            const bool third = n == 3;
            const bool identity = third && sameLabel(from[t], to[t]);
            if (third
                && (from[t].getType() != cslIndex::Free || !from[t].getFree()
                    || to[t].getType() != cslIndex::Free || !to[t].getFree()
                    || !from[t].getSpace()
                    || from[t].getSpace() != to[t].getSpace()
                    || !from[t].getSpace()->getSignedIndex()
                    || from[t].getSign() != to[t].getSign()
                    || sameLabel(from[t], from[a]) || sameLabel(to[t], from[a])))
                continue;
            size_t positive = 0, negative = 0, freeCount = 0;
            bool isolated = true;
            for (const auto &slot : expr->getIndexStructureView()) {
                if (sameLabel(slot, from[a])) {
                    if (!signedDummy(slot)) {
                        isolated = false;
                        break;
                    }
                    if (slot.getSign())
                        ++positive;
                    else
                        ++negative;
                }
                if (third && sameLabel(slot, from[t])) {
                    if (slot.getType() != cslIndex::Free || !slot.getFree()
                        || slot.getSign() != from[t].getSign()) {
                        isolated = false;
                        break;
                    }
                    ++freeCount;
                }
                if (third && !identity && sameLabel(slot, to[t])) {
                    isolated = false;
                    break;
                }
            }
            if (!isolated || positive != 1 || negative != 1
                || (third && freeCount != 1))
                continue;
            const auto intermediate = from[a].rename();
            if (!signedDummy(intermediate)
                || intermediate.getSign() != from[a].getSign()
                || sameLabel(intermediate, from[a])
                || (third && (sameLabel(intermediate, from[t])
                              || sameLabel(intermediate, to[t]))))
                continue;
            for (const auto &slot : expr->getIndexStructureView())
                if (sameLabel(slot, intermediate)) {
                    isolated = false;
                    break;
                }
            if (!isolated)
                continue;
            const std::vector<Index> keys{from[a], from[b]};
            const std::vector<Index> middle{intermediate, intermediate.getFlipped()};
            const std::vector<Index> dest{to[a], to[b]};
            auto result = csl::Replaced(expr, keys, middle, false);
            result = csl::Replaced(result, middle, dest,
                                   refresh && (!third || identity));
            if (third && !identity)
                result = csl::Replaced(result, std::vector<Index>{from[t]},
                                       std::vector<Index>{to[t]}, refresh);
            return result;
        }
    }
    // For an isolated strict signed dummy pair, a same-label sign-only
    // singleton is an exchange, not a renaming through fresh intermediates.
    if (!csl::option::permissiveCovariantIndices && from.size() == 1
        && to.size() == 1 && expr
        && (expr->getType() == csl::Type::TensorElement
            || expr->getType() == csl::Type::TensorFieldElement)) {
        const auto &key = from[0], &dest = to[0];
        if (key.getType() == cslIndex::Dummy && !key.getFree()
            && dest.getType() == cslIndex::Dummy && !dest.getFree()
            && key.getSpace() && key.getSpace()->getSignedIndex()
            && key.compareWithoutSign(dest) && key.getSign() != dest.getSign()) {
            size_t positive = 0, negative = 0;
            bool isolated = true;
            for (const auto &slot : expr->getIndexStructureView()) {
                if (slot.getType() == cslIndex::Fixed
                    || slot.getSpace() != key.getSpace()
                    || slot.getID() != key.getID()
                    || slot.getName() != key.getName())
                    continue;
                if (slot.getType() != cslIndex::Dummy || slot.getFree()) {
                    isolated = false;
                    break;
                }
                if (slot.getSign())
                    ++positive;
                else
                    ++negative;
            }
            if (isolated && positive == 1 && negative == 1)
                return expr->replaceIndices(from, to, refresh).value_or(expr);
        }
    }
    // A disjoint literal unsigned free identity must not send an otherwise
    // fresh signed dummy pair and independent fixed rule through separate
    // intermediate labels. The local replacement validates the whole
    // original request and preserves the explicit signed pair variances.
    if (csl::option::permissiveCovariantIndices && from.size() == 4
        && to.size() == 4 && expr
        && (expr->getType() == csl::Type::TensorElement
            || expr->getType() == csl::Type::TensorFieldElement)) {
        auto sameLabel = [](Index const &a, Index const &b) {
            return a.getType() != cslIndex::Fixed
                   && b.getType() != cslIndex::Fixed
                   && a.getSpace() == b.getSpace() && a.getID() == b.getID()
                   && a.getName() == b.getName();
        };
        auto signedDummy = [](Index const &i) {
            return i.getType() == cslIndex::Dummy && !i.getFree()
                   && i.getSpace() && i.getSpace()->getSignedIndex();
        };
        auto unsignedFree = [](Index const &i) {
            return i.getType() == cslIndex::Free && i.getFree()
                   && i.getSpace() && !i.getSpace()->getSignedIndex()
                   && i.getSign();
        };
        auto fixed = [](Index const &i) {
            return i.getType() == cslIndex::Fixed && i.getSpace()
                   && !i.getSpace()->getSignedIndex() && i.getID() == 0
                   && i.getSign() && i.getValue() < i.getSpace()->getDim();
        };
        const size_t n = from.size();
        size_t pair[2] = {n, n}, np = 0, identity = n, component = n;
        bool valid = true;
        for (size_t r = 0; r < n; ++r) {
            const auto &key = from[r], &dest = to[r];
            if (signedDummy(key) && signedDummy(dest)
                && key.getSpace() == dest.getSpace()
                && !sameLabel(key, dest) && np < 2)
                pair[np++] = r;
            else if (unsignedFree(key) && unsignedFree(dest)
                     && sameLabel(key, dest) && identity == n)
                identity = r;
            else if (fixed(key) && fixed(dest)
                     && key.getSpace() == dest.getSpace()
                     && !key.exactMatch(dest) && component == n)
                component = r;
            else
                valid = false;
        }
        if (valid && np == 2 && identity != n && component != n
            && sameLabel(from[pair[0]], from[pair[1]])
            && sameLabel(to[pair[0]], to[pair[1]])
            && from[pair[0]].getSign() != from[pair[1]].getSign()
            && to[pair[0]].getSign() != to[pair[1]].getSign()
            && from[identity].getSpace() != from[component].getSpace()) {
            size_t positive = 0, negative = 0, freeCount = 0, fixedCount = 0;
            for (const auto &slot : expr->getIndexStructureView()) {
                if (sameLabel(slot, to[pair[0]])
                    || slot.exactMatch(to[component]))
                    valid = false;
                if (sameLabel(slot, from[pair[0]])) {
                    if (!signedDummy(slot))
                        valid = false;
                    else if (slot.getSign())
                        ++positive;
                    else
                        ++negative;
                }
                if (sameLabel(slot, from[identity])) {
                    if (!unsignedFree(slot))
                        valid = false;
                    ++freeCount;
                }
                if (slot.exactMatch(from[component])) {
                    if (!fixed(slot))
                        valid = false;
                    ++fixedCount;
                }
            }
            if (valid && positive == 1 && negative == 1 && freeCount == 1
                && fixedCount == 1)
                return expr->replaceIndices(from, to, refresh).value_or(expr);
        }
    }
    // An unsigned one-way chain in a separate space must not send a
    // complete signed dummy pair through distinct intermediate labels.
    if (csl::option::permissiveCovariantIndices && from.size()==4
        && to.size()==4 && expr
        && (expr->getType()==csl::Type::TensorElement
            || expr->getType()==csl::Type::TensorFieldElement)) {
        auto classify = [&](auto const &slots) {
            auto same = [](Index const &a, Index const &b) {
                return a.getType() != cslIndex::Fixed
                       && b.getType() != cslIndex::Fixed
                       && a.getSpace() == b.getSpace()
                       && a.getID() == b.getID() && a.getName() == b.getName();
            };
            auto pairIndex = [](Index const &i) {
                return i.getSpace() && i.getSpace()->getSignedIndex()
                       && i.getType() == cslIndex::Dummy && !i.getFree();
            };
            auto freeIndex = [](Index const &i) {
                return i.getSpace() && !i.getSpace()->getSignedIndex()
                       && i.getType() == cslIndex::Free && i.getFree()
                       && i.getSign();
            };
            auto dummyIndex = [](Index const &i) {
                return i.getSpace() && !i.getSpace()->getSignedIndex()
                       && i.getType() == cslIndex::Dummy && !i.getFree()
                       && i.getSign();
            };
            auto fixedIndex = [](Index const &i) {
                return i.getSpace() && !i.getSpace()->getSignedIndex()
                       && i.getType() == cslIndex::Fixed && i.getID() == 0
                       && i.getSign() && i.getValue() < i.getSpace()->getDim();
            };
            const size_t n = 4;
            size_t pair[2] = {n,n}, aux[2] = {n,n}, np=0, na=0;
            for (size_t r=0; r<n; ++r) {
                const auto &k = from[r], &d = to[r];
                if (!k.getSpace() || k.getSpace()!=d.getSpace())
                    return 0;
                if (pairIndex(k) && pairIndex(d) && !same(k,d) && np<2)
                    pair[np++]=r;
                else if (na<2)
                    aux[na++]=r;
                else
                    return 0;
            }
            if (np!=2 || na!=2)
                return 0;
            const auto &p=from[pair[0]], &pd=to[pair[0]];
            if (!same(p,from[pair[1]]) || !same(pd,to[pair[1]])
                || p.getSign()==from[pair[1]].getSign()
                || pd.getSign()==to[pair[1]].getSign())
                return 0;
            size_t pos=0, neg=0;
            for (auto const &s:slots) {
                if (same(s,pd))
                    return 0;
                if (same(s,p)) {
                    if (!pairIndex(s))
                        return 0;
                    if (s.getSign())
                        ++pos;
                    else
                        ++neg;
                }
            }
            if (pos!=1 || neg!=1)
                return 0;
            const auto countFree = [&](Index const &label) -> size_t {
                size_t count=0;
                for (auto const &s:slots)
                    if (same(s,label)) {
                        if (!freeIndex(s))
                            return slots.size()+1;
                        ++count;
                    }
                return count;
            };
            const auto &a=from[aux[0]], &ad=to[aux[0]];
            const auto &b=from[aux[1]], &bd=to[aux[1]];
            if (a.getSpace()==p.getSpace() || b.getSpace()==p.getSpace())
                return 0;
            if (freeIndex(a) && freeIndex(ad) && freeIndex(b)
                && freeIndex(bd) && a.getSpace()==b.getSpace()
                && !same(a,b) && !same(a,ad) && !same(b,bd)
                && countFree(a)==1 && countFree(b)==1) {
                // Both rules consume distinct existing free labels. A collision
                // contracts only on refresh; a one-way chain is simultaneous.
                if (same(ad,bd) && countFree(ad)==0)
                    return 2;
                const bool ab=same(ad,b), ba=same(bd,a);
                if (ab!=ba && countFree(ad)==size_t(ab)
                    && countFree(bd)==size_t(ba))
                    return 3;
                return 0;
            }
            for (size_t j=0;j<2;++j) {
                const auto &f=from[aux[j]], &fd=to[aux[j]];
                const auto &x=from[aux[1-j]], &xd=to[aux[1-j]];
                if (!fixedIndex(x) || !fixedIndex(xd)
                    || x.exactMatch(xd) || f.getSpace()==x.getSpace()
                    || same(f,fd))
                    continue;
                size_t xc=0;
                for (auto const &s:slots) {
                    if (s.exactMatch(xd))
                        return 0;
                    if (s.exactMatch(x)) {
                        if (!fixedIndex(s))
                            return 0;
                        ++xc;
                    }
                }
                if (xc!=1 || countFree(f)!=1)
                    continue;
                if (freeIndex(f) && freeIndex(fd) && countFree(fd)==1)
                    return 1;
                // The dummy key has no exact match: the single free slot
                // of that label stays untouched; only the real pair is fixed.
                if (dummyIndex(f) && dummyIndex(fd) && countFree(fd)==0)
                    return 4;
            }
            return 0;
        };
        if (classify(expr->getIndexStructureView())==3)
            return expr->replaceIndices(from,to,refresh).value_or(expr);
    }
    bool commonIndex
        = std::any_of(begin(from), end(from), [&to](csl::Index const &i) {
              return i.getType() != cslIndex::Fixed
                     && end(to) != std::find(begin(to), end(to), i);
          });
    if (commonIndex) {
        // If a common index exists between from and to, we first
        // pass through an intermediate step with intermediate indices
        std::vector<csl::Index> intermediate(from);
        for (auto &i : intermediate)
            i = i.rename();
        auto const &interm = intermediate;
        return csl::Replaced(
            csl::Replaced(expr, from, interm, refresh), interm, to, refresh);
    }
    return expr->replaceIndices(from, to, refresh).value_or(expr);
}

csl::Expr Replaced(csl::Expr const           &expr,
                   csl::IndexStructure const &from,
                   csl::IndexStructure const &to,
                   bool                       refresh)
{
    return csl::Replaced(expr, from.getIndex(), to.getIndex(), refresh);
}

///////////////////////////////////////////////////
// Abbreviation treatment
///////////////////////////////////////////////////

bool hasWeakDependency(csl::Expr const                              &expr,
                       std::function<bool(csl::Expr const &)> const &predicate)
{
    return csl::AnyOfNodes(expr, [&](csl::Expr const &sub) {
        if (predicate(sub))
            return true;
        csl::Parent_info parent = sub->getParent_info();
        if (parent && parent->isAnAbbreviation()) {
            csl::Expr const &encaps = parent->getEncapsulated();
            return hasWeakDependency(encaps, predicate);
        }
        return false;
    });
}

void applyThroughAbbreviations(csl::Expr &expr, replacementRule const &rule)
{
    const auto predicate = ruleToPredicate(rule);
    csl::Transform(expr, [&](csl::Expr &sub) {
        if (auto opt = rule(sub, false); opt) {
            sub = opt.value();
            return true;
        }
        csl::Parent_info parent = sub->getParent_info();
        if (parent && parent->isAnAbbreviation()) {
            if (hasWeakDependency(sub, predicate)) {
                std::string const &name = parent->getBaseName();
                csl::Expr encaps = parent->getExactEncapsulated(sub.get());
                applyThroughAbbreviations(encaps, rule);
                sub = csl::Abbrev::makeAbbreviation(name, encaps);
                return true;
            }
        }
        return false;
    });
}

///////////////////////////////////////////////////
// Replacement rules
///////////////////////////////////////////////////

std::optional<csl::Expr>
scalarReplacement(csl::Expr const              &expr,
                  std::vector<csl::Expr> const &from,
                  std::vector<csl::Expr> const &ccFrom,
                  std::vector<csl::Expr> const &to,
                  bool                          isPredicate)
{
    auto posF = find(begin(from), end(from), expr);
    if (posF != end(from)) {
        if (isPredicate)
            return CSL_UNDEF;
        return to[std::distance(begin(from), posF)];
    }
    auto posCCF = find(begin(ccFrom), end(ccFrom), expr);
    if (posCCF != end(ccFrom)) {
        if (isPredicate)
            return CSL_UNDEF;
        return csl::GetComplexConjugate(
            to[std::distance(begin(ccFrom), posCCF)]);
    }
    if (csl::IsPow(expr)) {
        const auto &arg = expr[0];
        auto        pos
            = std::find_if(begin(from), end(from), [&](csl::Expr const &f) {
                  return csl::IsPow(f) && f[0] == arg;
              });
        if (pos != end(from)) {
            const csl::Expr ratio = expr[1] / (*pos)[1];
            const size_t    i     = std::distance(begin(from), pos);
            if (ratio->isInteger() && ratio->evaluateScalar() > 0) {
                if (isPredicate)
                    return CSL_UNDEF;
                return csl::pow_s(to[i], ratio);
            }
        }
    }
    return std::nullopt;
}

std::optional<csl::Expr>
indicialReplacement(csl::Expr const                     &expr,
                    std::vector<csl::Expr> const        &from,
                    std::vector<csl::Parent_info> const &parentFrom,
                    std::vector<csl::Expr> const        &to,
                    bool                                 isPredicate)
{
    auto parent = expr->getParent_info();
    auto posF   = end(parentFrom);
    for (size_t i = 0; i != from.size(); ++i) {
        if (parent != parentFrom[i])
            continue;
        // If replacement from complex conjugate, expr must also be
        if (from[i]->isComplexConjugate() && !expr->isComplexConjugate())
            continue;
        posF = begin(parentFrom) + i;
        break;
    }
    if (posF != end(parentFrom)) {
        if (isPredicate)
            return CSL_UNDEF;
        const size_t     i   = std::distance(begin(parentFrom), posF);
        csl::Expr const &res = to[i];
        if (res == CSL_0)
            return CSL_0;
        IndexStructure structureToSave = expr->getIndexStructure();
        Expr           newSub          = csl::DeepCopy(res);
        RenameIndices(newSub);
        if (expr->isComplexConjugate() != from[i]->isComplexConjugate())
            newSub = GetComplexConjugate(newSub);
        if (not structureToSave.empty())
            csl::ApplyIndices(
                newSub, from[i]->getIndexStructure(), structureToSave);
        return newSub;
    }
    return std::nullopt;
}

std::optional<csl::Expr>
tensorReplacement(csl::Expr const                &expr,
                  std::vector<csl::Parent> const &from,
                  std::vector<csl::Parent> const &to,
                  bool                            isPredicate)
{
    const auto parent = expr->getParent_info();
    const auto point  = expr->getPoint().get();
    auto pos = std::find_if(begin(from), end(from), [&](csl::Parent const &p) {
        return p && p.get() == parent;
    });
    auto posPoint
        = std::find_if(begin(from), end(from), [&](csl::Parent const &p) {
              return p && p.get() == point;
          });
    if (pos == end(from) && posPoint == end(from))
        return std::nullopt;
    csl::Expr res = csl::Copy(expr);
    if (pos != end(from)) {
        if (isPredicate)
            return CSL_UNDEF;
        const size_t i = std::distance(begin(from), pos);
        res->setParent(to[i]);
    }
    if (csl::IsField(expr) && posPoint != end(from)) {
        if (isPredicate)
            return CSL_UNDEF;
        const size_t i = std::distance(begin(from), posPoint);
        const auto   tensorPoint
            = std::dynamic_pointer_cast<TensorParent>(to[i]);
        CSL_ASSERT_SPEC(tensorPoint,
                        CSLError::TypeError,
                        "Expecting a tensor for replacing point "
                            + point->getName() + ", " + to[i]->getName()
                            + " given.")
        res->setPoint(tensorPoint);
    }
    return res;
}

std::optional<csl::Expr>
tensorExpressionReplacement(csl::Expr const                &expr,
                            std::vector<csl::Parent> const &from,
                            std::vector<csl::Expr> const   &to,
                            bool                            isPredicate)
{
    csl::Parent_info parent = expr->getParent_info();
    auto pos = std::find_if(begin(from), end(from), [&](csl::Parent const &p) {
        return p.get() == parent;
    });
    if (pos != end(from)) {
        if (isPredicate)
            return CSL_UNDEF;
        const size_t i = std::distance(begin(from), pos);
        if (to[i] == CSL_0)
            return CSL_0;
        IndexStructure structureToSave = expr->getFreeIndexStructure();
        csl::Expr      res;
        if (expr->isComplexConjugate())
            res = GetComplexConjugate(DeepCopy(to[i]));
        else
            res = DeepCopy(to[i]);
        if (not structureToSave.empty())
            ApplyIndices(res, structureToSave);
        return res;
    }
    return std::nullopt;
}

///////////////////////////////////////////////////
// Helper functions for indicial replacements
///////////////////////////////////////////////////

void ResetDummyIndices(csl::Expr &expr)
{
    csl::ForEachNode(expr, [&](csl::Expr &sub) {
        if (csl::IsIndicialTensor(sub)) {
            sub = csl::Copy(sub);
            const bool compositeDerivative
                = sub->getType() == csl::Type::TDerivativeElement
                  and (sub->getOperand()->getType() == csl::Type::Sum
                       or sub->getOperand()->getType() == csl::Type::Prod
                       or (sub->getOperand()->getType()
                               == csl::Type::TDerivativeElement
                           and (sub->getOperand()->getOperand()->getType()
                                    == csl::Type::Sum
                                or sub->getOperand()->getOperand()->getType()
                                       == csl::Type::Prod)));
            // The traversal visits operand nodes separately.
            IndexStructure index = compositeDerivative
                                       ? sub->getIndexStructureView()
                                       : sub->getIndexStructure();
            for (auto &i : index)
                if (not(i.getType() == cslIndex::Fixed))
                    i.setFree(true);
            if (compositeDerivative)
                static_cast<TensorElement *>(sub.get())
                    ->TensorElement::setIndexStructure(index);
            else
                sub->setIndexStructure(index);
            csl::Refresh(sub);
        }
    });
}

void ApplyIndices(csl::Expr &expr, csl::IndexStructure const &freeStructure)
{
    csl::IndexStructure freeExprStructure = expr->getFreeIndexStructure();
    if (freeStructure.size() != freeExprStructure.size()) {
        expr->print();
        std::cout << expr->getType() << std::endl;
        std::cout << freeStructure << std::endl;
        std::cout << expr->getIndexStructure() << std::endl;
        std::cout << freeExprStructure << std::endl;
        CALL_SMERROR(CSLError::RuntimeError);
    }
    csl::Replace(expr, freeExprStructure, freeStructure);
    csl::RenameIndices(expr);
}

void ApplyIndices(csl::Expr                 &expr,
                  csl::IndexStructure const &from,
                  csl::IndexStructure const &to)
{
    if (from.size() != to.size()) {
        expr->print();
        std::cout << expr->getType() << std::endl;
        std::cout << from << std::endl;
        std::cout << expr->getIndexStructure() << std::endl;
        std::cout << to << std::endl;
        CALL_SMERROR(CSLError::RuntimeError);
    }
    csl::Replace(expr, from, to);
}

void renameIndex(csl::Index &index, std::map<csl::Index, csl::Index> &mapping)
{
    if (auto pos = find_if(mapping.begin(),
                           mapping.end(),
                           [&index](const std::pair<Index, Index> &p) {
                               return p.second.getName() == index.getName()
                                      and p.second.getID() == index.getID()
                                      and p.second.getSpace()
                                              == index.getSpace();
                           });
        pos != mapping.end())
        return;

    if (auto pos = find_if(mapping.begin(),
                           mapping.end(),
                           [&index](const std::pair<Index, Index> &p) {
                               return p.first.getName() == index.getName()
                                      and p.first.getID() == index.getID()
                                      and p.first.getSpace()
                                              == index.getSpace();
                           });
        pos != mapping.end()) {
        Index newIndex = index;
        newIndex.setName(std::string((*pos).second.getName()));
        newIndex.setID((*pos).second.getID());
        newIndex.setFree(index.getFree());
        index = newIndex;
        return;
    }
    std::string name     = std::string(index.getName());
    Index       newIndex = index.getSpace()->generateIndex(name);
    newIndex.setSign(index.getSign());
    mapping[index] = newIndex;
    newIndex.setFree(index.getFree());
    index = newIndex;
}

void RenameIndices(csl::Expr &expr)
{
    csl::WeakDeepCopy(expr);
    std::map<csl::Index, csl::Index> mapping;
    csl::ForEachNode(expr, [&mapping](csl::Expr &sub) {
        if (csl::IsIndicialTensor(sub)) {
            sub                        = csl::Copy(sub);
            csl::IndexStructure &index = sub->getIndexStructureView();
            for (auto &i : index)
                if (i.getType() == cslIndex::Dummy)
                    renameIndex(i, mapping);
        }
    });
}

csl::Expr RenamedIndices(csl::Expr const &expr)
{
    csl::Expr res = expr;
    csl::RenameIndices(res);
    return res;
}

} // namespace csl
