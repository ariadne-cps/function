/***************************************************************************
 *            function/taylor_parameter_change.hpp
 *
 *  Copyright  2026  Luca Geretti
 *
 ****************************************************************************/

/*
 *  This file is part of Ariadne Function.
 *
 *  Ariadne Function is free software: you can redistribute it and/or modify
 *  it under the terms of the GNU General Public License as published by
 *  the Free Software Foundation, either version 3 of the License, or
 *  (at your option) any later version.
 *
 *  Ariadne Function is distributed in the hope that it will be useful,
 *  but WITHOUT ANY WARRANTY; without even the implied warranty of
 *  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 *  GNU General Public License for more details.
 *
 *  You should have received a copy of the GNU General Public License
 *  along with Ariadne Function.  If not, see <https://www.gnu.org/licenses/>.
 */


/** @file function/taylor_parameter_change.hpp
 *  @brief Certified Taylor map transformations on a common parameter domain.
 */
#ifndef ARIADNE_TAYLOR_PARAMETER_CHANGE_HPP
#define ARIADNE_TAYLOR_PARAMETER_CHANGE_HPP

#include <algorithm>
#include <limits>
#include <optional>
#include <stdexcept>
#include <vector>

#include "function/taylor_remainder_policy.hpp"

namespace Ariadne {

//! \brief Structural description of a common parameter-domain change.
//! \details Retain original axes in their original order, discard the
//! specified axes, and append independent unit axes. The caller chooses
//! all axes; there is no numerical reconditioning heuristic here.
//! Protected axes cannot be discarded. The same change can be applied
//! to arbitrary output maps and to their common reduced domain.
class TaylorParameterChange {
    BoxDomainType _source;
    Array<SizeType> _discarded;
    Array<SizeType> _retained;
    SizeType _appended;

  public:
    //! \brief Construct a change with sorted distinct discarded indices.
    TaylorParameterChange(const BoxDomainType& source,
                          const Array<SizeType>& discarded,
                          SizeType appended,
                          const Array<SizeType>& protected_axes = Array<SizeType>())
        : _source(source), _discarded(discarded), _retained(), _appended(appended) {
        for (SizeType i = 0u; i != discarded.size(); ++i) {
            if (discarded[i] >= source.size() || (i != 0u && discarded[i - 1u] >= discarded[i])) {
                throw std::invalid_argument("Invalid discarded Taylor parameter indices");
            }
        }
        for (const SizeType axis: protected_axes) {
            if (axis >= source.size() || std::binary_search(discarded.begin(), discarded.end(), axis)) {
                throw std::invalid_argument("Cannot discard a protected Taylor parameter");
            }
        }
        _retained = complement(source.size(), discarded);
        if (appended > std::numeric_limits<SizeType>::max() - _retained.size()) {
            throw std::overflow_error("Taylor parameter dimension overflow");
        }
    }

    //! \brief Source domain of every map to be transformed.
    const BoxDomainType& source_domain() const { return _source; }
    //! \brief Retained original axes, in increasing order.
    const Array<SizeType>& retained_axes() const { return _retained; }
    //! \brief Discarded original axes, in increasing order.
    const Array<SizeType>& discarded_axes() const { return _discarded; }
    //! \brief Number of appended independent unit axes.
    SizeType appended_axes() const { return _appended; }
    //! \brief Project an original (possibly reduced) domain and append unit axes.
    //! \details This is a conservative domain abstraction, not a proof of
    //! feasibility of any newly admitted parameter value.
    BoxDomainType project_domain(const BoxDomainType& domain) const {
        if (domain.size() != _source.size() || !definitely(subset(domain, _source))) {
            throw std::invalid_argument("Incompatible Taylor parameter domain");
        }
        BoxDomainType projected(_retained.size() + _appended, IntervalDomainType(-1, 1));
        for (SizeType i = 0u; i != _retained.size(); ++i) {
            projected[i] = domain[_retained[i]];
        }
        return projected;
    }
    //! \brief Domain shared by every transformed map.
    BoxDomainType target_domain() const { return project_domain(_source); }
};

namespace TaylorParameterDetail {

//! \brief Reuse certified variable abstraction and structural embedding.
//! \details Error-axis indices are relative to the appended suffix.
//! The caller must allocate distinct axes to independent errors across
//! maps. Explicit exposure transfers the complete upward-rounded scalar
//! error, including the discarded terms, to one fresh unit coordinate.
template<class F>
ValidatedTaylorModel<F> transform_model(const ValidatedTaylorModel<F>& model,
                                        const TaylorParameterChange& change,
                                        std::optional<SizeType> error_axis) {
    if (error_axis && *error_axis >= change.appended_axes()) {
        throw std::invalid_argument("Invalid Taylor error axis");
    }
    auto result = discard_variables(model, change.discarded_axes());
    if (change.appended_axes() != 0u) {
        result = embed(0u, result, change.appended_axes());
    }
    if (error_axis) {
        const F radius = result.error().raw();
        if (!is_finite(radius)) {
            throw std::invalid_argument("Cannot expose a nonfinite Taylor error");
        }
        if (!is_zero(radius)) {
            result.set_gradient(change.retained_axes().size() + *error_axis, radius);
            result.set_error(0u);
        }
    }
    return result;
}

} // namespace TaylorParameterDetail

//! \brief Apply the common change to a scalar Taylor map.
//! \details Without an error axis, discarded dependencies remain bounded
//! by a uniform scalar error. Otherwise expose that bound on the named
//! appended axis. Retained coefficients are not swept again.
template<class F>
ValidatedScalarMultivariateTaylorFunctionModel<F>
    reparameterize(const ValidatedScalarMultivariateTaylorFunctionModel<F>& function,
                   const TaylorParameterChange& change,
                   std::optional<SizeType> error_axis = std::nullopt) {
    if (!(function.domain() == change.source_domain())) {
        throw std::invalid_argument("Incompatible source Taylor map domain");
    }
    return ValidatedScalarMultivariateTaylorFunctionModel<F>(
        change.target_domain(), TaylorParameterDetail::transform_model(function.model(), change, error_axis));
}

//! \brief Apply one common change to every component of a vector Taylor map.
//! \details An empty axis list retains every scalar error. Otherwise give
//! one optional appended-axis index per output. Independent scalar errors
//! may not be exposed on the same axis. The caller is also responsible
//! for disjoint assignments across distinct calls on related maps.
template<class F>
ValidatedVectorMultivariateTaylorFunctionModel<F>
    reparameterize(const ValidatedVectorMultivariateTaylorFunctionModel<F>& function,
                   const TaylorParameterChange& change,
                   const std::vector<std::optional<SizeType>>& error_axes = {}) {
    if (!(function.domain() == change.source_domain()) ||
        (!error_axes.empty() && error_axes.size() != function.result_size())) {
        throw std::invalid_argument("Incompatible vector Taylor parameter change");
    }
    std::vector<SizeType> used;
    for (const auto& axis: error_axes) {
        if (axis) {
            if (*axis >= change.appended_axes() || std::find(used.begin(), used.end(), *axis) != used.end()) {
                throw std::invalid_argument("Invalid or shared independent Taylor error axis");
            }
            used.push_back(*axis);
        }
    }
    ValidatedVectorMultivariateTaylorFunctionModel<F> result(
        function.result_size(), change.target_domain(), function.properties());
    for (SizeType i = 0u; i != function.result_size(); ++i) {
        result.model(i) = TaylorParameterDetail::transform_model(
            function.model(i), change, error_axes.empty() ? std::nullopt : error_axes[i]);
    }
    return result;
}

//! \brief Apply the change to a symbolic Taylor map without boxing its history.
//! \details Transfer every removed monomial as one correlated output
//! direction, using the existing certified monomial abstraction. Then
//! expose up to the requested number of remainder directions on a reserved
//! prefix of the appended axes. Unused axes are still present in the
//! common domain. Apply the original generator policy only at the end.
//! The caller must not assign independent errors of other maps to the
//! reserved prefix. Correlation between discarded monomials is relaxed,
//! but the shared coefficient vector of each monomial is preserved.
template<class F>
TaylorRemainderDetail::SymbolicTaylorFunction<F>
    reparameterize(const TaylorRemainderDetail::SymbolicTaylorFunction<F>& function,
                   const TaylorParameterChange& change,
                   SizeType reserved_symbolic_axes = 0u) {
    using Symbolic = TaylorRemainderDetail::SymbolicTaylorFunction<F>;
    if (!(function.domain() == change.source_domain()) ||
        reserved_symbolic_axes > change.appended_axes()) {
        throw std::invalid_argument("Incompatible symbolic Taylor parameter change");
    }
    auto polynomial = function.polynomial_part();
    auto remainder = function.symbolic_remainder();
    std::vector<MultiIndex> removed_terms;
    if (!change.discarded_axes().empty()) {
        for (SizeType i = 0u; i != polynomial.result_size(); ++i) {
            for (const auto& term: function.polynomial_part().model(i).expansion()) {
                for (const SizeType axis: change.discarded_axes()) {
                    if (term.index()[axis] != 0u) {
                        removed_terms.emplace_back(term.index());
                        break;
                    }
                }
            }
        }
    }
    if (!removed_terms.empty()) {
        auto [retained, removed] = TaylorRemainderDetail::extract_terms(polynomial, removed_terms);
        polynomial = std::move(retained);
        remainder = remainder.minkowski_sum(removed);
    }
    const TaylorParameterChange projection(change.source_domain(), change.discarded_axes(), 0u);
    polynomial = reparameterize(polynomial, projection);
    if (reserved_symbolic_axes != 0u) {
        auto [exposed, remaining] = TaylorRemainderDetail::parameterize_remainder(
            polynomial, remainder, reserved_symbolic_axes, false);
        polynomial = std::move(exposed);
        remainder = std::move(remaining);
    }
    const SizeType used = polynomial.argument_size() - change.retained_axes().size();
    if (used < change.appended_axes()) {
        polynomial = embed(polynomial, BoxDomainType(change.appended_axes() - used, IntervalDomainType(-1, 1)));
    }
    return Symbolic(std::move(polynomial), std::move(remainder), function.remainder_policy());
}

} // namespace Ariadne

#endif // ARIADNE_TAYLOR_PARAMETER_CHANGE_HPP
