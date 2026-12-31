/***************************************************************************
 *            function/taylor_remainder_policy.hpp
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

/** @file function/taylor_remainder_policy.hpp
 *  @brief Static remainder policies for validated vector Taylor functions.
 */

#ifndef ARIADNE_TAYLOR_REMAINDER_POLICY_HPP
#define ARIADNE_TAYLOR_REMAINDER_POLICY_HPP

#include <algorithm>
#include <limits>
#include <map>
#include <optional>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <utility>
#include <vector>

#include "function/taylor_composition_evidence.hpp"
#include "function/taylor_function.hpp"
#include "geometry/affine_remainder.hpp"

namespace Ariadne {

namespace TaylorRemainderDetail {
template<class F>
class SymbolicTaylorFunction;

//! \brief Experimental physical-output composition acceptance report.
//! \details One entry per attempted output, in output order. Each inner
//! vector contains the baseline, optional calibrated and degree-only
//! retry radii. Parallel threshold and term vectors record the actual
//! policy and result of each attempt (zero threshold for degree-only).
//! Failure leaves the attempted records available.
template<class PR>
struct CompositionBudgetReport {
    std::vector<std::vector<FloatError<PR>>> attempts;
    std::vector<std::vector<Float<PR>>> thresholds;
    std::vector<std::vector<std::size_t>> terms;
    std::optional<std::size_t> failed_output;
    std::vector<bool> suggested_start;  //!< First evaluation used a non-baseline suggestion.
    bool reused_local_evidence = false; //!< Attempts describe captured trials, not work performed by replay.
};

//! \brief Stateless evidence for a composition in physical output coordinates.
//! \details Local Horner acceptance is independent of the physical-output
//! certificate. The latter bounds the fresh scalar enclosure mapped by A,
//! including the combined scalar-charge rounding, the arithmetic of A*p+b,
//! and any separately supplied fresh input error transported through the flow.
//! The separate mapped local and Horner radii are explanatory bounds,
//! not an exact additive decomposition of the rounded combined enclosure.
//! The inherited remainder includes nonlinear transport and its geometric
//! arithmetic; subsequent assembly/reduction is enclosure inflation, not
//! part of the fresh error budget. No trajectory error bound is implied.
//! On failure local trial evidence may be partial; physical_certified is false.
template<class PR>
struct PhysicalCompositionBudgetReport {
    CompositionBudgetReport<PR> local;
    std::vector<Float<PR>> physical_local_error;
    std::vector<Float<PR>> physical_horner_error;
    std::vector<Float<PR>> physical_mapped_scalar_error;
    std::vector<Float<PR>> physical_output_arithmetic;
    std::vector<Float<PR>> physical_conditioning_error;
    std::vector<Float<PR>> physical_total_error;
    std::vector<FloatBounds<PR>> transported;
    bool physical_certified = false;
};

//! \brief Compatibility name for the physical certificate of affine composition.
template<class PR>
using AffineCompositionBudgetReport = PhysicalCompositionBudgetReport<PR>;

} // namespace TaylorRemainderDetail

//! \brief Select the original independent scalar-error Taylor function.
//! \details The selected type is exactly the historical vector Taylor
//! function, not a wrapper or a derived class. No runtime state is added.
struct IntervalRemainderPolicy {
    template<class F>
    using Function = ValidatedVectorMultivariateTaylorFunctionModel<F>;
};

//! \brief Select correlated symbolic errors with a finite generator budget.
//! \details The policy is independent of the integrator and reconditioner.
//! Its budget counts explicit generator columns, not time steps. A zero
//! budget is a symbolic calculation with axis compression, not the
//! original interval implementation.
struct SymbolicRemainderPolicy {
    explicit SymbolicRemainderPolicy(SizeType budget) : max_generators(budget) {}

    SizeType max_generators; //!< Maximum explicit generator count.

    template<class F>
    using Function = TaylorRemainderDetail::SymbolicTaylorFunction<F>;
};

//! \brief Family of validated vector Taylor functions selected at compile time.
//! \details The default is identical to
//! ValidatedVectorMultivariateTaylorFunctionModel<F>. The historical alias
//! remains unchanged to preserve template argument deduction and bindings.
//! Selecting a policy does not introduce a runtime branch into the
//! existing interval arithmetic.
template<class F, class RemainderPolicy = IntervalRemainderPolicy>
using ValidatedVectorTaylorFunction = typename RemainderPolicy::template Function<F>;

namespace TaylorRemainderDetail {

//! \brief Budget validation shared by both carried remainder representations.
template<class Raw>
void validate_composition_budgets(SizeType outputs, typename Raw::PrecisionType pr,
                                  const std::vector<Raw>& targets,
                                  const std::vector<Raw>& suggestions) {
    if (targets.size() != outputs || (!suggestions.empty() && suggestions.size() != outputs)) {
        throw std::invalid_argument("Invalid number of physical composition budgets or suggestions");
    }
    const Raw zero(0u, pr);
    for (const auto& target: targets) {
        if (target.precision() != pr || !is_finite(target) || target < zero)
            throw std::invalid_argument("Invalid physical composition error budget");
    }
    for (const auto& threshold: suggestions) {
        if (threshold.precision() != pr || !is_finite(threshold) || threshold < zero)
            throw std::invalid_argument("Invalid suggested composition threshold");
    }
}

//! \brief Check the actual accepted local bounds against a new native budget.
//! \details Trial history is evidence of the original computation, not a
//! guarantee that the originally requested targets still apply. The last
//! accepted bound, excluding outer and inherited errors, must meet every
//! new target. This does not certify fresh physical totals.
template<class Raw>
bool accepts_composition_budget(const CompositionBudgetReport<typename Raw::PrecisionType>& report,
                                const std::vector<Raw>& targets, SizeType outputs,
                                typename Raw::PrecisionType pr) {
    if (report.failed_output || report.attempts.size() != outputs || targets.size() != outputs)
        return false;
    const Raw zero(0u, pr);
    for (SizeType i = 0u; i != outputs; ++i) {
        if (targets[i].precision() != pr || !is_finite(targets[i]) || targets[i] < zero ||
            report.attempts[i].empty())
            return false;
        const auto& accepted = report.attempts[i].back();
        if (!TaylorCompositionDetail::valid_remainder_radius(accepted, pr) || accepted.raw() > targets[i])
            return false;
    }
    return true;
}

//! \brief Conservative exact identity check for the fixed part of a candidate.
//! \details Compare the chart, native precision, point expansion and immutable
//! sweeper handle, not merely the range, degree or approximate coefficient
//! equality. Separately constructed equivalent sweepers may be rejected.
//! Ignore the inner radius only when the calling evidence recertifies it.
template<class Raw>
bool fixed_composition_operand_matches(
    const ValidatedVectorMultivariateTaylorFunctionModel<Raw>& captured,
    const ValidatedVectorMultivariateTaylorFunctionModel<Raw>& candidate,
    bool compare_radii) {
    if (captured.precision() != candidate.precision() ||
        captured.result_size() != candidate.result_size() ||
        !same(captured.domain(), candidate.domain()) ||
        captured.properties().raw_const_pointer() != candidate.properties().raw_const_pointer())
        return false;
    for (SizeType i = 0u; i != captured.result_size(); ++i) {
        const auto& fixed_model = captured.model(i);
        const auto& candidate_model = candidate.model(i);
        if (fixed_model.precision() != candidate_model.precision() ||
            fixed_model.properties().raw_const_pointer() != candidate_model.properties().raw_const_pointer() ||
            !same(fixed_model.expansion(), candidate_model.expansion()))
            return false;
        if (compare_radii && !same(fixed_model.error(), candidate_model.error()))
            return false;
    }
    return true;
}

//! \brief Validate the output map shared by interval and symbolic composition.
template<class Raw>
void validate_affine_composition_output(
    const Matrix<FloatBounds<typename Raw::PrecisionType>>& output,
    const Vector<Raw>& offset, const ValidatedVectorMultivariateTaylorFunctionModel<Raw>& outer,
    typename Raw::PrecisionType pr) {
    using Bounds = FloatBounds<typename Raw::PrecisionType>;
    if (output.column_size() != outer.result_size() || output.row_size() != offset.size() ||
        output.zero_element().precision() != pr || offset.zero_element().precision() != pr) {
        throw std::invalid_argument("Invalid affine composition output map");
    }
    for (SizeType i = 0u; i != output.row_size(); ++i) {
        if (offset[i].precision() != pr || !is_finite(offset[i])) {
            throw std::invalid_argument("Invalid affine composition offset");
        }
        for (SizeType j = 0u; j != output.column_size(); ++j) {
            const Bounds entry = output[i][j];
            if (entry.precision() != pr || !is_finite(entry.lower_raw()) || !is_finite(entry.upper_raw()) ||
                entry.lower_raw() > entry.upper_raw()) {
                throw std::invalid_argument("Invalid affine composition matrix entry");
            }
        }
    }
}

//! \brief Evaluate one scalar output at a time, before affine transport.
//! \details Start from immutable carried models. Calibrate a smaller
//! threshold using the observed Horner bound, then independently certify
//! its result. Cache degree-only normalization for fallback; each
//! trial starts from the original polynomial. Append the
//! independent outer radius directly to the scalar error, avoiding a
//! further sweep after certification. Restore the original properties
//! structurally, without re-sweeping the accepted polynomial.
template<class Raw>
ValidatedVectorMultivariateTaylorFunctionModel<Raw> compose_polynomial_with_budget(
    const ValidatedVectorMultivariateTaylorFunctionModel<Raw>& outer,
    const ValidatedVectorMultivariateTaylorFunctionModel<Raw>& inner,
    const std::vector<Raw>& targets,
    CompositionBudgetReport<typename Raw::PrecisionType>& report,
    std::vector<TaylorCompositionDetail::ScalarCompositionSample<typename Raw::PrecisionType>>* samples,
    const std::vector<Raw>* suggested_thresholds) {
    using PR = typename Raw::PrecisionType;
    using Bounds = FloatBounds<PR>;
    using Polynomial = ValidatedVectorMultivariateTaylorFunctionModel<Raw>;
    const auto properties = inner.properties();
    const auto cap = properties.hard_degree_cap();
    const auto threshold_capability = properties.absolute_sweep_threshold();
    if (!properties.supports_graded_threshold_trials() || !cap || !threshold_capability) {
        throw std::invalid_argument("Composition budget requires a carried sweeper supporting graded threshold trials");
    }
    const auto pr = inner.precision();
    using Models = std::remove_cvref_t<decltype(unscale(inner.models(), outer.domain()))>;
    std::optional<Models> normalized;
    std::optional<Models> degree_only_normalized;
    const Raw zero(0u, pr);
    const Raw baseline_threshold = *threshold_capability;
    Polynomial composed(outer.result_size(), inner.domain(), properties);
    for (SizeType i = 0u; i != outer.result_size(); ++i) {
        const auto& model = outer.model(i);
        const Raw& target = targets[i];
        Raw initial_threshold = baseline_threshold;
        if (suggested_thresholds != nullptr && !suggested_thresholds->empty()) {
            const auto& suggestion = (*suggested_thresholds)[i];
            if (suggestion > zero && suggestion < baseline_threshold) {
                initial_threshold = suggestion;
            }
        }
        const bool suggested = initial_threshold < baseline_threshold;
        const auto evaluate_at_threshold = [&](const Raw& threshold) {
            if (threshold == baseline_threshold) {
                if (!normalized) {
                    normalized.emplace(unscale(inner.models(), outer.domain()));
                }
                return horner_evaluate(model.expansion(), *normalized);
            }
            Polynomial trial_inner(inner);
            trial_inner.set_properties(properties.with_absolute_sweep_threshold(threshold));
            const auto trial_arguments = unscale(trial_inner.models(), outer.domain());
            return horner_evaluate(model.expansion(), trial_arguments);
        };
        auto evaluation = evaluate_at_threshold(initial_threshold);
        report.suggested_start.push_back(suggested);
        report.attempts.emplace_back();
        report.thresholds.emplace_back();
        report.terms.emplace_back();
        const auto record = [&](const Raw& threshold) {
            report.attempts.back().push_back(evaluation.error());
            report.thresholds.back().push_back(threshold);
            report.terms.back().push_back(evaluation.number_of_terms());
        };
        const auto within_budget = [&] {
            return is_finite(evaluation.error().raw()) && evaluation.error().raw() <= target;
        };
        record(initial_threshold);
        if (!within_budget()) {
            // This is a proposal, not an error estimate. No linearity
            // or monotonicity of the composition error is required.
            // Compute the ratio first to avoid an unnecessary overflow,
            // using native-precision bounds even for MP.
            const Raw observed = evaluation.error().raw();
            if (is_finite(observed) && observed > zero && target > zero &&
                is_finite(initial_threshold) && initial_threshold > zero) {
                const Bounds ratio = Bounds(target) / Bounds(observed);
                const Bounds candidate = Bounds(initial_threshold) * (ratio / Bounds(2u, pr));
                const Raw threshold = candidate.lower_raw();
                if (is_finite(threshold) && threshold > zero && threshold < initial_threshold) {
                    evaluation = evaluate_at_threshold(threshold);
                    record(threshold);
                }
            }
            if (!within_budget()) {
                if (!degree_only_normalized) {
                    Polynomial retry_inner(inner);
                    retry_inner.set_properties(properties.degree_only_trial());
                    degree_only_normalized.emplace(unscale(retry_inner.models(), outer.domain()));
                }
                evaluation = horner_evaluate(model.expansion(), *degree_only_normalized);
                record(zero);
            }
            if (!within_budget()) {
                report.failed_output = i;
                throw std::runtime_error("Physical composition error budget exceeded at output " + std::to_string(i));
            }
        }
        const auto evaluation_error = evaluation.error();
        evaluation.error() += model.error();
        evaluation.set_properties(properties);
        if (auto* diagnostics = TaylorCompositionDetail::collector(pr)) {
            diagnostics->record_composition(model.error(), evaluation_error, evaluation.error());
        }
        if (samples != nullptr) {
            samples->push_back({model.error(), evaluation_error, evaluation.error()});
        }
        composed.model(i) = std::move(evaluation);
    }
    return composed;
}

//! \brief Compose a native interval model, separating inherited and fresh scalar radii.
//! \details For inner p+[-r,r], bound q(p+e)-q(p) by the mean value
//! integral on the complete certified segment. Only the error-free
//! polynomial p enters the common Horner budget trials. Do not differentiate
//! the outer uniform error or subtract one rounded enclosure from another.
//! Keep the inherited radius separate until final interval assembly.
template<class Raw, class ComposeLocal>
auto interval_composition_parts_impl(
    const ValidatedVectorMultivariateTaylorFunctionModel<Raw>& outer,
    const ValidatedVectorMultivariateTaylorFunctionModel<Raw>& inner,
    const ComposeLocal& compose_local) {
    using PR = typename Raw::PrecisionType;
    using Bounds = FloatBounds<PR>;
    const PR pr = inner.precision();
    const Raw zero(0u, pr);
    if (outer.argument_size() != inner.result_size() || outer.precision() != pr)
        throw std::invalid_argument("Incompatible interval composition dimensions or precision");
    auto polynomial = inner;
    polynomial.clobber();
    const auto range = polynomial.range();
    const auto domain = outer.domain();
    const SizeType inputs = outer.argument_size();
    Vector<Bounds> segment(inputs, Bounds(zero));
    std::vector<Bounds> perturbations(inputs, Bounds(zero));
    std::vector<Bounds> scales(inputs, Bounds(zero));
    bool uncertain = false;
    for (SizeType j = 0u; j != inputs; ++j) {
        const Raw radius = inner.model(j).error().raw();
        if (radius.precision() != pr || !is_finite(radius) || radius < zero)
            throw std::invalid_argument("Invalid inherited interval composition radius");
        const Bounds p = cast_singleton(range[j]);
        const Bounds enclosure = p + Bounds(neg(radius), radius);
        const auto& coordinate = domain[j];
        if (!is_finite(enclosure.lower_raw()) || !is_finite(enclosure.upper_raw()) ||
            !is_finite(coordinate.lower_bound()) || !is_finite(coordinate.upper_bound()) ||
            Dyadic(enclosure.lower_raw()) < Dyadic(coordinate.lower_bound()) ||
            Dyadic(enclosure.upper_raw()) > Dyadic(coordinate.upper_bound())) {
            throw DomainException("interval Taylor composition: segment outside outer domain");
        }
        if (radius != zero) {
            uncertain = true;
            perturbations[j] = Bounds(radius);
        }
        if (coordinate.lower_bound() != coordinate.upper_bound()) {
            scales[j] = Bounds(rad(coordinate), pr);
            if (!(scales[j].lower_raw() > zero) || !is_finite(scales[j].upper_raw()))
                throw DomainException("Invalid interval Taylor composition coordinate scale");
            segment[j] = unscale(enclosure, coordinate);
        }
    }
    auto composed = compose_local(polynomial);
    std::vector<Raw> inherited(outer.result_size(), zero);
    if (uncertain) {
        auto exact_outer = outer;
        exact_outer.clobber();
        const Vector<Bounds>& normalized = segment;
        for (SizeType i = 0u; i != outer.result_size(); ++i) {
            const auto derivative = gradient(exact_outer.model(i), normalized);
            Bounds transported(zero);
            for (SizeType j = 0u; j != inputs; ++j) {
                if (perturbations[j].upper_raw() != zero) {
                    const Bounds entry = derivative[j];
                    transported += abs(entry / scales[j]) * perturbations[j];
                }
            }
            inherited[i] = transported.upper_raw();
            if (!is_finite(inherited[i]))
                throw std::overflow_error("Nonfinite inherited interval composition radius");
        }
    }
    return std::pair(std::move(composed), std::move(inherited));
}

//! \brief Ordinary local trials after the shared interval segment certificate.
template<class Raw>
auto interval_composition_parts(
    const ValidatedVectorMultivariateTaylorFunctionModel<Raw>& outer,
    const ValidatedVectorMultivariateTaylorFunctionModel<Raw>& inner,
    const std::vector<Raw>& targets,
    CompositionBudgetReport<typename Raw::PrecisionType>& report,
    const std::vector<Raw>& suggestions) {
    validate_composition_budgets<Raw>(outer.result_size(), inner.precision(), targets, suggestions);
    return interval_composition_parts_impl(outer, inner, [&](const auto& polynomial) {
        return compose_polynomial_with_budget<Raw>(outer, polynomial, targets, report, nullptr, &suggestions);
    });
}

// A direction is a generator column or a coordinate axis scaled by its residual radius.
// Keep the two forms separate so an interval remainder needs no dense diagonal matrix.
template<class F>
auto parameterize_remainder(const ValidatedVectorMultivariateTaylorFunctionModel<F>& polynomial,
                            const AffineRemainder<typename F::PrecisionType>& remainder,
                            SizeType max_new_parameters, bool move_centre) {
    using Remainder = AffineRemainder<typename F::PrecisionType>;
    using Bounds = typename Remainder::Bounds;
    const auto& generators = remainder.generators();
    const SizeType dimension = remainder.dimension();
    const F zero(0u, remainder.precision());
    std::vector<SizeType> exposed_columns;
    std::vector<SizeType> retained_columns;
    std::vector<SizeType> exposed_axes;
    SizeType available = max_new_parameters;
    for (SizeType j = 0u; j != remainder.number_of_generators(); ++j) {
        for (SizeType i = 0u; i != dimension; ++i) {
            if (generators[i][j] != zero) {
                if (available == 0u) {
                    retained_columns.push_back(j);
                } else {
                    exposed_columns.push_back(j);
                    --available;
                }
                break;
            }
        }
    }
    Vector<F> residual = remainder.error();
    for (SizeType i = 0u; i != dimension && available != 0u; ++i) {
        if (residual[i] != zero) {
            exposed_axes.push_back(i);
            residual[i] = zero;
            --available;
        }
    }
    const SizeType count = exposed_columns.size() + exposed_axes.size();
    auto result = count == 0u
                    ? polynomial
                    : embed(polynomial, BoxDomainType(count, IntervalDomainType(-1, 1)));
    Vector<F> centre = remainder.centre();
    if (move_centre) {
        for (SizeType i = 0u; i != dimension; ++i) {
            if (centre[i] != zero) {
                result.model(i) += Bounds(centre[i]);
                centre[i] = zero;
            }
        }
    }
    SizeType parameter = polynomial.argument_size();
    for (const SizeType j: exposed_columns) {
        for (SizeType i = 0u; i != dimension; ++i) {
            if (generators[i][j] != zero) {
                result.model(i).set_gradient(parameter, generators[i][j]);
            }
        }
        ++parameter;
    }
    for (const SizeType i: exposed_axes) {
        result.model(i).set_gradient(parameter++, remainder.error()[i]);
    }
    Matrix<F> retained(dimension, retained_columns.size(), zero);
    for (SizeType j = 0u; j != retained_columns.size(); ++j) {
        for (SizeType i = 0u; i != dimension; ++i) {
            retained[i][j] = generators[i][retained_columns[j]];
        }
    }
    return std::pair(std::move(result), Remainder(centre, retained, residual));
}

// Bound each removed monomial once for the full vector, before choosing how to store its error.
template<class Raw>
auto extract_terms(const ValidatedVectorMultivariateTaylorFunctionModel<Raw>& function,
                   const std::vector<MultiIndex>& terms) {
    using Remainder = AffineRemainder<typename Raw::PrecisionType>;
    using Bounds = typename Remainder::Bounds;
    const auto pr = function.precision();
    const Raw zero(0u, pr);
    const Bounds zero_bounds(zero);
    const SizeType dimension = function.result_size();
    std::map<MultiIndex, Vector<Bounds>, ReverseLexicographicLess> discarded;
    for (const MultiIndex& index: terms) {
        ARIADNE_PRECONDITION(index.size() == function.argument_size());
        discarded.try_emplace(index, dimension, zero_bounds);
    }
    auto polynomial = function;
    for (SizeType i = 0u; i != dimension; ++i) {
        auto& retained = polynomial.model(i).expansion();
        retained.clear();
        for (const auto& term: function.model(i).expansion()) {
            const auto found = discarded.find(term.index());
            if (found == discarded.end()) {
                retained.append(term.index(), term.coefficient());
            } else {
                found->second[i] += Bounds(term.coefficient());
            }
        }
    }

    // A monomial on the normalized box is 1, ranges over [0,1],
    // or ranges over [-1,1] if at least one exponent is odd.
    Vector<Bounds> centres(dimension, zero_bounds);
    Vector<Bounds> residuals(dimension, zero_bounds);
    std::vector<Vector<Raw>> columns;
    for (const auto& [index, coefficients]: discarded) {
        if (index.degree() == 0u) {
            centres += coefficients;
            continue;
        }
        const bool symmetric = std::any_of(index.begin(), index.end(), [](DegreeType exponent) { return exponent % 2u != 0u; });
        Vector<Raw> column(dimension, zero);
        bool nonzero = false;
        for (SizeType i = 0u; i != dimension; ++i) {
            const Bounds scale = symmetric ? coefficients[i] : coefficients[i] / Bounds(2u, pr);
            if (!symmetric) {
                centres[i] += scale;
            }
            column[i] = scale.lower_raw();
            residuals[i] += abs(scale - Bounds(column[i]));
            if (column[i] != zero) {
                nonzero = true;
            }
        }
        if (nonzero) {
            columns.push_back(std::move(column));
        }
    }
    Vector<Raw> centre(dimension, zero);
    Vector<Raw> residual(dimension, zero);
    Matrix<Raw> generators(dimension, columns.size(), zero);
    for (SizeType i = 0u; i != dimension; ++i) {
        centre[i] = centres[i].lower_raw();
        residuals[i] += abs(centres[i] - Bounds(centre[i]));
        residual[i] = residuals[i].upper_raw();
        for (SizeType j = 0u; j != columns.size(); ++j) {
            generators[i][j] = columns[j][i];
        }
    }
    return std::pair(std::move(polynomial), Remainder(centre, generators, residual));
}

//! \ingroup FunctionModelSubModule
//! \brief Enclose a vector function on a physical box by a polynomial plus an affine remainder.
//! \details Represents the pointwise inclusion
//! \f$f(s)\in p(s)+\mathcal R,\ s\in D\f$,
//! where p is a vector Taylor function with point coefficients and
//! zero scalar errors, and R is an AffineRemainder in output space.
//! The generator coefficients are shared across outputs at a fixed
//! argument; no constancy or differentiability in s is assumed.
//! Unlike a conventional vector Taylor model, the stored remainder
//! is not replaced by its coordinate hull during linear propagation.
//! All newly generated scalar errors are transferred into R exactly
//! once. No derivative bound on an unknown Taylor remainder is implied.
//! \par Reference
//! X. Chen and S. Sankaranarayanan, Decomposed Reachability Analysis
//! for Nonlinear Systems, RTSS 2016, Section III.
template<class F>
class SymbolicTaylorFunction {
  public:
    using Raw = F;                          //!< Point coefficient type.
    using PR = typename Raw::PrecisionType; //!< Working precision type.
    static_assert(std::is_same_v<Raw, Float<PR>>, "Symbolic remainder requires point floating coefficients");
    using Bounds = FloatBounds<PR>;                                         //!< Validated scalar type.
    using Polynomial = ValidatedVectorMultivariateTaylorFunctionModel<Raw>; //!< Existing scaled vector Taylor patch.
    using Remainder = AffineRemainder<PR>;                                  //!< Correlated output-space enclosure.
    using RangeType = typename Polynomial::RangeType;                       //!< Coordinate range enclosure.

    //! \brief Construct from a conventional Taylor function and independent extra remainder.
    //! \details Transfer all scalar errors in the supplied function to
    //! the symbolic remainder before setting the stored scalar errors
    //! to zero. The input function and remainder are not modified.
    //! \pre The output dimension and arithmetic precisions agree.
    SymbolicTaylorFunction(Polynomial function, Remainder remainder, SymbolicRemainderPolicy policy)
        : _polynomial(std::move(function)), _remainder(std::move(remainder)), _policy(policy) {
        ARIADNE_PRECONDITION(_polynomial.result_size() == _remainder.dimension());
        ARIADNE_PRECONDITION(_polynomial.precision() == _remainder.precision());
        _absorb_scalar_errors();
        _remainder.reduce(_policy.max_generators);
    }

    //! \brief Convert an ordinary vector Taylor function without losing its error enclosure.
    static SymbolicTaylorFunction from_taylor_function(Polynomial function, SymbolicRemainderPolicy policy) {
        Remainder remainder(function.result_size(), function.precision());
        return SymbolicTaylorFunction(std::move(function), std::move(remainder), policy);
    }

    //! \brief Create the identity on the physical domain using the existing factory.
    static SymbolicTaylorFunction identity(const BoxDomainType& domain,
                                           typename Polynomial::PropertiesType properties,
                                           SymbolicRemainderPolicy policy) {
        return from_taylor_function(Polynomial::identity(domain, properties), policy);
    }

    //! \brief Create a constant enclosure using the existing Taylor arithmetic.
    static SymbolicTaylorFunction constant(const BoxDomainType& domain,
                                           const Vector<Bounds>& values,
                                           typename Polynomial::PropertiesType properties,
                                           SymbolicRemainderPolicy policy) {
        return from_taylor_function(Polynomial::constant(domain, values, properties), policy);
    }

    //! \brief Physical argument domain; the polynomial uses the existing internal scaling.
    BoxDomainType domain() const { return _polynomial.domain(); }
    //! \brief Number of independent physical arguments.
    SizeType argument_size() const { return _polynomial.argument_size(); }
    //! \brief Number of output coordinates.
    SizeType result_size() const { return _polynomial.result_size(); }
    //! \brief Common working precision.
    PR precision() const { return _polynomial.precision(); }
    //! \brief Existing scalar Taylor accuracy control (including the sweeper).
    typename Polynomial::PropertiesType properties() const { return _polynomial.properties(); }
    //! \brief Configured symbolic remainder policy.
    SymbolicRemainderPolicy remainder_policy() const { return _policy; }

    //! \brief Read-only polynomial part with zero scalar errors.
    const Polynomial& polynomial_part() const { return _polynomial; }
    //! \brief Read-only correlated output remainder.
    const Remainder& symbolic_remainder() const { return _remainder; }

    //! \brief Convert to a conventional vector Taylor function enclosure.
    //! \details Add the coordinate hull of R as independent interval
    //! constants using validated Taylor arithmetic. Any resulting
    //! coefficient rounding is included by that arithmetic. This
    //! operation does not modify the stored polynomial or remainder.
    Polynomial materialize() const {
        Polynomial result(_polynomial);
        const auto box = _remainder.bounding_box();
        const Raw zero(0u, precision());
        for (SizeType i = 0u; i != result_size(); ++i) {
            const Bounds interval = cast_singleton(box[i]);
            if (interval.lower_raw() != zero || interval.upper_raw() != zero) {
                result.model(i) += interval;
            }
        }
        return result;
    }

    //! \brief Expose each nonzero remainder generator as one shared new argument.
    //! \details The returned ordinary Taylor enclosure has domain
    //! D x [-1,1]^m. Explicit columns precede nonzero independent
    //! residual axes; the centre is added to the polynomial. A column
    //! is never replaced by separate per-output error arguments.
    //! This is a conservative parameterisation of the value enclosure,
    //! not a claim that the new arguments are reachable choices or that
    //! the unknown original remainder is differentiable. Use at an
    //! change of parameterisation, embedding associated functions in
    //! the same enlarged domain when their shared arguments must agree.
    Polynomial expose_remainder() const {
        return parameterize_remainder(_polynomial, _remainder, std::numeric_limits<SizeType>::max(), true).first;
    }

    //! \brief Expose up to the given number of nonzero remainder directions.
    //! \details Use the same order as full exposure. Keep the centre and the
    //! unexposed directions in the affine remainder. The limit counts new
    //! Taylor arguments independently of the stored generator limit.
    SymbolicTaylorFunction expose_remainder(SizeType max_new_parameters) const {
        if (max_new_parameters == 0u) {
            return *this;
        }
        auto [polynomial, remainder] = parameterize_remainder(_polynomial, _remainder, max_new_parameters, false);
        return SymbolicTaylorFunction(std::move(polynomial), std::move(remainder), _policy);
    }

    //! \brief Transfer selected normalized monomials from the polynomial to the remainder.
    //! \details Each selected monomial is bounded once, using its vector of
    //! coefficients as a shared direction. Missing terms have no effect.
    //! The physical parameter domain and the configured generator limit are preserved.
    SymbolicTaylorFunction discard_terms(const std::vector<MultiIndex>& terms) const {
        if (terms.empty()) {
            return *this;
        }
        auto [polynomial, removed] = extract_terms(_polynomial, terms);
        return SymbolicTaylorFunction(std::move(polynomial), _remainder.minkowski_sum(removed), _policy);
    }

    //! \brief Coordinate enclosure of the full function range on its domain.
    //! \details Correlations remain stored in the wrapper.
    RangeType range() const { return materialize().range(); }

    //! \brief Validated coordinate evaluation at physical interval arguments.
    //! \details Domain checking is delegated to the existing Taylor patch.
    Vector<Bounds> evaluate(const Vector<Bounds>& arguments) const {
        ARIADNE_PRECONDITION(arguments.size() == argument_size());
        ARIADNE_PRECONDITION(arguments.zero_element().precision() == precision());
        const Vector<Bounds> polynomial_values = _polynomial(arguments);
        const auto box = _remainder.bounding_box();
        Vector<Bounds> result(polynomial_values);
        for (SizeType i = 0u; i != result_size(); ++i) {
            result[i] = polynomial_values[i] + cast_singleton(box[i]);
        }
        return result;
    }

    //! \brief Same call syntax as the conventional vector Taylor function.
    Vector<Bounds> operator()(const Vector<Bounds>& arguments) const {
        return evaluate(arguments);
    }

    //! \brief Enclose the restriction to a physical subdomain.
    //! \details Keep the old symbolic remainder; absorb only the new
    //! scalar errors produced by polynomial rescaling and restriction.
    SymbolicTaylorFunction restriction(const BoxDomainType& subdomain) const {
        Polynomial restricted(_polynomial);
        restricted.restrict(subdomain);
        return SymbolicTaylorFunction(std::move(restricted), _remainder, _policy);
    }

    //! \brief Standard free-function form of physical domain restriction.
    friend SymbolicTaylorFunction restriction(const SymbolicTaylorFunction& f,
                                              const BoxDomainType& subdomain) {
        return f.restriction(subdomain);
    }

    //! \brief Extend the argument domain without adding output uncertainty.
    //! \details The function is independent of every new argument. Its
    //! output remainder and generator budget are unchanged; only new
    //! arithmetic errors, if any, are absorbed by the constructor.
    friend SymbolicTaylorFunction embed(const BoxDomainType& before,
                                        const SymbolicTaylorFunction& f,
                                        const BoxDomainType& after) {
        return SymbolicTaylorFunction(embed(before, f._polynomial, after),
                                      f._remainder, f._policy);
    }

    //! \brief Append independent arguments.
    friend SymbolicTaylorFunction embed(const SymbolicTaylorFunction& f,
                                        const BoxDomainType& after) {
        return embed(BoxDomainType(0u), f, after);
    }

    //! \brief Prepend independent arguments.
    friend SymbolicTaylorFunction embed(const BoxDomainType& before,
                                        const SymbolicTaylorFunction& f) {
        return embed(before, f, BoxDomainType(0u));
    }

    //! \brief Append one independent argument.
    friend SymbolicTaylorFunction embed(const SymbolicTaylorFunction& f,
                                        const IntervalDomainType& after) {
        return embed(f, BoxDomainType(1u, after));
    }

    //! \brief Concatenate outputs of two functions on the same domain.
    //! \details Preserve each operand's internal generator correlations,
    //! treating the two remainder enclosures as independent. Identical
    //! generator values do not imply shared coefficients across operands.
    //! Apply the smaller budget to the concatenated output.
    friend SymbolicTaylorFunction join(const SymbolicTaylorFunction& a,
                                       const SymbolicTaylorFunction& b) {
        const SizeType budget = a._policy.max_generators < b._policy.max_generators
                                  ? a._policy.max_generators
                                  : b._policy.max_generators;
        return _join(a._polynomial, a._remainder, b._polynomial, b._remainder,
                     SymbolicRemainderPolicy(budget));
    }

    //! \brief Append an ordinary vector Taylor function on the same domain.
    //! \details Preserve existing shared generators; absorb scalar errors
    //! of the ordinary operand as new independent uncertainty.
    friend SymbolicTaylorFunction join(const SymbolicTaylorFunction& a,
                                       const Polynomial& b) {
        return _join(a._polynomial, a._remainder, b, Remainder(b.result_size(), b.precision()), a._policy);
    }

    //! \brief Prepend an ordinary vector Taylor function on the same domain.
    friend SymbolicTaylorFunction join(const Polynomial& a,
                                       const SymbolicTaylorFunction& b) {
        return _join(a, Remainder(a.result_size(), a.precision()), b._polynomial, b._remainder, b._policy);
    }

    //! \brief Append an ordinary scalar Taylor function.
    friend SymbolicTaylorFunction join(const SymbolicTaylorFunction& a,
                                       const ValidatedScalarMultivariateTaylorFunctionModel<Raw>& b) {
        return join(a, Polynomial({b}));
    }

    //! \brief Prepend an ordinary scalar Taylor function.
    friend SymbolicTaylorFunction join(const ValidatedScalarMultivariateTaylorFunctionModel<Raw>& a,
                                       const SymbolicTaylorFunction& b) {
        return join(Polynomial({a}), b);
    }

    //! \brief Apply an output-space interval matrix, retaining correlations in R.
    //! \details The result encloses L*f(s) for every point matrix L
    //! in the supplied bounds matrix. The polynomial arithmetic may
    //! create new independent scalar errors; these are absorbed once
    //! by the constructor. The previous R is mapped without boxing.
    SymbolicTaylorFunction linear_image(const Matrix<Bounds>& matrix) const {
        ARIADNE_PRECONDITION(matrix.column_size() == result_size());
        ARIADNE_PRECONDITION(matrix.zero_element().precision() == precision());
        // Use the same matrix/Taylor multiplication as the interval policy.
        return SymbolicTaylorFunction(matrix * _polynomial, _remainder.linear_image(matrix), _policy);
    }

    //! \brief Apply an exact floating-point output-space matrix.
    SymbolicTaylorFunction linear_image(const Matrix<Raw>& matrix) const {
        ARIADNE_PRECONDITION(matrix.zero_element().precision() == precision());
        Matrix<Bounds> enclosed(matrix.row_size(), matrix.column_size(), Bounds(0u, precision()));
        for (SizeType i = 0u; i != matrix.row_size(); ++i) {
            for (SizeType j = 0u; j != matrix.column_size(); ++j) {
                enclosed[i][j] = Bounds(matrix[i][j]);
            }
        }
        return linear_image(enclosed);
    }

    //! \brief Same matrix multiplication syntax as the conventional Taylor patch.
    friend SymbolicTaylorFunction operator*(const Matrix<Bounds>& matrix, const SymbolicTaylorFunction& f) {
        return f.linear_image(matrix);
    }

    //! \brief Fix a physical argument; use the existing polynomial partial evaluation.
    friend SymbolicTaylorFunction partial_evaluate(const SymbolicTaylorFunction& f,
                                                   SizeType argument, const Bounds& value) {
        return SymbolicTaylorFunction(partial_evaluate(f._polynomial, argument, value),
                                      f._remainder, f._policy);
    }

    //! \brief Split the physical domain, preserving the old remainder on both halves.
    friend Pair<SymbolicTaylorFunction, SymbolicTaylorFunction> split(const SymbolicTaylorFunction& f,
                                                                      SizeType argument) {
        auto parts = split(f._polynomial, argument);
        return make_pair(SymbolicTaylorFunction(std::move(parts.first), f._remainder, f._policy),
                         SymbolicTaylorFunction(std::move(parts.second), f._remainder, f._policy));
    }

    //! \brief Enclose the sum using the existing polynomial addition.
    //! \details The remainder coefficients of the two operands are treated as
    //! independent. The smaller budget is retained to respect both policies.
    friend SymbolicTaylorFunction operator+(const SymbolicTaylorFunction& a, const SymbolicTaylorFunction& b) {
        ARIADNE_PRECONDITION(a.domain() == b.domain());
        ARIADNE_PRECONDITION(a.result_size() == b.result_size() && a.precision() == b.precision());
        const auto budget = a._policy.max_generators < b._policy.max_generators
                              ? a._policy.max_generators
                              : b._policy.max_generators;
        return SymbolicTaylorFunction(a._polynomial + b._polynomial,
                                      a._remainder.minkowski_sum(b._remainder), SymbolicRemainderPolicy(budget));
    }

    //! \brief Compose a conventional outer Taylor patch with a symbolic inner function.
    //! \details For the outer point polynomial q and its independent uniform
    //! error J, retain the degree-one physical part L of q when transporting R.
    //! Enclose the nonlinear increment by (Dq(H)-L)*box(R), where H is a
    //! certified box containing all segments between p(s) and p(s)+r.
    //! Compose the polynomial using the existing scaled Taylor calculus.
    //! Its new arithmetic/truncation errors and the original outer scalar
    //! errors J are transferred exactly once by the result constructor.
    //! \throws DomainException If the segment box cannot be certified inside the outer domain.
    friend SymbolicTaylorFunction compose(const Polynomial& outer, const SymbolicTaylorFunction& inner) {
        return _compose_with_symbolic_remainder(outer, inner, nullptr);
    }

    //! \brief Owning evidence for repeated symbolic composition with fixed polynomials.
    class CompositionEvidence;

    //! \brief Perform ordinary symbolic composition once and retain reusable evidence.
    //! \details The returned pair contains the ordinary result and its certificate.
    //! Both point polynomials, charts, outer scalar errors and policies are fixed.
    //! The replacement input affine remainder may change on each replay.
    static auto capture_composition(const Polynomial& outer, const SymbolicTaylorFunction& inner);

    //! \brief Retain the accepted local polynomial and its budget certificate.
    static auto capture_composition_with_budget(
        const Polynomial& outer, const SymbolicTaylorFunction& inner,
        const std::vector<Raw>& targets, CompositionBudgetReport<PR>& report,
        const std::vector<Raw>& suggested_thresholds = {});

    //! \brief Capture during the required conditioned composition.
    static auto capture_conditioned_composition_with_budget(
        const Polynomial& outer, const SymbolicTaylorFunction& inner,
        const Remainder& fresh_input, const std::vector<Raw>& local_targets,
        PhysicalCompositionBudgetReport<PR>& report,
        const std::vector<Raw>& suggested_thresholds = {});

    //! \brief Capture during the required affine physical composition.
    static auto capture_affine_composition_with_budget(
        const Matrix<Bounds>& output, const Vector<Raw>& offset,
        const Polynomial& outer, const SymbolicTaylorFunction& inner,
        const std::vector<Raw>& local_targets, SymbolicRemainderPolicy physical_policy,
        PhysicalCompositionBudgetReport<PR>& report,
        const std::vector<Raw>& suggested_thresholds = {},
        const Remainder* fresh_input = nullptr);

    //! \brief Experimental ordinary symbolic composition with independent physical Horner budgets.
    //! \details Supports a graded-threshold carried sweeper. Retry only an
    //! offending scalar output with a calibrated positive threshold and,
    //! if necessary, without optional magnitude removal. At most three
    //! evaluations per output; the degree cap and carried sweeper are retained.
    //! On failure no symbolic result is returned and no affine transport
    //! is performed. The target excludes the independent outer error.
    //! An optional vector of positive initial thresholds is capped by the
    //! carried threshold; zero requests the ordinary start. Suggestions
    //! are not certificates and do not alter the carried properties.
    friend SymbolicTaylorFunction compose_with_budget(
        const Polynomial& outer, const SymbolicTaylorFunction& inner,
        const std::vector<Raw>& targets, CompositionBudgetReport<PR>& report,
        const std::vector<Raw>& suggested_thresholds = {}) {
        report = CompositionBudgetReport<PR>{};
        _validate_composition_budgets(outer, inner, targets, suggested_thresholds);
        return _compose_with_symbolic_remainder(outer, inner, nullptr, nullptr, &targets, &report,
                                                &suggested_thresholds);
    }

    //! \brief Use the same physical Horner budget for every output.
    //! \details Preserve the scalar experimental interface and validation.
    friend SymbolicTaylorFunction compose_with_budget(
        const Polynomial& outer, const SymbolicTaylorFunction& inner,
        const Raw& target, CompositionBudgetReport<PR>& report,
        const std::vector<Raw>& suggested_thresholds = {}) {
        report = CompositionBudgetReport<PR>{};
        if (!is_finite(target) || target < Raw(0u, inner.precision()) ||
            target.precision() != inner.precision()) {
            throw std::invalid_argument("Invalid physical composition error budget");
        }
        return compose_with_budget(outer, inner, std::vector<Raw>(outer.result_size(), target),
                                   report, suggested_thresholds);
    }

    //! \brief Compose two symbolic Taylor functions, retaining the inner history.
    //! \details The outer remainder is a new independent contribution and
    //! is added exactly once, without differentiating it. The result uses
    //! the inner policy's budget (the budget of the carried state).
    friend SymbolicTaylorFunction compose(const SymbolicTaylorFunction& outer,
                                          const SymbolicTaylorFunction& inner) {
        return _compose_with_symbolic_remainder(outer._polynomial, inner, &outer._remainder);
    }

    //! \brief Compose in local output coordinates, then map to physical output.
    //! \details Both the polynomial and the remainder are transformed.
    //! Reduce the generator budget only after the output transformation,
    //! since the ranking of useful generators is coordinate dependent.
    //! The output matrix acts on the codomain only; its interpretation
    //! is independent of the function's arguments.
    friend SymbolicTaylorFunction compose_linear_image(
        const Matrix<Bounds>& output, const Polynomial& outer,
        const SymbolicTaylorFunction& inner) {
        return _compose_with_symbolic_remainder(outer, inner, nullptr, &output);
    }

    //! \brief As above, retaining an already correlated local remainder.
    friend SymbolicTaylorFunction compose_linear_image(
        const Matrix<Bounds>& output, const SymbolicTaylorFunction& outer,
        const SymbolicTaylorFunction& inner) {
        return _compose_with_symbolic_remainder(outer._polynomial, inner, &outer._remainder, &output);
    }

    //! \brief Certify ordinary composition with a separately supplied fresh input error.
    //! \details The inner model contains inherited uncertainty only. The caller
    //! supplies any fresh conditioning error as an independent additive input
    //! enclosure, not already included in the inner model. Both contributions
    //! are transported on a certified domain; the fresh one is charged once
    //! in the physical total. The caller decides which input errors are new.
    friend SymbolicTaylorFunction compose_conditioned_with_budget(
        const Polynomial& outer, const SymbolicTaylorFunction& inner,
        const Remainder& fresh_input, const std::vector<Raw>& local_targets,
        PhysicalCompositionBudgetReport<PR>& report,
        const std::vector<Raw>& suggested_thresholds = {}) {
        report = PhysicalCompositionBudgetReport<PR>{};
        _validate_composition_budgets(outer, inner, local_targets, suggested_thresholds);
        const PhysicalCompositionContext context{nullptr, inner._policy, report, &fresh_input};
        return _compose_with_symbolic_remainder(outer, inner, nullptr, nullptr, &local_targets,
                                                &report.local, &suggested_thresholds, &context);
    }

    //! \brief Compose and certify fresh scalar error in affine physical coordinates.
    //! \details Local Horner targets and suggestions index outer outputs.
    //! Return a physical certificate indexed by the rows of output, including
    //! validated translation arithmetic. Integration chooses local targets,
    //! checks physical totals against its own allowances, and decides retries.
    //! The physical generator policy is applied only after mapping and translation.
    //! Old remainder transport is reported separately. If supplied, fresh_input
    //! is an additional independent input error not already contained in inner.
    //! Neither inputs nor their properties are modified. A failure returns no result.
    friend SymbolicTaylorFunction compose_affine_with_budget(
        const Matrix<Bounds>& output, const Vector<Raw>& offset,
        const Polynomial& outer, const SymbolicTaylorFunction& inner,
        const std::vector<Raw>& local_targets, SymbolicRemainderPolicy physical_policy,
        PhysicalCompositionBudgetReport<PR>& report,
        const std::vector<Raw>& suggested_thresholds = {},
        const Remainder* fresh_input = nullptr) {
        report = PhysicalCompositionBudgetReport<PR>{};
        _validate_composition_budgets(outer, inner, local_targets, suggested_thresholds);
        validate_affine_composition_output(output, offset, outer, inner.precision());
        const PhysicalCompositionContext context{&offset, physical_policy, report, fresh_input};
        return _compose_with_symbolic_remainder(outer, inner, nullptr, &output, &local_targets,
                                                &report.local, &suggested_thresholds, &context);
    }

    //! \brief Change the budget and soundly compress the current remainder.
    //! \details The polynomial is unchanged. The Geometry reduction is
    //! applied to every new symbolic result as well as this explicit update.
    void reduce_remainder(SizeType max_generators) {
        _remainder.reduce(max_generators);
        _policy.max_generators = max_generators;
    }

  private:
    Polynomial _polynomial;
    Remainder _remainder;
    SymbolicRemainderPolicy _policy;

    //! \brief Concatenate two independent remainder enclosures in output space.
    //! \details Copy existing columns and residual axes directly; a
    //! zero-padded coordinate is not a new independent generator.
    static SymbolicTaylorFunction _join(const Polynomial& a, const Remainder& ra,
                                        const Polynomial& b, const Remainder& rb,
                                        SymbolicRemainderPolicy policy) {
        ARIADNE_PRECONDITION(a.domain() == b.domain());
        ARIADNE_PRECONDITION(a.precision() == b.precision());
        const SizeType na = a.result_size();
        const SizeType nb = b.result_size();
        const SizeType ga = ra.number_of_generators();
        const SizeType gb = rb.number_of_generators();
        ARIADNE_PRECONDITION(na <= std::numeric_limits<SizeType>::max() - nb);
        ARIADNE_PRECONDITION(ga <= std::numeric_limits<SizeType>::max() - gb);
        const Raw zero(0u, a.precision());
        Vector<Raw> centre(na + nb, zero);
        Vector<Raw> residual(na + nb, zero);
        Matrix<Raw> generators(na + nb, ga + gb, zero);
        for (SizeType i = 0u; i != na; ++i) {
            centre[i] = ra.centre()[i];
            residual[i] = ra.error()[i];
            for (SizeType j = 0u; j != ga; ++j) {
                generators[i][j] = ra.generators()[i][j];
            }
        }
        for (SizeType i = 0u; i != nb; ++i) {
            centre[na + i] = rb.centre()[i];
            residual[na + i] = rb.error()[i];
            for (SizeType j = 0u; j != gb; ++j) {
                generators[na + i][ga + j] = rb.generators()[i][j];
            }
        }
        return SymbolicTaylorFunction(join(a, b), Remainder(centre, generators, residual), policy);
    }

    //! \brief Validate all budgets and suggestions before starting any scalar trial.
    static void _validate_composition_budgets(
        const Polynomial& outer, const SymbolicTaylorFunction& inner,
        const std::vector<Raw>& targets, const std::vector<Raw>& suggested_thresholds) {
        validate_composition_budgets<Raw>(outer.result_size(), inner.precision(), targets, suggested_thresholds);
    }

    //! \brief Per-call physical certificate context; never retained in a model.
    struct PhysicalCompositionContext {
        const Vector<Raw>* offset;
        SymbolicRemainderPolicy physical_policy;
        PhysicalCompositionBudgetReport<PR>& report;
        const Remainder* fresh_input;
    };

    //! \brief Separate the already charged scalar errors from the carried remainder.
    //! \details Map the fresh scalar box as a correlated enclosure, then apply
    //! the affine map to the error-free stored polynomial. The latter arithmetic
    //! yields a new certified scalar error, including the offset addition.
    //! Only the final result applies the physical generator budget.
    static SymbolicTaylorFunction _finish_physical_composition(
        const Matrix<Bounds>* output, const Polynomial& outer,
        Polynomial composed, const Remainder& propagated,
        const Remainder* propagated_fresh, const PhysicalCompositionContext& context) {
        auto& report = context.report;
        const auto pr = composed.precision();
        const Raw zero(0u, pr);
        const Bounds zero_bounds(zero);
        const SizeType local_outputs = composed.result_size();
        Vector<Bounds> scalar_box(local_outputs, zero_bounds);
        for (SizeType j = 0u; j != local_outputs; ++j) {
            const Raw radius = composed.model(j).error().raw();
            scalar_box[j] = Bounds(neg(radius), radius);
        }
        const auto map_remainder = [&](const Remainder& remainder) {
            return output != nullptr ? remainder.linear_image(*output) : remainder;
        };
        const auto fresh = map_remainder(Remainder::from_bounds(scalar_box));
        const auto fresh_box = fresh.bounding_box();
        const auto transported = map_remainder(propagated);
        const auto transported_box = transported.bounding_box();
        std::optional<Remainder> conditioning;
        std::optional<typename Remainder::BoxType> conditioning_box;
        if (propagated_fresh != nullptr) {
            conditioning.emplace(map_remainder(*propagated_fresh));
            conditioning_box.emplace(conditioning->bounding_box());
        }

        // Do not sweep away terms recovered by the accepted Horner trials.
        // Retain the hard degree cap and certify actual reconstruction arithmetic.
        const auto properties = composed.properties();
        composed.clobber();
        composed.set_properties(properties.degree_only_trial());
        Polynomial physical = output != nullptr ? (*output) * composed : std::move(composed);
        for (SizeType i = 0u; i != physical.result_size(); ++i) {
            // Check the optional offset before evaluating Ariadne's
            // numerical comparison, which may overload logical operators.
            if (context.offset != nullptr) {
                if ((*context.offset)[i] != zero) {
                    physical.model(i) += Bounds((*context.offset)[i]);
                }
            }
            Bounds local_radius(zero), horner_radius(zero);
            if (output != nullptr) {
                for (SizeType j = 0u; j != local_outputs; ++j) {
                    const auto weight = abs((*output)[i][j]);
                    local_radius += weight * Bounds(outer.model(j).error().raw());
                    horner_radius += weight * Bounds(report.local.attempts.at(j).back().raw());
                }
            } else {
                local_radius = Bounds(outer.model(i).error().raw());
                horner_radius = Bounds(report.local.attempts.at(i).back().raw());
            }
            const Raw mapped_radius = abs(cast_singleton(fresh_box[i])).upper_raw();
            const Raw arithmetic = physical.model(i).error().raw();
            const Raw conditioning_radius = conditioning_box ? abs(cast_singleton((*conditioning_box)[i])).upper_raw() : zero;
            const Raw total = (Bounds(mapped_radius) + Bounds(arithmetic) + Bounds(conditioning_radius)).upper_raw();
            if (!is_finite(local_radius.upper_raw()) || !is_finite(horner_radius.upper_raw()) ||
                !is_finite(mapped_radius) || !is_finite(arithmetic) || !is_finite(conditioning_radius) ||
                !is_finite(total)) {
                throw std::overflow_error("Nonfinite physical composition certificate");
            }
            report.physical_local_error.push_back(local_radius.upper_raw());
            report.physical_horner_error.push_back(horner_radius.upper_raw());
            report.physical_mapped_scalar_error.push_back(mapped_radius);
            report.physical_output_arithmetic.push_back(arithmetic);
            report.physical_conditioning_error.push_back(conditioning_radius);
            report.physical_total_error.push_back(total);
            report.transported.push_back(cast_singleton(transported_box[i]));
        }
        physical.set_properties(properties);
        auto remainder = transported.minkowski_sum(fresh);
        if (conditioning) {
            remainder = remainder.minkowski_sum(*conditioning);
        }
        SymbolicTaylorFunction result(std::move(physical), std::move(remainder), context.physical_policy);
        report.physical_certified = true;
        return result;
    }

    //! \brief Certified Chen-style composition, shared by both outer representations.
    //! \details For y=p(s), r in R and q the exact outer polynomial,
    //! q(y+r) = q(y)+L*r+integral_0^1 (Dq(y+t*r)-L)*r dt.
    //! The enclosure below uses the mean value integral row by row.
    //! L is a point matrix: any rounding in extracting the degree-one
    //! coefficient is covered by subtracting this very same point L
    //! from the derivative enclosure. No derivative of the unknown
    //! uniform Taylor error is used.
    static SymbolicTaylorFunction _compose_with_symbolic_remainder(
        const Polynomial& outer, const SymbolicTaylorFunction& inner,
        const Remainder* outer_remainder, const Matrix<Bounds>* output = nullptr,
        const std::vector<Raw>* composition_targets = nullptr, CompositionBudgetReport<PR>* budget_report = nullptr,
        const std::vector<Raw>* suggested_thresholds = nullptr,
        const PhysicalCompositionContext* physical_certificate = nullptr,
        std::optional<Polynomial>* captured_polynomial = nullptr,
        const Polynomial* fixed_composition = nullptr) {
        // Only the owning evidence interface can supply a precomposed patch.
        // The owning interface binds both polynomials and, for budgeted
        // replay, the already accepted local trial report. The output map
        // and remainder transport are independently certified on each call.
        if (captured_polynomial != nullptr || fixed_composition != nullptr) {
            ARIADNE_PRECONDITION(outer_remainder == nullptr);
            ARIADNE_PRECONDITION(captured_polynomial == nullptr || fixed_composition == nullptr);
        }
        if (fixed_composition != nullptr) {
            ARIADNE_PRECONDITION(composition_targets == nullptr);
            ARIADNE_PRECONDITION(physical_certificate == nullptr || budget_report != nullptr);
        }
        ARIADNE_PRECONDITION(outer.argument_size() == inner.result_size());
        ARIADNE_PRECONDITION(outer.precision() == inner.precision());
        const PR pr = inner.precision();
        const Raw zero(0u, pr);
        const Bounds zero_bounds(zero);
        const SizeType inputs = outer.argument_size();
        const SizeType outputs = outer.result_size();
        const BoxDomainType outer_domain = outer.domain();
        const auto polynomial_range = inner._polynomial.range();
        const auto remainder_box = inner._remainder.bounding_box();
        const Remainder* fresh_input = physical_certificate != nullptr ? physical_certificate->fresh_input : nullptr;
        std::optional<typename Remainder::BoxType> fresh_input_box;
        std::optional<Vector<Bounds>> fresh_delta;
        if (fresh_input != nullptr) {
            if (fresh_input->dimension() != inputs || fresh_input->precision() != pr) {
                throw std::invalid_argument("Incompatible fresh conditioning error");
            }
            fresh_input_box.emplace(fresh_input->bounding_box());
            fresh_delta.emplace(inputs, zero_bounds);
        }
        Vector<Bounds> delta(inputs, zero_bounds);
        Vector<Bounds> normalized_segment(inputs, zero_bounds);
        Vector<Bounds> radii(inputs, zero_bounds);
        bool has_increment = false;

        for (SizeType j = 0u; j != inputs; ++j) {
            const Bounds p_range = cast_singleton(polynomial_range[j]);
            const Bounds r_range = cast_singleton(remainder_box[j]);
            const Bounds perturbed = p_range + r_range;
            // Both the unperturbed and perturbed points must lie in D.
            // Compare exact dyadic endpoints rather than converting the
            // segment to DP, which could spuriously lose MP information.
            Raw lower = p_range.lower_raw() < perturbed.lower_raw()
                          ? p_range.lower_raw()
                          : perturbed.lower_raw();
            Raw upper = p_range.upper_raw() > perturbed.upper_raw()
                          ? p_range.upper_raw()
                          : perturbed.upper_raw();
            if (fresh_input_box) {
                // Certify both segments p -> p+h and p+h -> p+h+f.
                // Checking only the final sum could hide an intermediate
                // point outside the certified outer domain.
                const Bounds f_range = cast_singleton((*fresh_input_box)[j]);
                const Bounds full = perturbed + f_range;
                if (full.lower_raw() < lower) {
                    lower = full.lower_raw();
                }
                if (full.upper_raw() > upper) {
                    upper = full.upper_raw();
                }
                (*fresh_delta)[j] = f_range;
                if (f_range.lower_raw() != zero || f_range.upper_raw() != zero) {
                    has_increment = true;
                }
            }
            const auto& coordinate_domain = outer_domain[j];
            if (!is_finite(lower) || !is_finite(upper) ||
                !is_finite(coordinate_domain.lower_bound()) || !is_finite(coordinate_domain.upper_bound()) ||
                Dyadic(lower) < Dyadic(coordinate_domain.lower_bound()) ||
                Dyadic(upper) > Dyadic(coordinate_domain.upper_bound())) {
                throw DomainException("symbolic Taylor composition: segment outside outer domain");
            }
            delta[j] = r_range;
            if (r_range.lower_raw() != zero || r_range.upper_raw() != zero) {
                has_increment = true;
            }
            // Singleton physical coordinates are normalized to zero by
            // the existing Taylor calculus. The domain check forces r=0
            // in such a coordinate, so its physical derivative is unused.
            if (coordinate_domain.lower_bound() != coordinate_domain.upper_bound()) {
                const Bounds radius(rad(coordinate_domain), pr);
                ARIADNE_PRECONDITION(is_finite(radius.lower_raw()) &&
                                     is_finite(radius.upper_raw()) && radius.lower_raw() > zero);
                radii[j] = radius;
                normalized_segment[j] = unscale(Bounds(lower, upper), coordinate_domain);
            }
        }

        // Reuse ordinary scaled composition, now that the entire segment
        // (including the polynomial alone) has been checked. The outer
        // scalar error remains in this composition, not in the derivative.
        // Detailed records are restricted to ordinary symbolic composition;
        // mapped output needs a separate physical error certificate.
        auto* diagnostics = TaylorCompositionDetail::active<PR>;
        const bool capture = diagnostics != nullptr && diagnostics->capture_symbolic &&
                             diagnostics->precision() == pr && outer_remainder == nullptr && output == nullptr &&
                             physical_certificate == nullptr && fixed_composition == nullptr;
        TaylorCompositionDetail::SymbolicCompositionSample<PR> sample;
        Polynomial composed = [&] {
            if (fixed_composition != nullptr) {
                return *fixed_composition;
            }
            if (composition_targets != nullptr) {
                ARIADNE_PRECONDITION(budget_report != nullptr && outer_remainder == nullptr &&
                                     (output == nullptr || physical_certificate != nullptr));
                return compose_polynomial_with_budget<Raw>(outer, inner._polynomial, *composition_targets,
                                                           *budget_report, capture ? &sample.scalars : nullptr,
                                                           suggested_thresholds);
            }
            if (capture) {
                const TaylorCompositionDetail::ScopedScalarSamples<PR> scope(*diagnostics, sample.scalars);
                return unchecked_compose(outer, inner._polynomial);
            }
            return unchecked_compose(outer, inner._polynomial);
        }();
        if (captured_polynomial != nullptr) {
            // Save before absorption or generator reduction. The local scalar
            // radii belong to this fixed polynomial substitution, not to the
            // changing affine input remainder.
            captured_polynomial->emplace(composed);
        }
        Remainder propagated(outputs, pr);
        std::optional<Remainder> propagated_fresh;
        if (fresh_input != nullptr) {
            propagated_fresh.emplace(outputs, pr);
        }
        if (has_increment) {
            Polynomial outer_polynomial(outer);
            outer_polynomial.clobber();
            const Polynomial& exact_outer = outer_polynomial;
            Matrix<Raw> linear(outputs, inputs, zero);
            Vector<Bounds> nonlinear(outputs, zero_bounds);
            std::optional<Vector<Bounds>> fresh_nonlinear;
            if (fresh_delta) {
                fresh_nonlinear.emplace(outputs, zero_bounds);
            }
            const Vector<Bounds>& segment = normalized_segment;
            const Vector<Bounds>& remainder_intervals = delta;
            const Vector<Bounds>& domain_radii = radii;
            for (SizeType i = 0u; i != outputs; ++i) {
                const auto& model = exact_outer.model(i);
                // Reuse the existing validated polynomial gradient.
                const auto gradient_range = gradient(model, segment);
                Bounds increment(zero), fresh_increment(zero);
                for (SizeType j = 0u; j != inputs; ++j) {
                    const Bounds r = remainder_intervals[j];
                    const Bounds f = fresh_delta ? static_cast<Bounds>((*fresh_delta)[j]) : zero_bounds;
                    if (r.lower_raw() == zero && r.upper_raw() == zero &&
                        f.lower_raw() == zero && f.upper_raw() == zero) {
                        continue;
                    }
                    const Bounds radius = domain_radii[j];
                    const Bounds coefficient = Bounds(model[MultiIndex::unit(inputs, j)]) / radius;
                    ARIADNE_PRECONDITION(is_finite(coefficient.lower_raw()) && is_finite(coefficient.upper_raw()));
                    const Raw point = coefficient.lower_raw();
                    linear[i][j] = point;
                    const Bounds difference = gradient_range[j] / radius - Bounds(point);
                    if (r.lower_raw() != zero || r.upper_raw() != zero) {
                        increment += difference * r;
                    }
                    if (fresh_delta && (f.lower_raw() != zero || f.upper_raw() != zero)) {
                        fresh_increment += difference * f;
                    }
                }
                nonlinear[i] = increment;
                if (fresh_nonlinear) {
                    (*fresh_nonlinear)[i] = fresh_increment;
                }
            }
            propagated = inner._remainder.linear_image(linear).minkowski_sum(Remainder::from_bounds(nonlinear));
            if (fresh_input != nullptr) {
                propagated_fresh = fresh_input->linear_image(linear).minkowski_sum(Remainder::from_bounds(*fresh_nonlinear));
            }
        }
        if (outer_remainder != nullptr) {
            propagated = propagated.minkowski_sum(*outer_remainder);
        }
        if (physical_certificate != nullptr) {
            return _finish_physical_composition(output, outer, std::move(composed), propagated,
                                                propagated_fresh ? &*propagated_fresh : nullptr, *physical_certificate);
        }
        if (output != nullptr) {
            ARIADNE_PRECONDITION(output->column_size() == outputs);
            const SymbolicTaylorFunction local(std::move(composed), std::move(propagated),
                                               SymbolicRemainderPolicy(std::numeric_limits<SizeType>::max()));
            return SymbolicTaylorFunction((*output) * local._polynomial,
                                          local._remainder.linear_image(*output), inner._policy);
        }
        if (capture) {
            // Complete the numerical result before additional diagnostic
            // bounding-box evaluations, and retain the unreduced transport.
            const Remainder transported(propagated);
            SymbolicTaylorFunction result(std::move(composed), std::move(propagated), inner._policy);
            const auto transported_box = transported.bounding_box();
            const auto result_box = result._remainder.bounding_box();
            for (SizeType i = 0u; i != inputs; ++i) {
                const Bounds interval = cast_singleton(remainder_box[i]);
                sample.input_bounds.emplace_back(interval.lower_raw(), interval.upper_raw());
            }
            for (SizeType i = 0u; i != outputs; ++i) {
                const Bounds carried = cast_singleton(transported_box[i]);
                const Bounds final = cast_singleton(result_box[i]);
                sample.transported_bounds.emplace_back(carried.lower_raw(), carried.upper_raw());
                sample.result_bounds.emplace_back(final.lower_raw(), final.upper_raw());
                sample.terms.push_back(result._polynomial.model(i).number_of_terms());
            }
            diagnostics->symbolic_samples.push_back(std::move(sample));
            return result;
        }
        return SymbolicTaylorFunction(std::move(composed), std::move(propagated), inner._policy);
    }

    //! \brief Transfer scalar error boxes to independent symbolic generators.
    //! \details Copy each radius before resetting the scalar errors.
    //! The radius is already an outward bound at the working precision.
    //! Do not discard errors or add an already transferred error twice.
    void _absorb_scalar_errors() {
        const PR pr = precision();
        const Raw zero(0u, pr);
        Vector<Bounds> local(result_size(), Bounds(0u, pr));
        bool nonzero = false;
        for (SizeType i = 0u; i != result_size(); ++i) {
            const Raw radius = _polynomial.model(i).error().raw();
            ARIADNE_PRECONDITION(is_finite(radius) && radius >= zero && radius.precision() == pr);
            if (radius != zero) {
                local[i] = Bounds(neg(radius), radius);
                nonzero = true;
            }
        }
        if (nonzero) {
            _remainder = _remainder.minkowski_sum(Remainder::from_bounds(local));
            _polynomial.clobber();
        }
    }
};

//! \brief Evidence for reuse of symbolic composition on fixed charts.
//! \details Symbolic inner models have zero independent scalar errors. With
//! fixed point polynomials and unchanged outer errors, the entire ordinary
//! polynomial substitution (including its certified scalar arithmetic errors)
//! is independent of the carried affine remainder. Retain that result rather
//! than a redundant scalar-radius trace. Recompute domain containment and
//! nonlinear/linear transport for the new remainder through the original
//! composition kernel. Never reuse a gradient bound from a different segment.
//! The evidence owns the operands and does not accept a replacement polynomial.
template<class F>
class SymbolicTaylorFunction<F>::CompositionEvidence {
    friend class SymbolicTaylorFunction<F>;
    Polynomial _outer;
    Polynomial _inner;
    Polynomial _composed;
    SymbolicRemainderPolicy _policy;
    std::optional<CompositionBudgetReport<PR>> _local_budget;

    CompositionEvidence(const Polynomial& outer, const SymbolicTaylorFunction& inner,
                        Polynomial composed, std::optional<CompositionBudgetReport<PR>> local_budget = std::nullopt)
        : _outer(outer), _inner(inner._polynomial), _composed(std::move(composed)),
          _policy(inner._policy), _local_budget(std::move(local_budget)) {}

    bool compatible(const Remainder& remainder) const {
        return remainder.dimension() == _inner.result_size() && remainder.precision() == _inner.precision();
    }

    //! \brief Shared replay of the fixed local substitution; never run new Horner trials.
    std::optional<SymbolicTaylorFunction<F>> replay_impl(
        const Remainder& remainder, const Matrix<Bounds>* output,
        CompositionBudgetReport<PR>* local_report,
        const PhysicalCompositionContext* physical_context) const {
        if (!compatible(remainder))
            return std::nullopt;
        if (physical_context != nullptr && physical_context->fresh_input != nullptr &&
            !compatible(*physical_context->fresh_input))
            return std::nullopt;
        if (local_report != nullptr) {
            if (!_local_budget)
                return std::nullopt;
            *local_report = *_local_budget;
            local_report->reused_local_evidence = true;
        }
        const SymbolicTaylorFunction<F> inner(_inner, remainder, _policy);
        try {
            return SymbolicTaylorFunction<F>::_compose_with_symbolic_remainder(
                _outer, inner, nullptr, output, nullptr, local_report, nullptr,
                physical_context, nullptr, &_composed);
        } catch (const DomainException&) {
            if (local_report != nullptr)
                *local_report = CompositionBudgetReport<PR>{};
            return std::nullopt;
        }
    }

  public:
    //! \brief Check whether an externally supplied candidate has the fixed operands.
    //! \details The inherited affine remainder is deliberately not compared.
    bool matches(const Polynomial& outer, const SymbolicTaylorFunction<F>& inner) const {
        return inner._policy.max_generators == _policy.max_generators &&
               fixed_composition_operand_matches(_outer, outer, true) &&
               fixed_composition_operand_matches(_inner, inner._polynomial, true);
    }

    //! \brief Check a possibly changed local allocation against captured evidence.
    bool accepts_local_budget(const std::vector<Raw>& targets) const {
        return _local_budget && accepts_composition_budget(*_local_budget, targets, _outer.result_size(), _inner.precision());
    }

    //! \brief Replay with a new independent affine remainder on the fixed inner polynomial.
    //! \details The replacement is interpreted in the original physical output
    //! coordinates and reduced according to the original policy. Reject a
    //! mismatched dimension/precision or an uncertified segment. Local scalar
    //! errors are absorbed once by the ordinary result constructor.
    std::optional<SymbolicTaylorFunction<F>> replay(const Remainder& remainder) const {
        if (_local_budget)
            return std::nullopt;
        return replay_impl(remainder, nullptr, nullptr, nullptr);
    }

    //! \brief Reuse the original accepted local trials with new inherited uncertainty.
    //! \details The captured targets are fixed; the historical trial records
    //! are explicitly marked reused, rather than counted as new evaluations.
    std::optional<SymbolicTaylorFunction<F>> replay_with_budget(
        const Remainder& remainder, CompositionBudgetReport<PR>& report) const {
        report = CompositionBudgetReport<PR>{};
        return replay_impl(remainder, nullptr, &report, nullptr);
    }

    //! \brief Recompute conditioning transport and physical error certification.
    std::optional<SymbolicTaylorFunction<F>> replay_conditioned_with_budget(
        const Remainder& remainder, const Remainder& fresh_input,
        PhysicalCompositionBudgetReport<PR>& report) const {
        report = PhysicalCompositionBudgetReport<PR>{};
        const PhysicalCompositionContext context{nullptr, _policy, report, &fresh_input};
        return replay_impl(remainder, nullptr, &report.local, &context);
    }

    //! \brief Recompute affine output reconstruction and fresh physical error evidence.
    //! \details The output map is not part of the local substitution certificate.
    //! It may change, but its validation and arithmetic are repeated.
    std::optional<SymbolicTaylorFunction<F>> replay_affine_with_budget(
        const Remainder& remainder, const Matrix<Bounds>& output, const Vector<Raw>& offset,
        SymbolicRemainderPolicy physical_policy, PhysicalCompositionBudgetReport<PR>& report,
        const Remainder* fresh_input = nullptr) const {
        report = PhysicalCompositionBudgetReport<PR>{};
        validate_affine_composition_output(output, offset, _outer, _inner.precision());
        const PhysicalCompositionContext context{&offset, physical_policy, report, fresh_input};
        return replay_impl(remainder, &output, &report.local, &context);
    }

    //! \brief Guarded affine replay for a new candidate and its actual local allocation.
    //! \details Return no result on an identity or budget mismatch so that
    //! the caller can perform an ordinary composition. Physical acceptance
    //! remains a separate obligation of the caller.
    std::optional<SymbolicTaylorFunction<F>> replay_affine_with_budget(
        const Matrix<Bounds>& output, const Vector<Raw>& offset,
        const Polynomial& outer, const SymbolicTaylorFunction<F>& inner,
        const std::vector<Raw>& targets, SymbolicRemainderPolicy physical_policy,
        PhysicalCompositionBudgetReport<PR>& report, const Remainder* fresh_input = nullptr) const {
        report = PhysicalCompositionBudgetReport<PR>{};
        if (!matches(outer, inner) || !accepts_local_budget(targets))
            return std::nullopt;
        return replay_affine_with_budget(inner.symbolic_remainder(), output, offset, physical_policy, report, fresh_input);
    }
};

template<class F>
auto SymbolicTaylorFunction<F>::capture_composition(const Polynomial& outer, const SymbolicTaylorFunction& inner) {
    std::optional<Polynomial> captured;
    auto result = _compose_with_symbolic_remainder(
        outer, inner, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, &captured);
    return std::make_pair(std::move(result), CompositionEvidence(outer, inner, std::move(captured.value())));
}

template<class F>
auto SymbolicTaylorFunction<F>::capture_composition_with_budget(
    const Polynomial& outer, const SymbolicTaylorFunction& inner,
    const std::vector<Raw>& targets, CompositionBudgetReport<PR>& report,
    const std::vector<Raw>& suggested_thresholds) {
    report = CompositionBudgetReport<PR>{};
    _validate_composition_budgets(outer, inner, targets, suggested_thresholds);
    std::optional<Polynomial> captured;
    auto result = _compose_with_symbolic_remainder(
        outer, inner, nullptr, nullptr, &targets, &report, &suggested_thresholds, nullptr, &captured);
    return std::make_pair(std::move(result), CompositionEvidence(outer, inner, std::move(captured.value()), report));
}

template<class F>
auto SymbolicTaylorFunction<F>::capture_conditioned_composition_with_budget(
    const Polynomial& outer, const SymbolicTaylorFunction& inner,
    const Remainder& fresh_input, const std::vector<Raw>& local_targets,
    PhysicalCompositionBudgetReport<PR>& report, const std::vector<Raw>& suggested_thresholds) {
    report = PhysicalCompositionBudgetReport<PR>{};
    _validate_composition_budgets(outer, inner, local_targets, suggested_thresholds);
    const PhysicalCompositionContext context{nullptr, inner._policy, report, &fresh_input};
    std::optional<Polynomial> captured;
    auto result = _compose_with_symbolic_remainder(
        outer, inner, nullptr, nullptr, &local_targets, &report.local, &suggested_thresholds, &context, &captured);
    return std::make_pair(std::move(result), CompositionEvidence(outer, inner, std::move(captured.value()), report.local));
}

template<class F>
auto SymbolicTaylorFunction<F>::capture_affine_composition_with_budget(
    const Matrix<Bounds>& output, const Vector<Raw>& offset,
    const Polynomial& outer, const SymbolicTaylorFunction& inner,
    const std::vector<Raw>& local_targets, SymbolicRemainderPolicy physical_policy,
    PhysicalCompositionBudgetReport<PR>& report, const std::vector<Raw>& suggested_thresholds,
    const Remainder* fresh_input) {
    report = PhysicalCompositionBudgetReport<PR>{};
    _validate_composition_budgets(outer, inner, local_targets, suggested_thresholds);
    validate_affine_composition_output(output, offset, outer, inner.precision());
    const PhysicalCompositionContext context{&offset, physical_policy, report, fresh_input};
    std::optional<Polynomial> captured;
    auto result = _compose_with_symbolic_remainder(
        outer, inner, nullptr, &output, &local_targets, &report.local, &suggested_thresholds, &context, &captured);
    return std::make_pair(std::move(result), CompositionEvidence(outer, inner, std::move(captured.value()), report.local));
}

} // namespace TaylorRemainderDetail

namespace TaylorRemainderDetail {

//! \brief Assemble independent inherited radii using the ordinary interval contract.
template<class F>
auto finish_interval_composition(ValidatedVectorMultivariateTaylorFunctionModel<F> local,
                                 const std::vector<F>& inherited) {
    using E = typename ValidatedVectorMultivariateTaylorFunctionModel<F>::ErrorType;
    for (SizeType i = 0u; i != local.result_size(); ++i)
        local.model(i).error() += E(inherited[i]);
    return local;
}

//! \brief Common affine reconstruction and fresh physical error certificate.
template<class F>
auto finish_interval_affine_composition(
    const Matrix<FloatBounds<typename F::PrecisionType>>& output, const Vector<F>& offset,
    const ValidatedVectorMultivariateTaylorFunctionModel<F>& outer,
    ValidatedVectorMultivariateTaylorFunctionModel<F> local, const std::vector<F>& inherited,
    PhysicalCompositionBudgetReport<typename F::PrecisionType>& report) {
    using PR = typename F::PrecisionType;
    using X = FloatBounds<PR>;
    using P = ValidatedVectorMultivariateTaylorFunctionModel<F>;
    using E = typename P::ErrorType;
    const PR pr = local.precision();
    const F zero(0u, pr);
    std::vector<F> fresh;
    fresh.reserve(local.result_size());
    for (SizeType j = 0u; j != local.result_size(); ++j)
        fresh.push_back(local.model(j).error().raw());
    // Preserve the polynomial certified by the accepted Horner trials.
    // The affine reconstruction must not reapply the baseline threshold.
    const auto properties = local.properties();
    local.clobber();
    local.set_properties(properties.degree_only_trial());
    P physical = output * local;
    for (SizeType i = 0u; i != physical.result_size(); ++i) {
        if (offset[i] != zero)
            physical.model(i) += X(offset[i]);
        X mapped_local(zero), mapped_horner(zero), mapped_fresh(zero), transported(zero);
        for (SizeType j = 0u; j != local.result_size(); ++j) {
            const X weight = abs(output[i][j]);
            mapped_local += weight * X(outer.model(j).error().raw());
            mapped_horner += weight * X(report.local.attempts.at(j).back().raw());
            mapped_fresh += weight * X(fresh[j]);
            transported += weight * X(inherited[j]);
        }
        const F arithmetic = physical.model(i).error().raw();
        const F total = (mapped_fresh + X(arithmetic)).upper_raw();
        const F inherited_radius = transported.upper_raw();
        if (!is_finite(total) || !is_finite(inherited_radius) ||
            !is_finite(mapped_local.upper_raw()) || !is_finite(mapped_horner.upper_raw()))
            throw std::overflow_error("Nonfinite affine interval composition certificate");
        report.physical_local_error.push_back(mapped_local.upper_raw());
        report.physical_horner_error.push_back(mapped_horner.upper_raw());
        report.physical_mapped_scalar_error.push_back(mapped_fresh.upper_raw());
        report.physical_output_arithmetic.push_back(arithmetic);
        report.physical_conditioning_error.push_back(zero);
        report.physical_total_error.push_back(total);
        report.transported.emplace_back(neg(inherited_radius), inherited_radius);
        physical.model(i).set_error(E(total) + E(inherited_radius));
    }
    physical.set_properties(properties);
    report.physical_certified = true;
    return physical;
}

//! \brief Own fixed interval composition operands and accepted local budget evidence.
//! \details Only independent inherited radii may change. The original local
//! Horner budget is fixed. Reuse the same certified polynomial and trial history,
//! while recomputing the interval transport and (if requested) affine certificate.
//! No symbolic object, artificial argument or new Horner evaluation is required.
template<class F>
class IntervalCompositionEvidence {
  public:
    using PR = typename F::PrecisionType;
    using Polynomial = ValidatedVectorMultivariateTaylorFunctionModel<F>;
    using Radius = FloatError<PR>;

  private:
    Polynomial _outer;
    Polynomial _inner;
    Polynomial _local;
    CompositionBudgetReport<PR> _local_budget;
    using Parts = std::pair<Polynomial, std::vector<F>>;

    IntervalCompositionEvidence(const Polynomial& outer, const Polynomial& inner,
                                const Polynomial& local, const CompositionBudgetReport<PR>& report)
        : _outer(outer), _inner(inner), _local(local), _local_budget(report) {}

    std::optional<Parts> replay_parts(const std::vector<Radius>& errors,
                                      CompositionBudgetReport<PR>& report) const {
        if (errors.size() != _inner.result_size())
            return std::nullopt;
        auto inner = _inner;
        for (SizeType i = 0u; i != errors.size(); ++i) {
            if (!TaylorCompositionDetail::valid_remainder_radius(errors[i], _inner.precision()))
                return std::nullopt;
            inner.model(i).set_error(errors[i]);
        }
        try {
            auto parts = interval_composition_parts_impl(_outer, inner, [&](const Polynomial&) { return _local; });
            report = _local_budget;
            report.reused_local_evidence = true;
            return parts;
        } catch (const DomainException&) {
            return std::nullopt;
        }
    }

  public:
    //! \brief Capture as part of the required ordinary budgeted composition.
    static auto capture(const Polynomial& outer, const Polynomial& inner,
                        const std::vector<F>& targets, CompositionBudgetReport<PR>& report,
                        const std::vector<F>& suggestions = {}) {
        report = CompositionBudgetReport<PR>{};
        auto [local, inherited] = interval_composition_parts(outer, inner, targets, report, suggestions);
        IntervalCompositionEvidence evidence(outer, inner, local, report);
        auto result = finish_interval_composition(std::move(local), inherited);
        return std::make_pair(std::move(result), std::move(evidence));
    }

    //! \brief Capture during the required affine physical composition.
    static auto capture_affine(
        const Matrix<FloatBounds<PR>>& output, const Vector<F>& offset,
        const Polynomial& outer, const Polynomial& inner,
        const std::vector<F>& targets, PhysicalCompositionBudgetReport<PR>& report,
        const std::vector<F>& suggestions = {}) {
        report = PhysicalCompositionBudgetReport<PR>{};
        validate_affine_composition_output(output, offset, outer, inner.precision());
        auto [local, inherited] = interval_composition_parts(outer, inner, targets, report.local, suggestions);
        IntervalCompositionEvidence evidence(outer, inner, local, report.local);
        auto result = finish_interval_affine_composition(output, offset, outer, std::move(local), inherited, report);
        return std::make_pair(std::move(result), std::move(evidence));
    }

    //! \brief Check an external candidate against the fixed operands.
    //! \details Inner scalar radii are replaced during replay, not compared.
    bool matches(const Polynomial& outer, const Polynomial& inner) const {
        return fixed_composition_operand_matches(_outer, outer, true) &&
               fixed_composition_operand_matches(_inner, inner, false);
    }

    //! \brief Check a possibly changed local allocation against captured evidence.
    bool accepts_local_budget(const std::vector<F>& targets) const {
        return accepts_composition_budget(_local_budget, targets, _outer.result_size(), _inner.precision());
    }

    //! \brief Reuse accepted local trials and independently certify new inherited radii.
    std::optional<Polynomial> replay(const std::vector<Radius>& errors, CompositionBudgetReport<PR>& report) const {
        report = CompositionBudgetReport<PR>{};
        auto parts = replay_parts(errors, report);
        if (!parts)
            return std::nullopt;
        return finish_interval_composition(std::move(parts->first), parts->second);
    }

    //! \brief Revalidate the output map and recompute its physical certificate.
    std::optional<Polynomial> replay_affine(
        const std::vector<Radius>& errors, const Matrix<FloatBounds<PR>>& output, const Vector<F>& offset,
        PhysicalCompositionBudgetReport<PR>& report) const {
        report = PhysicalCompositionBudgetReport<PR>{};
        validate_affine_composition_output(output, offset, _outer, _inner.precision());
        auto parts = replay_parts(errors, report.local);
        if (!parts)
            return std::nullopt;
        return finish_interval_affine_composition(output, offset, _outer, std::move(parts->first), parts->second, report);
    }

    //! \brief Guarded affine replay for the candidate and its actual allocation.
    std::optional<Polynomial> replay_affine(
        const Matrix<FloatBounds<PR>>& output, const Vector<F>& offset,
        const Polynomial& outer, const Polynomial& inner, const std::vector<F>& targets,
        PhysicalCompositionBudgetReport<PR>& report) const {
        report = PhysicalCompositionBudgetReport<PR>{};
        if (!matches(outer, inner) || !accepts_local_budget(targets))
            return std::nullopt;
        std::vector<Radius> errors;
        errors.reserve(inner.result_size());
        for (SizeType i = 0u; i != inner.result_size(); ++i) {
            errors.push_back(inner.model(i).error());
        }
        return replay_affine(errors, output, offset, report);
    }
};

} // namespace TaylorRemainderDetail

//! \brief Budgeted ordinary interval composition, with native Taylor output.
//! \details The Horner report excludes both the outer uniform radius and
//! the inherited inner error. The returned model includes all three.
template<class F>
auto compose_with_budget(
    const ValidatedVectorMultivariateTaylorFunctionModel<F>& outer,
    const ValidatedVectorMultivariateTaylorFunctionModel<F>& inner,
    const std::vector<F>& targets,
    TaylorRemainderDetail::CompositionBudgetReport<typename F::PrecisionType>& report,
    const std::vector<F>& suggestions = {}) {
    report = TaylorRemainderDetail::CompositionBudgetReport<typename F::PrecisionType>{};
    auto [local, inherited] = TaylorRemainderDetail::interval_composition_parts<F>(
        outer, inner, targets, report, suggestions);
    return TaylorRemainderDetail::finish_interval_composition(std::move(local), inherited);
}

//! \brief Budgeted interval composition in affine physical coordinates.
//! \details Map inherited and fresh independent radii separately.
template<class F>
auto compose_affine_with_budget(
    const Matrix<FloatBounds<typename F::PrecisionType>>& output,
    const Vector<F>& offset,
    const ValidatedVectorMultivariateTaylorFunctionModel<F>& outer,
    const ValidatedVectorMultivariateTaylorFunctionModel<F>& inner,
    const std::vector<F>& local_targets,
    TaylorRemainderDetail::PhysicalCompositionBudgetReport<typename F::PrecisionType>& report,
    const std::vector<F>& suggestions = {}) {
    report = TaylorRemainderDetail::PhysicalCompositionBudgetReport<typename F::PrecisionType>{};
    TaylorRemainderDetail::validate_affine_composition_output(output, offset, outer, inner.precision());
    auto [local, inherited] = TaylorRemainderDetail::interval_composition_parts<F>(
        outer, inner, local_targets, report.local, suggestions);
    return TaylorRemainderDetail::finish_interval_affine_composition(
        output, offset, outer, std::move(local), inherited, report);
}

//! \brief Expose up to one new argument per nonzero coordinate remainder.
//! \details Visit finite coordinate directions in output order. Unexposed
//! radii stay as uniform errors in their original outputs.
template<class F>
ValidatedVectorMultivariateTaylorFunctionModel<F>
    expose_remainder(const ValidatedVectorMultivariateTaylorFunctionModel<F>& function,
                     SizeType max_new_parameters = std::numeric_limits<SizeType>::max()) {
    if (max_new_parameters == 0u) {
        return function;
    }
    using Remainder = AffineRemainder<typename F::PrecisionType>;
    const SizeType dimension = function.result_size();
    const F zero(0u, function.precision());
    Vector<F> radii(dimension, zero);
    for (SizeType i = 0u; i != dimension; ++i) {
        const F radius = function.model(i).error().raw();
        if (is_finite(radius)) {
            radii[i] = radius;
        }
    }
    const Remainder remainder(Vector<F>(dimension, zero), Matrix<F>(dimension, 0u, zero), radii);
    auto [result, retained] = TaylorRemainderDetail::parameterize_remainder(function, remainder, max_new_parameters, false);
    for (SizeType i = 0u; i != dimension; ++i) {
        if (radii[i] != retained.error()[i]) {
            result.model(i).set_error(0u);
        }
    }
    return result;
}

//! \brief Expose all nonzero directions of a symbolic remainder.
template<class F>
auto expose_remainder(const TaylorRemainderDetail::SymbolicTaylorFunction<F>& function) {
    return function.expose_remainder();
}

//! \brief Expose up to the given number of directions of a symbolic remainder.
template<class F>
auto expose_remainder(const TaylorRemainderDetail::SymbolicTaylorFunction<F>& function, SizeType max_new_parameters) {
    return function.expose_remainder(max_new_parameters);
}

//! \brief Transfer selected normalized monomials to the interval remainder.
//! \details Add a symmetric error bound for each output, keeping the
//! physical domain and all unselected terms.
template<class F>
auto discard_terms(const ValidatedVectorMultivariateTaylorFunctionModel<F>& function,
                   const std::vector<MultiIndex>& terms) {
    if (terms.empty()) {
        return function;
    }
    auto [polynomial, removed] = TaylorRemainderDetail::extract_terms(function, terms);
    const auto box = removed.bounding_box();
    for (SizeType i = 0u; i != function.result_size(); ++i) {
        const auto radius = abs(cast_singleton(box[i])).upper_raw();
        polynomial.model(i).set_error(function.model(i).error() + Error<F>(radius));
    }
    return polynomial;
}

//! \brief Transfer selected normalized monomials to the affine remainder.
template<class F>
auto discard_terms(const TaylorRemainderDetail::SymbolicTaylorFunction<F>& function,
                   const std::vector<MultiIndex>& terms) {
    return function.discard_terms(terms);
}

//! \brief Select the interval policy at a construction boundary.
//! \details Returns the original type by value. Ordinary interval
//! code does not need to call this function at all.
template<class F>
ValidatedVectorTaylorFunction<F, IntervalRemainderPolicy>
    make_taylor_function_with_remainder(ValidatedVectorMultivariateTaylorFunctionModel<F> function,
                                        IntervalRemainderPolicy) {
    return function;
}

//! \brief Select symbolic tracking at a construction boundary.
//! \details Reuse the supplied Taylor patch; transfer its scalar
//! errors into correlated storage and enforce the configured budget.
template<class F>
ValidatedVectorTaylorFunction<F, SymbolicRemainderPolicy>
    make_taylor_function_with_remainder(ValidatedVectorMultivariateTaylorFunctionModel<F> function,
                                        SymbolicRemainderPolicy policy) {
    return ValidatedVectorTaylorFunction<F, SymbolicRemainderPolicy>::from_taylor_function(std::move(function), policy);
}

} // namespace Ariadne

#endif // ARIADNE_TAYLOR_REMAINDER_POLICY_HPP
