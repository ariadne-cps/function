/***************************************************************************
 *            function/taylor_composition_evidence.hpp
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

/** @file function/taylor_composition_evidence.hpp
 *  @brief Certified Taylor composition remainder evidence and temporary error telemetry.
 */
#ifndef ARIADNE_TAYLOR_COMPOSITION_EVIDENCE_HPP
#define ARIADNE_TAYLOR_COMPOSITION_EVIDENCE_HPP

#include <cstddef>
#include <optional>
#include <stdexcept>
#include <type_traits>
#include <utility>
#include <variant>
#include <vector>

#include "numeric/float_error.hpp"

namespace Ariadne::TaylorCompositionDetail {

//! \brief Apply the existing local FMA remainder propagation in its certified order.
template<class E>
std::pair<E, E> propagate_fma_remainder(E& result, const E& left_mass, const E& right_mass,
                                        const E& left_error, const E& right_error) {
    const auto cross = left_error * right_error;
    result += cross;
    const auto linear = left_mass * right_error + right_mass * left_error;
    result += linear;
    return {cross, linear};
}

//! \brief Check a finite native radius without converting its precision.
template<class PR>
bool valid_remainder_radius(const FloatError<PR>& value, PR precision) {
    return value.precision() == precision && is_finite(value.raw()) && value.raw() >= 0;
}

//! \brief Bound the nonnegative coefficient charges added to an actual stored radius.
//! \details The caller must establish the additive-charge contract: the total
//! is an upper bound on the exact stored inherited radius plus all fixed
//! coefficient charges. This is not subtraction of an estimated propagated error.
template<class PR>
std::optional<FloatError<PR>> fixed_coefficient_charge(const FloatError<PR>& inherited,
                                                       const FloatError<PR>& total) {
    const auto precision = inherited.precision();
    if (!valid_remainder_radius(inherited, precision) || !valid_remainder_radius(total, precision) ||
        total.raw() < inherited.raw()) {
        return std::nullopt;
    }
    const FloatError<PR> charge(sub(up, total.raw(), inherited.raw()));
    if (!valid_remainder_radius(charge, precision))
        return std::nullopt;
    return charge;
}

//! \brief Local remainder transfer for the fixed result of an addition or subtraction.
//! \details Both signs have the same symmetric remainder transfer. The caller
//! must retain the original operand and result polynomials and their unit chart.
//! This does not certify reuse of a different polynomial or a fresh sweep.
template<class PR>
class AdditiveRemainderEvidence {
    using Radius = FloatError<PR>;
    Radius _coefficient_error;

    explicit AdditiveRemainderEvidence(const Radius& charge) : _coefficient_error(charge) {}

  public:
    //! \brief Extract the charge after rounding and sweeping, using the actual
    //! rounded sum of input radii that the ordinary kernel added.
    static std::optional<AdditiveRemainderEvidence> capture(const Radius& inherited, const Radius& total) {
        const auto charge = fixed_coefficient_charge(inherited, total);
        if (!charge)
            return std::nullopt;
        return AdditiveRemainderEvidence(*charge);
    }

    PR precision() const { return _coefficient_error.precision(); }
    const Radius& coefficient_error() const { return _coefficient_error; }

    //! \brief Enclose the fixed polynomial with replacement operand radii.
    std::optional<Radius> apply(const Radius& left, const Radius& right) const {
        if (!valid_remainder_radius(left, precision()) || !valid_remainder_radius(right, precision())) {
            return std::nullopt;
        }
        const Radius result = _coefficient_error + (left + right);
        if (!valid_remainder_radius(result, precision()))
            return std::nullopt;
        return result;
    }
};

//! \brief Local remainder transfer for a fixed scalar shift or scale.
//! \details The scalar enclosure, input polynomial and output polynomial
//! must remain unchanged. The gain bounds the magnitude of the scalar
//! multiplier (one for a shift); the charge encloses coefficient rounding
//! and the uncertainty of the fixed scalar acting on the input polynomial.
//! Changing the scalar itself requires new evidence.
template<class PR>
class ScalarRemainderEvidence {
    using Radius = FloatError<PR>;
    Radius _gain;
    Radius _coefficient_error;

    ScalarRemainderEvidence(const Radius& gain, const Radius& charge)
        : _gain(gain), _coefficient_error(charge) {}

  public:
    //! \brief Extract the charge after applying the scalar to the inherited
    //! radius, using the actual stored radius before coefficient arithmetic.
    static std::optional<ScalarRemainderEvidence> capture(const Radius& gain, const Radius& inherited,
                                                          const Radius& total) {
        if (!valid_remainder_radius(gain, inherited.precision()))
            return std::nullopt;
        const auto charge = fixed_coefficient_charge(inherited, total);
        if (!charge)
            return std::nullopt;
        return ScalarRemainderEvidence(gain, *charge);
    }

    PR precision() const { return _gain.precision(); }
    const Radius& gain() const { return _gain; }
    const Radius& coefficient_error() const { return _coefficient_error; }

    //! \brief Enclose the fixed polynomial with a replacement input radius.
    std::optional<Radius> apply(const Radius& input) const {
        if (!valid_remainder_radius(input, precision()))
            return std::nullopt;
        const Radius result = input * _gain + _coefficient_error;
        if (!valid_remainder_radius(result, precision()))
            return std::nullopt;
        return result;
    }
};

//! \brief Local remainder transfer for one recorded point-coefficient FMA.
//! \details The evidence is valid ONLY for the three original normalized
//! polynomials and the recorded output polynomial on the same unit domain.
//! It certifies that fixed output, not the coefficient choices or error of
//! a fresh sweep. An owning composition trace must establish these identities
//! before applying a record. No range-selected analytic operation is covered.
template<class PR>
class FmaRemainderEvidence {
    using E = FloatError<PR>;
    E _coefficient_error;
    E _left_mass;
    E _right_mass;

    FmaRemainderEvidence(const E& coefficient_error, const E& left_mass, const E& right_mass)
        : _coefficient_error(coefficient_error), _left_mass(left_mass), _right_mass(right_mass) {}

  public:
    //! \brief Extract the fixed coefficient charge at the pre-propagation boundary.
    //! \details The FMA kernel has added only nonnegative certified coefficient
    //! roundoff, aggregation and discarded-term charges to the exact stored
    //! seed radius. Upward subtraction of that seed radius bounds their sum.
    //! This does NOT subtract an estimate of propagated input error from the
    //! final model error. The caller must establish the additive-charge contract.
    static std::optional<FmaRemainderEvidence> capture(const E& seed, const E& pre_propagation,
                                                       const E& left_mass, const E& right_mass) {
        const auto precision = seed.precision();
        if (!valid_remainder_radius(left_mass, precision) || !valid_remainder_radius(right_mass, precision)) {
            return std::nullopt;
        }
        const auto charge = fixed_coefficient_charge(seed, pre_propagation);
        if (!charge)
            return std::nullopt;
        return FmaRemainderEvidence(*charge, left_mass, right_mass);
    }

    PR precision() const { return _coefficient_error.precision(); }
    const E& coefficient_error() const { return _coefficient_error; }
    const E& left_mass() const { return _left_mass; }
    const E& right_mass() const { return _right_mass; }

    //! \brief Enclose the fixed recorded polynomial with new operand radii.
    //! \details Reject incompatible or nonfinite evidence instead of converting
    //! precision or silently selecting a new approximation.
    std::optional<E> apply(const E& seed, const E& left, const E& right) const {
        if (!valid_remainder_radius(seed, precision()) || !valid_remainder_radius(left, precision()) ||
            !valid_remainder_radius(right, precision())) {
            return std::nullopt;
        }
        E result = seed + _coefficient_error;
        propagate_fma_remainder(result, _left_mass, _right_mass, left, right);
        if (!valid_remainder_radius(result, precision()))
            return std::nullopt;
        return result;
    }
};

//! \brief Dependency-ordered tape of certified local remainder transfers.
//! \details Owns the evidence, not the polynomials. The first input_count()
//! slots are replacement radii; subsequent slots are immutable constants or
//! operations referencing earlier slots. The composition owner must establish
//! that these dependencies correspond to the actual evaluated polynomials,
//! chart and scalar enclosures before replay. No coefficient operation runs
//! here. An unsupported or nonfinite operation invalidates the entire tape.
template<class PR>
class RemainderTrace {
  public:
    using Radius = FloatError<PR>;
    using Slot = std::size_t;

  private:
    struct ScalarStep {
        Slot input;
        std::optional<ScalarRemainderEvidence<PR>> evidence;
    };
    struct AdditiveStep {
        Slot left;
        Slot right;
        std::optional<AdditiveRemainderEvidence<PR>> evidence;
    };
    struct FmaStep {
        Slot seed;
        Slot left;
        Slot right;
        std::optional<FmaRemainderEvidence<PR>> evidence;
    };
    using Step = std::variant<Radius, ScalarStep, AdditiveStep, FmaStep>;
    PR _precision;
    Slot _inputs;
    std::vector<Step> _steps;

    void require_slot(Slot slot) const {
        if (slot >= size()) {
            throw std::invalid_argument("Remainder trace requires an earlier dependency slot");
        }
    }

    template<class Evidence>
    void require_precision(const std::optional<Evidence>& evidence) const {
        if (evidence && evidence->precision() != _precision) {
            throw std::invalid_argument("Remainder trace requires matching native precision");
        }
    }

    template<class Node>
    Slot append(Node node) {
        const Slot result = size();
        _steps.emplace_back(std::move(node));
        return result;
    }

  public:
    //! \brief Reserve the independent input slots at the selected precision.
    RemainderTrace(PR precision, Slot input_count) : _precision(precision), _inputs(input_count) {}

    PR precision() const { return _precision; }
    Slot input_count() const { return _inputs; }
    Slot size() const { return _inputs + _steps.size(); }

    //! \brief Record a fixed constant radius, including exact zero seeds.
    Slot append_constant(const Radius& radius) {
        if (!valid_remainder_radius(radius, _precision)) {
            throw std::invalid_argument("Remainder trace requires a finite native constant radius");
        }
        return append(radius);
    }

    //! \brief Record a unary transfer, retaining a missing evidence marker.
    Slot append_scalar(Slot input, const std::optional<ScalarRemainderEvidence<PR>>& evidence) {
        require_slot(input);
        require_precision(evidence);
        return append(ScalarStep{input, evidence});
    }

    //! \brief Record a sum or difference using the actual operand slots.
    Slot append_additive(Slot left, Slot right, const std::optional<AdditiveRemainderEvidence<PR>>& evidence) {
        require_slot(left);
        require_slot(right);
        require_precision(evidence);
        return append(AdditiveStep{left, right, evidence});
    }

    //! \brief Record a multiply-add using the actual seed and product slots.
    Slot append_fma(Slot seed, Slot left, Slot right, const std::optional<FmaRemainderEvidence<PR>>& evidence) {
        require_slot(seed);
        require_slot(left);
        require_slot(right);
        require_precision(evidence);
        return append(FmaStep{seed, left, right, evidence});
    }

    //! \brief Evaluate all recorded radius dependencies in order.
    //! \details Return no value for an invalid input or any unsupported step;
    //! do not return a partial result. Repeated calls leave the tape unchanged.
    //! This is an internal radius calculation, not a checked model composition.
    std::optional<Radius> replay(const std::vector<Radius>& inputs, Slot output) const {
        if (inputs.size() != _inputs || output >= size())
            return std::nullopt;
        for (const auto& radius: inputs) {
            if (!valid_remainder_radius(radius, _precision))
                return std::nullopt;
        }
        std::vector<Radius> values;
        values.reserve(size());
        values.insert(values.end(), inputs.begin(), inputs.end());
        for (const auto& step: _steps) {
            const auto next = std::visit([&](const auto& node) -> std::optional<Radius> {
                using Node = std::decay_t<decltype(node)>;
                if constexpr (std::is_same_v<Node, Radius>) {
                    return node;
                } else {
                    if (!node.evidence)
                        return std::nullopt;
                    if constexpr (std::is_same_v<Node, ScalarStep>) {
                        return node.evidence->apply(values[node.input]);
                    } else if constexpr (std::is_same_v<Node, AdditiveStep>) {
                        return node.evidence->apply(values[node.left], values[node.right]);
                    } else {
                        return node.evidence->apply(values[node.seed], values[node.left], values[node.right]);
                    }
                }
            },
                                         step);
            if (!next)
                return std::nullopt;
            values.push_back(*next);
        }
        return values[output];
    }
};

//! \brief Certified scalar error boundaries for one output of a composition.
template<class PR>
struct ScalarCompositionSample {
    FloatError<PR> outer_error;
    FloatError<PR> evaluation_error;
    FloatError<PR> result_error;
};

//! \brief One ordinary symbolic vector composition, in physical coordinates.
//! \details Input bounds refer to the lifted arguments. Transported bounds
//! exclude new scalar errors and generator compression. Scalar records and
//! term counts follow the outer model's component order.
template<class PR>
struct SymbolicCompositionSample {
    using Interval = std::pair<Float<PR>, Float<PR>>;
    std::vector<ScalarCompositionSample<PR>> scalars;
    std::vector<Interval> input_bounds;
    std::vector<Interval> transported_bounds;
    std::vector<Interval> result_bounds;
    std::vector<std::size_t> terms;
};

//! \brief Scalar composition bounds and intermediate FMA workload.
//! \details Maxima are individual error radii, not a decomposition of
//! a common final error. FMA charges are cumulative, not propagated
//! contributions at the end of the composition.
template<class PR>
struct Diagnostics {
    FloatError<PR> input_error_max;
    FloatError<PR> outer_error_max;
    FloatError<PR> evaluation_error_max;
    FloatError<PR> result_error_max;
    FloatError<PR> fma_product_roundoff;
    FloatError<PR> fma_propagated_charge;
    std::size_t compositions = 0u;
    std::size_t fmas = 0u;
    std::size_t precision_mismatches = 0u;
    bool capture_symbolic = false;
    std::vector<SymbolicCompositionSample<PR>> symbolic_samples;
    std::vector<ScalarCompositionSample<PR>>* scalar_samples = nullptr;
    // Opt-in ordered operation records, separate from aggregate telemetry.
    // A null record denotes an unsupported FMA and blocks replay of its trace.
    std::vector<std::optional<FmaRemainderEvidence<PR>>>* fma_remainder_samples = nullptr;
    // Local records only; they do not establish operation dependencies.
    std::vector<std::optional<AdditiveRemainderEvidence<PR>>>* additive_remainder_samples = nullptr;
    // The scalar enclosure is fixed for each of these local records.
    std::vector<std::optional<ScalarRemainderEvidence<PR>>>* scalar_remainder_samples = nullptr;

    explicit Diagnostics(PR precision)
        : input_error_max(0u, precision), outer_error_max(0u, precision),
          evaluation_error_max(0u, precision), result_error_max(0u, precision),
          fma_product_roundoff(0u, precision), fma_propagated_charge(0u, precision) {}

    PR precision() const { return result_error_max.precision(); }

    static void update_max(FloatError<PR>& target, const FloatError<PR>& value) {
        if (target.raw() < value.raw()) {
            target = value;
        }
    }

    void record_input(const FloatError<PR>& error) { update_max(input_error_max, error); }

    void record_composition(const FloatError<PR>& outer, const FloatError<PR>& evaluation,
                            const FloatError<PR>& result) {
        update_max(outer_error_max, outer);
        update_max(evaluation_error_max, evaluation);
        update_max(result_error_max, result);
        ++compositions;
        if (scalar_samples != nullptr) {
            scalar_samples->push_back({outer, evaluation, result});
        }
    }

    void record_fma(const FloatError<PR>& roundoff, const FloatError<PR>& cross,
                    const FloatError<PR>& linear) {
        fma_product_roundoff += roundoff;
        fma_propagated_charge += cross;
        fma_propagated_charge += linear;
        ++fmas;
    }
};

//! \brief Capture scalar output records only during the selected vector evaluation.
template<class PR>
class ScopedScalarSamples {
    Diagnostics<PR>& _diagnostics;
    std::vector<ScalarCompositionSample<PR>>* _previous;

  public:
    ScopedScalarSamples(Diagnostics<PR>& diagnostics, std::vector<ScalarCompositionSample<PR>>& samples)
        : _diagnostics(diagnostics), _previous(diagnostics.scalar_samples) {
        _diagnostics.scalar_samples = &samples;
    }
    ~ScopedScalarSamples() { _diagnostics.scalar_samples = _previous; }
    ScopedScalarSamples(const ScopedScalarSamples&) = delete;
    ScopedScalarSamples& operator=(const ScopedScalarSamples&) = delete;
};

//! \brief Thread-local collector; no changes to the Taylor model representation.
template<class PR>
inline thread_local Diagnostics<PR>* active = nullptr;

template<class PR>
class Scope {
    Diagnostics<PR>* _previous;

  public:
    explicit Scope(Diagnostics<PR>* diagnostics) : _previous(active<PR>) { active<PR> = diagnostics; }
    ~Scope() { active<PR> = _previous; }
    Scope(const Scope&) = delete;
    Scope& operator=(const Scope&) = delete;
};

//! \brief Do not mix different working precisions.
template<class PR>
Diagnostics<PR>* collector(PR precision) {
    auto* result = active<PR>;
    if (result != nullptr && result->precision() != precision) {
        ++result->precision_mismatches;
        return nullptr;
    }
    return result;
}

} // namespace Ariadne::TaylorCompositionDetail

#endif
