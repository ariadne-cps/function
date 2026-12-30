/***************************************************************************
 *            native_model_benchmark.hpp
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

/** @file native_model_benchmark.hpp
 *  @brief Common operations and certificates for native model benchmarks.
 */

#ifndef ARIADNE_NATIVE_MODEL_BENCHMARK_HPP
#define ARIADNE_NATIVE_MODEL_BENCHMARK_HPP

#include <optional>
#include <stdexcept>
#include <string>

#include "ariadne-function.hpp"
#include "function/scaled_function_patch.hpp"
#include "ariadne-benchmarking.hpp"

namespace Ariadne::NativeModelBenchmarkDetail {

namespace Bench = Ariadne::Benchmarking;

//! \brief Time one complete operation, without reference evaluation or display.
template<class Operation>
void measure(const Bench::Runner& runner, Bench::Report& timings,
             const std::string& workload, const std::string& backend,
             const std::string& method, const std::string& grade,
             const std::string& stage, Operation operation) {
    const auto name = workload + "/" + backend + "/" + method + "/" + grade + "/" + stage;
    const auto samples = runner.run(name, 7u, [] {}, [&] {
        const auto result = operation();
        Bench::keep_alive(result);
    }, [] {}, 1.0);
    timings.add_row({workload, backend, method, grade, stage}, Bench::summarize(samples));
}

//! \brief Build the same physical expression on either parent or child.
//! \details All coordinate coefficients and domain endpoints are dyadic.
template<class M>
ScaledFunctionPatch<M> coupled_argument(const BoxDomainType& domain,
                                       typename M::PrecisionType pr, DegreeType sweep_grade) {
    using S = ScaledFunctionPatch<M>;
    using F = typename M::RawFloatType;
    using B = Bounds<F>;
    const Sweeper<F> policy = GradedSweeper<F>(pr, sweep_grade);
    S argument = S::zero(domain, policy);
    for (SizeType i = 0u; i != domain.dimension(); i += 2u) {
        const S x = S::coordinate(domain, i, policy);
        const S y = S::coordinate(domain, i + 1u, policy);
        argument = argument + (x + y + x * y) / B(8u, pr);
    }
    return argument;
}

//! \brief Preserve the original fixed-grade and equal-budget construction route.
template<class M, class OP>
ScaledFunctionPatch<M> construct(OP op, const BoxDomainType& domain,
                                typename M::PrecisionType pr, DegreeType grade,
                                ApproximationMethod method) {
    return approximate(op, coupled_argument<M>(domain, pr, grade), method, grade, 4u);
}

//! \brief Bound the midpoint-polynomial error using the native unit-box basis.
//! \details Both stored bases have modes bounded by one. The range already
//! accounts for coefficient uncertainty; never add this accuracy bound to it.
template<class M>
Bounds<typename M::RawFloatType> accumulate_coefficient_radii(
    const ScaledFunctionPatch<M>& patch, Bounds<typename M::RawFloatType> result) {
    using F = typename M::RawFloatType;
    using B = Bounds<F>;
    if constexpr (requires(const M& model) { model.expansion(); }) {
        // Taylor and Chebyshev modes have magnitude at most one on [-1,1].
        for (const auto& term: patch.model().expansion()) {
            using C = typename M::CoefficientType;
            const C stored(term.coefficient());
            const B coefficient = [&]() -> B {
                if constexpr (Same<C, B>) {
                    return stored;
                } else {
                    return B(cast_singleton(stored));
                }
            }();
            result += B(coefficient.error().raw());
        }
    } else {
        // Bernstein controls use a nonnegative partition of unity on [0,1]^n:
        // the maximum control radius, not the sum, bounds coefficient uncertainty.
        const auto& polynomial = patch.model().polynomial();
        const MultiIndex representation_degrees = polynomial.degrees();
        MultiIndex control_index = MultiIndex::zero(polynomial.argument_size());
        B maximum_control_radius(0u, patch.precision());
        for (SizeType control = 0u; control != polynomial.number_of_terms(); ++control) {
            using C = typename M::CoefficientType;
            const C& stored = polynomial[control_index];
            const B coefficient = [&]() -> B {
                if constexpr (Same<C, B>) {
                    return stored;
                } else {
                    return B(cast_singleton(stored));
                }
            }();
            const B control_radius(coefficient.error().raw());
            if (control_radius.upper_raw() > maximum_control_radius.upper_raw()) {
                maximum_control_radius = control_radius;
            }
            // Dense Bernstein storage varies axis zero fastest.
            for (SizeType axis = 0u; axis != control_index.size(); ++axis) {
                if (control_index[axis] < representation_degrees[axis]) {
                    ++control_index[axis];
                    break;
                }
                control_index[axis] = 0u;
            }
        }
        result += maximum_control_radius;
    }
    return result;
}

template<class M>
SizeType stored_term_count(const ScaledFunctionPatch<M>& patch) {
    if constexpr (requires { patch.number_of_nonzeros(); }) {
        return patch.number_of_nonzeros();
    } else {
        return patch.model().number_of_terms();
    }
}

template<class M>
Bounds<typename M::RawFloatType> midpoint_accuracy(const ScaledFunctionPatch<M>& patch) {
    using B = Bounds<typename M::RawFloatType>;
    return accumulate_coefficient_radii(patch, B(patch.error().raw()));
}

template<class M>
struct Selection {
    using F = typename M::RawFloatType;
    std::optional<ScaledFunctionPatch<M>> patch;
    DegreeType requested = 0u;
    SizeType attempts = 0u;
    F last_error;

    explicit Selection(typename M::PrecisionType pr) : last_error(0u, pr) {}
};

//! \brief First success on a finite degree grid, not a minimum-cost claim.
template<class M, class Builder>
Selection<M> select_model(const Builder& build, const typename M::RawFloatType& budget) {
    Selection<M> result(budget.precision());
    for (const DegreeType grade: {DegreeType(2u), DegreeType(4u), DegreeType(6u),
                                  DegreeType(8u), DegreeType(10u)}) {
        auto candidate = build(grade);
        result.requested = grade;
        ++result.attempts;
        result.last_error = midpoint_accuracy(candidate).upper_raw();
        if (result.last_error <= budget) {
            result.patch.emplace(std::move(candidate));
            break;
        }
    }
    return result;
}

//! \brief Evaluate the exact physical expression independently of the models.
template<class F, class OP>
Bounds<F> reference_value(OP op, const Vector<Bounds<F>>& point) {
    using B = Bounds<F>;
    const auto pr = point.zero_element().precision();
    B argument(0u, pr);
    for (SizeType i = 0u; i != point.size(); i += 2u) {
        const B x = point[i];
        const B y = point[i + 1u];
        argument += (x + y + x * y) / B(8u, pr);
    }
    return op(argument);
}

template<class F>
std::string shown(const F& value) {
    return Bench::Table::number(value.get_d(), 15u);
}

//! \brief Convert a native physical evaluation outward for a diagnostic only.
//! \details Preserve the effective precision and the native model representation.
template<class M>
Bounds<typename M::RawFloatType> evaluation_bounds(
    const ScaledFunctionPatch<M>& patch,
    const Vector<Bounds<typename M::RawFloatType>>& point) {
    using B = Bounds<typename M::RawFloatType>;
    const auto evaluated = patch(point);
    if constexpr (Same<decltype(evaluated), const B>) {
        return evaluated;
    } else {
        return B(cast_singleton(evaluated));
    }
}

//! \brief Check independent physical point overlap with the patch and supplied bounds.
template<class M, class OP, class... Ranges>
void check_point_overlap(OP op, const ScaledFunctionPatch<M>& patch,
                         const std::string& label, const Ranges&... ranges) {
    using B = Bounds<typename M::RawFloatType>;
    const auto pr = patch.precision();
    for (const B& coordinate: {B(-0.75_x, pr), B(-0.5_x, pr), B(-0.25_x, pr)}) {
        Vector<B> point(patch.argument_size(), B(0.5_x, pr));
        point[0u] = coordinate;
        const B reference = reference_value(op, point);
        const B actual = evaluation_bounds(patch, point);
        if (!consistent(reference, actual) || (!consistent(reference, ranges) || ...)) {
            throw std::runtime_error("Disjoint independent point diagnostic: " + label);
        }
    }
}

//! \brief Measure bounding and report quality on the actual physical patch.
//! \details Point overlap is a diagnostic only, never the uniform certificate.
template<class M, class OP>
void record(OP op, const ScaledFunctionPatch<M>& patch, const std::string& workload,
            const std::string& backend, const std::string& method, const std::string& grade,
            const std::string& stage, const Bench::Runner& runner,
            Bench::Report& timings, Bench::Table& quality) {
    using F = typename M::RawFloatType;
    using B = Bounds<F>;
    const B native(cast_singleton(patch.range()));
    const B bernstein(cast_singleton(patch.range(BoundingMethod::Bernstein, 2u)));
    const B native_width = B(native.upper_raw()) - B(native.lower_raw());
    const B bernstein_width = B(bernstein.upper_raw()) - B(bernstein.lower_raw());
    check_point_overlap(op, patch, workload + "/" + backend + "/" + method + "/" + grade + "/" + stage,
                        native, bernstein);
    measure(runner, timings, workload, backend, method, grade, stage + "/native",
            [&] { return patch.range(); });
    measure(runner, timings, workload, backend, method, grade, stage + "/Bernstein/2",
            [&] { return patch.range(BoundingMethod::Bernstein, 2u); });
    quality.add_row({workload, backend, method, grade, stage,
                     std::to_string(static_cast<unsigned int>(patch.degree())),
                     std::to_string(patch.number_of_nonzeros()),
                     shown(patch.error().raw()), shown(midpoint_accuracy(patch).upper_raw()),
                     shown(native.lower_raw()), shown(native.upper_raw()), shown(native_width.upper_raw()),
                     shown(bernstein.lower_raw()), shown(bernstein.upper_raw()), shown(bernstein_width.upper_raw())});
}

//! \brief Recompute the analytic scalar certificate used by the public dispatcher.
//! \details This is a separate bound, not an additive decomposition of the final error.
inline FloatDP tanh_scalar_remainder(const FloatDPBounds& domain, ApproximationMethod method, DegreeType approximation_grade) {
    if (method == ApproximationMethod::Taylor) {
        return certified_taylor_truncation_error(Tanh{}, domain, domain.value(), approximation_grade, 4u).raw();
    }
    return certified_chebyshev_interpolation(Tanh{}, domain, approximation_grade, 4u).remainder.raw();
}

} // namespace Ariadne::NativeModelBenchmarkDetail

#endif
