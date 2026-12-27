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
template<class M, class OP>
ScaledFunctionPatch<M> construct(OP op, const BoxDomainType& domain,
                                typename M::PrecisionType pr, DegreeType grade,
                                ApproximationMethod method) {
    using S = ScaledFunctionPatch<M>;
    using F = typename M::RawFloatType;
    using B = Bounds<F>;
    const Sweeper<F> policy = GradedSweeper<F>(pr, grade);
    S argument = S::zero(domain, policy);
    for (SizeType i = 0u; i != domain.dimension(); i += 2u) {
        const S x = S::coordinate(domain, i, policy);
        const S y = S::coordinate(domain, i + 1u, policy);
        argument = argument + (x + y + x * y) / B(8u, pr);
    }
    return approximate(op, argument, method, grade, 4u);
}

//! \brief Bound the midpoint-polynomial error using the native unit-box basis.
//! \details Both stored bases have modes bounded by one. The range already
//! accounts for coefficient uncertainty; never add this accuracy bound to it.
template<class M>
Bounds<typename M::RawFloatType> midpoint_accuracy(const ScaledFunctionPatch<M>& patch) {
    using B = Bounds<typename M::RawFloatType>;
    B result(patch.error().raw());
    for (const auto& term: patch.model().expansion()) {
        const B coefficient(term.coefficient());
        result += B(coefficient.error().raw());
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

//! \brief Measure bounding and report quality on the actual physical patch.
//! \details Point overlap is a diagnostic only, never the uniform certificate.
template<class M, class OP>
void record(OP op, const ScaledFunctionPatch<M>& patch, const std::string& workload,
            const std::string& backend, const std::string& method, const std::string& grade,
            const std::string& stage, const Bench::Runner& runner,
            Bench::Report& timings, Bench::Table& quality) {
    using F = typename M::RawFloatType;
    using B = Bounds<F>;
    const auto pr = patch.precision();
    const B native(cast_singleton(patch.range(BoundingMethod::Native)));
    const B bernstein(cast_singleton(patch.range(BoundingMethod::Bernstein, 2u)));
    const B native_width = B(native.upper_raw()) - B(native.lower_raw());
    const B bernstein_width = B(bernstein.upper_raw()) - B(bernstein.lower_raw());
    for (const B& coordinate: {B(-0.75_x, pr), B(-0.5_x, pr), B(-0.25_x, pr)}) {
        Vector<B> point(patch.argument_size(), B(0.5_x, pr));
        point[0u] = coordinate;
        const B reference = reference_value(op, point);
        const B actual = patch(point);
        if (!consistent(reference, actual) || !consistent(reference, native) ||
            !consistent(reference, bernstein)) {
            throw std::runtime_error("Disjoint independent point diagnostic: " +
                                     workload + "/" + backend + "/" + method + "/" + grade + "/" + stage);
        }
    }
    measure(runner, timings, workload, backend, method, grade, stage + "/native",
            [&] { return patch.range(BoundingMethod::Native); });
    measure(runner, timings, workload, backend, method, grade, stage + "/Bernstein/2",
            [&] { return patch.range(BoundingMethod::Bernstein, 2u); });
    quality.add_row({workload, backend, method, grade, stage,
                     std::to_string(static_cast<unsigned int>(patch.degree())),
                     std::to_string(patch.number_of_nonzeros()),
                     shown(patch.error().raw()), shown(midpoint_accuracy(patch).upper_raw()),
                     shown(native.lower_raw()), shown(native.upper_raw()), shown(native_width.upper_raw()),
                     shown(bernstein.lower_raw()), shown(bernstein.upper_raw()), shown(bernstein_width.upper_raw())});
}

} // namespace Ariadne::NativeModelBenchmarkDetail

#endif
