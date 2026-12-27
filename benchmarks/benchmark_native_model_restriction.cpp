/***************************************************************************
 *            benchmark_native_model_restriction.cpp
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

/** @file benchmark_native_model_restriction.cpp
 *  @brief Compare native Taylor and Chebyshev model construction and child reuse.
 */

#include <stdexcept>
#include <string>

#include "ariadne-function.hpp"
#include "function/scaled_function_patch.hpp"
#include "ariadne-benchmarking.hpp"

namespace {
using namespace Ariadne;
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

//! \brief Compare rebuilding with restriction on the same child physical box.
template<class M, class OP>
void workload(const std::string& name, OP op, const std::string& backend,
              typename M::PrecisionType pr, const Bench::Runner& runner,
              Bench::Report& timings, Bench::Table& quality) {
    for (const SizeType dimension: {SizeType(2u), SizeType(4u)}) {
        BoxDomainType domain(dimension, IntervalDomainType(-1, 1));
        for (SizeType i = 1u; i < dimension; i += 2u) {
            domain[i] = IntervalDomainType(-0.5_x, 1.5_x);
        }
        BoxDomainType child = domain;
        child[0u] = IntervalDomainType(-1, 0);
        const std::string label = name + "/d" + std::to_string(dimension);
        for (const DegreeType degree: {DegreeType(2u), DegreeType(4u), DegreeType(6u)}) {
            const std::string grade = std::to_string(static_cast<unsigned int>(degree));
            for (const auto method: {ApproximationMethod::Taylor, ApproximationMethod::Chebyshev}) {
                const std::string method_name = method == ApproximationMethod::Taylor ? "Taylor" : "Chebyshev";
                const auto build = [&](const BoxDomainType& box) {
                    return construct<M>(op, box, pr, degree, method);
                };
                const auto parent = build(domain);
                const auto restricted = restriction(parent, child);
                const auto rebuilt = build(child);
                if (!(restricted.domain() == child) || !(rebuilt.domain() == child) ||
                    restricted.precision() != pr || rebuilt.precision() != pr) {
                    throw std::runtime_error("Child domain or precision changed");
                }
                measure(runner, timings, label, backend, method_name, grade, "parent/build",
                        [&] { return build(domain); });
                measure(runner, timings, label, backend, method_name, grade, "child/restrict",
                        [&] { return restriction(parent, child); });
                measure(runner, timings, label, backend, method_name, grade, "child/rebuild",
                        [&] { return build(child); });
                record(op, parent, label, backend, method_name, grade, "parent", runner, timings, quality);
                record(op, restricted, label, backend, method_name, grade, "restricted", runner, timings, quality);
                record(op, rebuilt, label, backend, method_name, grade, "rebuilt", runner, timings, quality);
            }
        }
    }
}

template<class M>
void campaign(const std::string& backend, typename M::PrecisionType pr,
              const Bench::Runner& runner, Bench::Report& timings, Bench::Table& quality) {
    workload<M>("tanh", Tanh{}, backend, pr, runner, timings, quality);
    workload<M>("exp", Exp{}, backend, pr, runner, timings, quality);
}

} // namespace

int main(int argc, const char* argv[]) {
    try {
        Bench::CommandLine command_line;
        if (!command_line.acquire(argc, argv)) {
            return 0;
        }
        // 4 backends * 2 workloads * 2 dimensions * 3 grades * 2 methods * 9 stages.
        const Bench::Runner runner(command_line, 864u);
        auto style = Bench::TableOptions::ruled();
        style.group_columns = {0u, 1u, 2u, 3u};
        Bench::Report timings("Native polynomial model restriction", command_line.summary_fields());
        timings.set_dimension_columns({{"Workload"}, {"Storage"}, {"Approximation"}, {"Grade"}, {"Stage"}});
        timings.set_table_options(style);
        timings.set_time_unit(Bench::ReportTimeUnit::Microseconds);
        timings.set_parameter_header("Bounds DP/MP128 | 7 samples | fixed degree | independent storage, approximation, bounding");
        Bench::Table quality({{"Workload"}, {"Storage"}, {"Approximation"}, {"Grade"}, {"Box"},
                              {"Degree"}, {"Terms"}, {"Remainder"}, {"Midpoint error"},
                              {"Native lower"}, {"Native upper"}, {"Native width"},
                              {"Bernstein lower"}, {"Bernstein upper"}, {"Bernstein width"}}, style);
        campaign<ValidatedBoundsTaylorModelDP>("Taylor/DP", dp, runner, timings, quality);
        campaign<ValidatedBoundsChebyshevModelDP>("Chebyshev/DP", dp, runner, timings, quality);
        campaign<ValidatedBoundsTaylorModelMP>("Taylor/MP128", MultiplePrecision(128u), runner, timings, quality);
        campaign<ValidatedBoundsChebyshevModelMP>("Chebyshev/MP128", MultiplePrecision(128u), runner, timings, quality);
        timings.print();
        LOGGING_PRINTLN("Certified model and range quality (display rounded only)")
        LOGGING_PRINTLN(quality.str())
        return 0;
    } catch (const std::exception& error) {
        LOGGING_PRINTLN("benchmark_native_model_restriction: " << error.what())
        return 1;
    }
}
