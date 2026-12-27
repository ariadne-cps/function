/***************************************************************************
 *            native_model_derivative_benchmark.hpp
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

/** @file native_model_derivative_benchmark.hpp
 *  @brief Compare independently certified physical value and derivative models.
 */

#ifndef ARIADNE_NATIVE_MODEL_DERIVATIVE_BENCHMARK_HPP
#define ARIADNE_NATIVE_MODEL_DERIVATIVE_BENCHMARK_HPP

#include "native_model_benchmark.hpp"

namespace Ariadne::NativeModelBenchmarkDetail {

//! \brief Independently certify the chain-rule derivative, not the derivative
//! of the polynomial or remainder of a previously constructed value model.
//! \details The coupled inner argument is an exact dyadic polynomial. Its
//! checked physical derivative includes the nonunit child coordinate scaling.
//! Approximate the known outer derivative independently at the requested grade.
template<class M, class DerivativeOP>
ScaledFunctionPatch<M> construct_derivative(DerivativeOP derivative_op,
    const BoxDomainType& domain, typename M::PrecisionType pr,
    DegreeType grade, ApproximationMethod method) {
    const auto argument = coupled_argument<M>(domain, pr, grade);
    const auto factor = checked_derivative(argument, 0u);
    return approximate(derivative_op, argument, method, grade, 4u,
                       BoundingMethod::Bernstein, 0u) * factor;
}

//! \brief Independent point diagnostic for the value or analytic chain rule.
//! \details For u=sum((x+y+xy)/8), the physical derivative du/dx0=(1+x1)/8.
//! Samples never supply the uniform model error certificate or the budget test.
template<class M, class OP>
void check_reference(OP op, const ScaledFunctionPatch<M>& patch,
                     bool derivative_route, bool child, const std::string& label) {
    using B = Bounds<typename M::RawFloatType>;
    const auto pr = patch.precision();
    const B native(cast_singleton(patch.range(BoundingMethod::Native)));
    for (unsigned sample = 0u; sample != 3u; ++sample) {
        Vector<B> point(patch.argument_size(), B(0.5_x, pr));
        point[0u] = child ? B(-1, pr) + B(sample, pr) / B(2u, pr)
                          : B(-1, pr) + B(sample, pr);
        point[1u] = B(-0.5_x, pr) + B(sample, pr);
        B reference = reference_value(op, point);
        if (derivative_route) {
            const B partner = point[1u];
            reference *= (B(1u, pr) + partner) / B(8u, pr);
        }
        const auto evaluated = patch(point);
        const B actual = [&]() -> B {
            if constexpr (Same<decltype(evaluated), const B>) {
                return evaluated;
            } else {
                return B(cast_singleton(evaluated));
            }
        }();
        if (!consistent(reference, actual) || !consistent(reference, native)) {
            throw std::runtime_error("Disjoint independent physical reference: " + label);
        }
    }
}

//! \brief Record budget status without treating the finite grid miss as success.
template<class M, class OP, class Builder>
void run_route(OP reference_op, const Builder& build, bool derivative_route, bool child,
               const BoxDomainType& domain, const typename M::RawFloatType& budget,
               const std::string& label, const std::string& backend,
               const std::string& method, const std::string& target,
               const Bench::Runner& runner, Bench::Report& timings, Bench::Table& quality) {
    const std::string route = derivative_route ? "derivative" : "value";
    const auto result = select_model<M>(build, budget);
    measure(runner, timings, label, backend, method, target, route + "/search",
            [&] { return select_model<M>(build, budget); });
    const auto grade_label = std::to_string(static_cast<unsigned int>(result.requested));
    const auto attempts = std::to_string(result.attempts);
    if (!result.patch) {
        quality.add_row({label, backend, method, target, route, "miss", grade_label, attempts,
                         "-", "-", "-", shown(result.last_error), "-", "-"});
        return;
    }
    const auto& patch = *result.patch;
    if (!(patch.domain() == domain) || patch.precision() != budget.precision() ||
        patch.degree() > result.requested || !(result.last_error <= budget)) {
        throw std::runtime_error("Invalid certified selection: " + label + "/" + route);
    }
    check_reference(reference_op, patch, derivative_route, child, label + "/" + backend + "/" + route);
    measure(runner, timings, label, backend, method, target, route + "/build-selected",
            [&] { return build(result.requested); });
    using B = Bounds<typename M::RawFloatType>;
    const B native(cast_singleton(patch.range(BoundingMethod::Native)));
    quality.add_row({label, backend, method, target, route, "hit", grade_label, attempts,
                     std::to_string(static_cast<unsigned int>(patch.degree())),
                     std::to_string(patch.number_of_nonzeros()), shown(patch.error().raw()),
                     shown(result.last_error), shown(native.lower_raw()), shown(native.upper_raw())});
}

template<class M, class OP, class DerivativeOP>
void workload(const std::string& name, OP op, DerivativeOP derivative_op,
              const std::string& backend, typename M::PrecisionType pr,
              const Bench::Runner& runner, Bench::Report& timings, Bench::Table& quality) {
    using B = Bounds<typename M::RawFloatType>;
    for (const SizeType dimension: {SizeType(2u), SizeType(4u)}) {
        BoxDomainType parent(dimension, IntervalDomainType(-1, 1));
        for (SizeType i = 1u; i < dimension; i += 2u) {
            parent[i] = IntervalDomainType(-0.5_x, 1.5_x);
        }
        for (bool child: {false, true}) {
            BoxDomainType domain = parent;
            if (child) {
                domain[0u] = IntervalDomainType(-1, 0);
            }
            const auto label = name + "/d" + std::to_string(dimension) + (child ? "/child" : "/parent");
            for (const auto method: {ApproximationMethod::Taylor, ApproximationMethod::Chebyshev}) {
                const std::string method_name = method == ApproximationMethod::Taylor ? "Taylor" : "Chebyshev";
                const auto build_value = [&](DegreeType grade) {
                    return approximate(op, coupled_argument<M>(domain, pr, grade), method, grade, 4u,
                                       BoundingMethod::Bernstein, 0u);
                };
                const auto build_derivative = [&](DegreeType grade) {
                    return construct_derivative<M>(derivative_op, domain, pr, grade, method);
                };
                for (const unsigned bits: {8u, 12u, 16u}) {
                    const auto budget = (B(1u, pr) / B(1u << bits, pr)).lower_raw();
                    const auto target = "2^-" + std::to_string(bits);
                    run_route<M>(op, build_value, false, child, domain, budget, label, backend,
                                 method_name, target, runner, timings, quality);
                    run_route<M>(derivative_op, build_derivative, true, child, domain, budget, label, backend,
                                 method_name, target, runner, timings, quality);
                }
            }
        }
    }
}

template<class M>
void campaign(const std::string& backend, typename M::PrecisionType pr,
              const Bench::Runner& runner, Bench::Report& timings, Bench::Table& quality) {
    workload<M>("exp", Exp{}, Exp{}, backend, pr, runner, timings, quality);
    workload<M>("sin", Sin{}, Cos{}, backend, pr, runner, timings, quality);
}

//! \brief Keep one campaign and reporting implementation for both coefficient families.
//! \details Separate translation units limit the number of template instantiations
//! per executable. Bounds retains the original labels and workload unchanged.
template<bool IntervalCoefficients>
int run_derivative_campaign(int argc, const char* argv[]) {
    try {
        Bench::CommandLine command_line;
        if (!command_line.acquire(argc, argv)) {
            return 0;
        }
        Ariadne::Logger::instance().configuration().set_handles_multiline_output(false);
        // 4 backends * 2 workloads * 2 dimensions * 2 boxes * 2 methods * 3 budgets
        // * 2 independent routes * up to 2 timing rows (search and selected build).
        const Bench::Runner runner(command_line, 768u);
        auto style = Bench::TableOptions::ruled();
        style.group_columns = {0u, 1u, 2u, 3u};
        Bench::Report timings("Independent certified physical derivative and value models", command_line.summary_fields());
        timings.set_dimension_columns({{"Workload"}, {"Storage"}, {"Approximation"}, {"Budget"}, {"Stage"}});
        timings.set_table_options(style);
        timings.set_time_unit(Bench::ReportTimeUnit::Microseconds);
        timings.set_parameter_header(IntervalCoefficients
            ? "Interval DP/MP128 | Bernstein/0 input | 7 samples | grades 2,4,6,8,10"
            : "Bounds DP/MP128 | Bernstein/0 input | 7 samples | grades 2,4,6,8,10");
        Bench::Table quality({{"Workload"}, {"Storage"}, {"Approximation"}, {"Budget"}, {"Route"},
                              {"Status"}, {"Requested grade"}, {"Attempts"}, {"Degree"}, {"Terms"},
                              {"Remainder"}, {"Last midpoint error"}, {"Native lower"}, {"Native upper"}}, style);
        if constexpr (IntervalCoefficients) {
            campaign<ValidatedIntervalTaylorModelDP>("Taylor/DP", dp, runner, timings, quality);
            campaign<ValidatedIntervalChebyshevModelDP>("Chebyshev/DP", dp, runner, timings, quality);
            campaign<ValidatedIntervalTaylorModelMP>("Taylor/MP128", MultiplePrecision(128u), runner, timings, quality);
            campaign<ValidatedIntervalChebyshevModelMP>("Chebyshev/MP128", MultiplePrecision(128u), runner, timings, quality);
        } else {
            campaign<ValidatedBoundsTaylorModelDP>("Taylor/DP", dp, runner, timings, quality);
            campaign<ValidatedBoundsChebyshevModelDP>("Chebyshev/DP", dp, runner, timings, quality);
            campaign<ValidatedBoundsTaylorModelMP>("Taylor/MP128", MultiplePrecision(128u), runner, timings, quality);
            campaign<ValidatedBoundsChebyshevModelMP>("Chebyshev/MP128", MultiplePrecision(128u), runner, timings, quality);
        }
        timings.print();
        LOGGING_PRINTLN("Independent value and derivative selections (display rounded only)")
        LOGGING_PRINTLN(quality.str())
        return 0;
    } catch (const std::exception& error) {
        LOGGING_PRINTLN("benchmark_native_model_derivative"
                        << (IntervalCoefficients ? "_interval: " : ": ") << error.what())
        return 1;
    }
}

} // namespace Ariadne::NativeModelBenchmarkDetail

#endif
