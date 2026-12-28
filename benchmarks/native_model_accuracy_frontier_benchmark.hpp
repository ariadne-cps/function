/***************************************************************************
 *            native_model_accuracy_frontier_benchmark.hpp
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

/** @file native_model_accuracy_frontier_benchmark.hpp
 *  @brief Measure the certified value-model cost/accuracy frontier after tensor optimization.
 */

#ifndef ARIADNE_NATIVE_MODEL_ACCURACY_FRONTIER_BENCHMARK_HPP
#define ARIADNE_NATIVE_MODEL_ACCURACY_FRONTIER_BENCHMARK_HPP

#include <array>
#include <utility>

#include "native_model_benchmark.hpp"

namespace Ariadne::NativeModelBenchmarkDetail {

//! \brief Finite, deliberately bounded candidate grid.
//! \details Retain all five original diagonal grades, extend to 12 and 14,
//! and include five independently selected sweep grades motivated by the
//! earlier tanh/d4 diagnostics. This is not an exhaustive optimizer.
inline constexpr std::array<std::pair<DegreeType, DegreeType>, 12u> frontier_grades{{
    {2u, 2u}, {4u, 4u}, {6u, 6u}, {8u, 8u}, {10u, 10u}, {12u, 12u}, {14u, 14u},
    {6u, 10u}, {6u, 12u}, {8u, 12u}, {8u, 14u}, {10u, 12u}
}};

//! \brief Compare complete construction at fixed independent choices.
//! \details Each candidate is measured once per workload, not repeatedly for
//! each budget. Budget hit flags are certified at the native precision.
//! Minimum measured costs at a budget are ex-post envelope points, not
//! the measured cost of searching for or selecting a strategy.
template<class M, class OP>
void frontier_workload(const std::string& name, OP op, const std::string& backend,
                       typename M::PrecisionType pr, const Bench::Runner& runner,
                       Bench::Report& timings, Bench::Table& quality) {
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
                for (const auto& [outer, sweep]: frontier_grades) {
                    const auto outer_label = std::to_string(static_cast<unsigned int>(outer));
                    const auto sweep_label = std::to_string(static_cast<unsigned int>(sweep));
                    const auto grade_label = outer_label + "/" + sweep_label;
                    for (const auto& bounding: {std::optional<BoundingSelection>{}, std::optional<BoundingSelection>{BoundingMethod::Bernstein}}) {
                        const std::string policy = !bounding ? "Native" : "Bernstein/0";
                        const auto build = [&] {
                            return approximate(op, coupled_argument<M>(domain, pr, sweep),
                                               method, outer, 4u, bounding, 0u);
                        };
                        const auto patch = build();
                        if (!(patch.domain() == domain) || patch.precision() != pr || patch.degree() > sweep) {
                            throw std::runtime_error("Invalid frontier candidate: " + label + "/" + backend);
                        }
                        const B native(cast_singleton(patch.range()));
                        const B width = B(native.upper_raw()) - B(native.lower_raw());
                        check_point_overlap(op, patch, label + "/" + backend + "/" +
                                            method_name + "/" + grade_label + "/" + policy, native);
                        const auto error = midpoint_accuracy(patch).upper_raw();
                        const auto radii = accumulate_coefficient_radii(patch, B(0u, pr)).upper_raw();
                        const auto hit = [&](unsigned bits) -> std::string {
                            const auto budget = (B(1u, pr) / B(1u << bits, pr)).lower_raw();
                            return error <= budget ? "hit" : "miss";
                        };
                        measure(runner, timings, label, backend, method_name, grade_label, policy, build);
                        quality.add_row({label, backend, method_name, outer_label, sweep_label, policy,
                                         std::to_string(static_cast<unsigned int>(patch.degree())),
                                         std::to_string(patch.number_of_nonzeros()),
                                         shown(patch.error().raw()), shown(radii), shown(error),
                                         hit(4u), hit(8u), hit(12u), hit(16u),
                                         shown(native.lower_raw()), shown(native.upper_raw()), shown(width.upper_raw())});
                    }
                }
            }
        }
    }
}

template<class M>
void frontier_campaign(const std::string& backend, typename M::PrecisionType pr,
                       const Bench::Runner& runner, Bench::Report& timings, Bench::Table& quality) {
    frontier_workload<M>("tanh", Tanh{}, backend, pr, runner, timings, quality);
    frontier_workload<M>("exp", Exp{}, backend, pr, runner, timings, quality);
}

//! \brief One implementation for both native coefficient families.
template<bool IntervalCoefficients>
int run_accuracy_frontier(int argc, const char* argv[]) {
    try {
        Bench::CommandLine command_line;
        if (!command_line.acquire(argc, argv)) {
            return 0;
        }
        Ariadne::Logger::instance().configuration().set_handles_multiline_output(false);
        // 4 backends * 2 functions * 2 dimensions * 2 boxes * 2 methods
        // * 2 input policies * 12 degree pairs = 1536 build timing rows.
        const Bench::Runner runner(command_line, 128u * frontier_grades.size());
        auto style = Bench::TableOptions::ruled();
        style.group_columns = {0u, 1u, 2u};
        Bench::Report timings("Native model certified accuracy frontier", command_line.summary_fields());
        timings.set_dimension_columns({{"Workload"}, {"Storage"}, {"Approximation"},
                                       {"Outer/Sweep"}, {"Input bounding"}});
        timings.set_table_options(style);
        timings.set_time_unit(Bench::ReportTimeUnit::Microseconds);
        timings.set_parameter_header(IntervalCoefficients
            ? "Interval DP/MP128 | complete build | 7 samples | 12 degree pairs"
            : "Bounds DP/MP128 | complete build | 7 samples | 12 degree pairs");
        Bench::Table quality({{"Workload"}, {"Storage"}, {"Approximation"}, {"Outer"},
                              {"Sweep"}, {"Input bounding"}, {"Degree"}, {"Terms"},
                              {"Remainder"}, {"Coefficient radii"}, {"Midpoint error"},
                              {"2^-4"}, {"2^-8"}, {"2^-12"}, {"2^-16"},
                              {"Native lower"}, {"Native upper"}, {"Native width"}}, style);
        if constexpr (IntervalCoefficients) {
            frontier_campaign<ValidatedIntervalTaylorModelDP>("Taylor/DP", dp, runner, timings, quality);
            frontier_campaign<ValidatedIntervalChebyshevModelDP>("Chebyshev/DP", dp, runner, timings, quality);
            frontier_campaign<ValidatedIntervalTaylorModelMP>("Taylor/MP128", MultiplePrecision(128u), runner, timings, quality);
            frontier_campaign<ValidatedIntervalChebyshevModelMP>("Chebyshev/MP128", MultiplePrecision(128u), runner, timings, quality);
        } else {
            frontier_campaign<ValidatedBoundsTaylorModelDP>("Taylor/DP", dp, runner, timings, quality);
            frontier_campaign<ValidatedBoundsChebyshevModelDP>("Chebyshev/DP", dp, runner, timings, quality);
            frontier_campaign<ValidatedBoundsTaylorModelMP>("Taylor/MP128", MultiplePrecision(128u), runner, timings, quality);
            frontier_campaign<ValidatedBoundsChebyshevModelMP>("Chebyshev/MP128", MultiplePrecision(128u), runner, timings, quality);
        }
        timings.print();
        LOGGING_PRINTLN("Certified candidate quality and budget flags (display rounded only)")
        LOGGING_PRINTLN(quality.str())
        return 0;
    } catch (const std::exception& error) {
        LOGGING_PRINTLN("benchmark_native_model_accuracy_frontier"
                        << (IntervalCoefficients ? "_interval: " : ": ") << error.what())
        return 1;
    }
}

} // namespace Ariadne::NativeModelBenchmarkDetail

#endif
