/***************************************************************************
 *            benchmark_native_model_degree_control.cpp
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

/** @file benchmark_native_model_degree_control.cpp
 *  @brief Diagnose independent outer approximation and model sweeping degrees.
 */

#include "native_model_benchmark.hpp"

namespace {
using namespace Ariadne;
using namespace Ariadne::NativeModelBenchmarkDetail;
namespace Bench = Ariadne::Benchmarking;
using B = FloatDPBounds;

//! \brief Recompute the analytic scalar certificate used by the public dispatcher.
//! \details This is a separate bound, not an additive decomposition of the final error.
FloatDP scalar_remainder(const B& domain, ApproximationMethod method, DegreeType approximation_grade) {
    if (method == ApproximationMethod::Taylor) {
        return certified_taylor_truncation_error(Tanh{}, domain, domain.value(), approximation_grade, 4u).raw();
    }
    return certified_chebyshev_interpolation(Tanh{}, domain, approximation_grade, 4u).remainder.raw();
}

template<class M>
void campaign(const std::string& backend, const Bench::Runner& runner,
              Bench::Report& timings, Bench::Table& quality) {
    const BoxDomainType parent{{-1, 1}, {-0.5_x, 1.5_x}, {-1, 1}, {-0.5_x, 1.5_x}};
    BoxDomainType child = parent;
    child[0u] = IntervalDomainType(-1, 0);
    for (const bool is_child: {false, true}) {
        const auto& domain = is_child ? child : parent;
        const std::string workload = is_child ? "tanh/d4/child" : "tanh/d4/parent";
        for (const DegreeType sweep_grade: {DegreeType(6u), DegreeType(8u), DegreeType(10u),
                                             DegreeType(12u), DegreeType(14u)}) {
            const auto argument = coupled_argument<M>(domain, dp, sweep_grade);
            // The public dispatcher works on the normalized model's full native range.
            const B inner_range(cast_singleton(argument.model().range()));
            const auto input_accuracy = midpoint_accuracy(argument).upper_raw();
            const auto sweep_label = std::to_string(static_cast<unsigned int>(sweep_grade));
            for (const DegreeType approximation_grade: {DegreeType(6u), DegreeType(8u), DegreeType(10u),
                                                         DegreeType(12u), DegreeType(14u)}) {
                const auto approximation_label = std::to_string(static_cast<unsigned int>(approximation_grade));
                const auto grades = approximation_label + "/" + sweep_label;
                for (const auto method: {ApproximationMethod::Taylor, ApproximationMethod::Chebyshev}) {
                    const std::string method_name = method == ApproximationMethod::Taylor ? "Taylor" : "Chebyshev";
                    const auto build = [&] { return approximate(Tanh{}, argument, method, approximation_grade, 4u); };
                    const auto result = build();
                    if (!(result.domain() == domain) || result.precision() != dp || result.degree() > sweep_grade) {
                        throw std::runtime_error("Unexpected degree, domain or precision");
                    }
                    const B native(cast_singleton(result.range(BoundingMethod::Native)));
                    check_point_overlap(Tanh{}, result, workload + "/" + backend + "/" + method_name + "/" + grades, native);
                    const auto outer = scalar_remainder(inner_range, method, approximation_grade);
                    const auto radii = accumulate_coefficient_radii(result, B(0u, dp)).upper_raw();
                    const auto error = midpoint_accuracy(result).upper_raw();
                    const auto hit = [&](unsigned bits) -> std::string {
                        const B target = B(1u, dp) / B(1u << bits, dp);
                        return error <= target.lower_raw() ? "hit" : "miss";
                    };
                    measure(runner, timings, workload, backend, method_name, grades, "approximate", build);
                    quality.add_row({workload, backend, method_name, approximation_label, sweep_label,
                                     std::to_string(static_cast<unsigned int>(result.degree())),
                                     std::to_string(result.number_of_nonzeros()),
                                     shown(inner_range.lower_raw()), shown(inner_range.upper_raw()),
                                     shown(input_accuracy), shown(outer), shown(result.error().raw()),
                                     shown(radii), shown(error), hit(8u), hit(12u), hit(16u),
                                     shown(native.lower_raw()), shown(native.upper_raw())});
                }
            }
        }
    }
}

} // namespace

int main(int argc, const char* argv[]) {
    try {
        Bench::CommandLine command_line;
        if (!command_line.acquire(argc, argv)) {
            return 0;
        }
        // 2 bases * 2 domains * 5 approximation degrees * 5 sweep grades * 2 methods.
        const Bench::Runner runner(command_line, 200u);
        auto style = Bench::TableOptions::ruled();
        style.group_columns = {0u, 1u, 2u};
        Bench::Report timings("Native model approximation and sweeping degree control", command_line.summary_fields());
        timings.set_dimension_columns({{"Workload"}, {"Storage"}, {"Approximation"}, {"Outer/Sweep"}, {"Stage"}});
        timings.set_table_options(style);
        timings.set_time_unit(Bench::ReportTimeUnit::Microseconds);
        timings.set_parameter_header("Bounds DP | tanh/d4 | independent degrees 6,8,10,12,14 | 7 samples");
        Bench::Table quality({{"Workload"}, {"Storage"}, {"Approximation"}, {"Outer"}, {"Sweep"},
                              {"Degree"}, {"Terms"}, {"Inner lower"}, {"Inner upper"}, {"Input error"},
                              {"Scalar analytic bound"}, {"Remainder"}, {"Coefficient radii"}, {"Midpoint error"},
                              {"2^-8"}, {"2^-12"}, {"2^-16"}, {"Native lower"}, {"Native upper"}}, style);
        campaign<ValidatedBoundsTaylorModelDP>("Taylor/DP", runner, timings, quality);
        campaign<ValidatedBoundsChebyshevModelDP>("Chebyshev/DP", runner, timings, quality);
        timings.print();
        LOGGING_PRINTLN("Independent degree controls and certified bounds (display rounded only)")
        LOGGING_PRINTLN(quality.str())
        return 0;
    } catch (const std::exception& error) {
        LOGGING_PRINTLN("benchmark_native_model_degree_control: " << error.what())
        return 1;
    }
}
