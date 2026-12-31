/***************************************************************************
 *            benchmark_native_model_input_bounding.cpp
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

/** @file benchmark_native_model_input_bounding.cpp
 *  @brief Compare certified input bounds before native model approximation.
 */

#include "native_model_benchmark.hpp"

namespace {
using namespace Ariadne;
using namespace Ariadne::NativeModelBenchmarkDetail;
namespace Bench = Ariadne::Benchmarking;
using B = FloatDPBounds;

struct InputBoundingPolicy {
    const char* label;
    std::optional<BoundingSelection> method;
    SizeType depth;
};

//! \brief Use exactly the range dispatch of the normalized-model approximation.
template<class M>
B input_bound(const ScaledFunctionPatch<M>& argument, const InputBoundingPolicy& policy) {
    return PolynomialApproximationDetail::argument_range(argument.model(), policy.method, policy.depth);
}

template<class M>
void campaign(const std::string& backend, const Bench::Runner& runner,
              Bench::Report& timings, Bench::Table& quality) {
    const BoxDomainType parent{
        {    -1,     1},
        {-0.5_x, 1.5_x},
        {    -1,     1},
        {-0.5_x, 1.5_x}
    };
    BoxDomainType child = parent;
    child[0u] = IntervalDomainType(-1, 0);
    const InputBoundingPolicy policies[] = {
        {                      "Native",                                                                                   std::nullopt, 0u},
        {                 "Bernstein/0",                                                                      BoundingMethod::Bernstein, 0u},
        {                 "Bernstein/2",                                                                      BoundingMethod::Bernstein, 2u},
        {                      "Taylor",                                                                         BoundingMethod::Taylor, 0u},
        {                   "Chebyshev",                                                                      BoundingMethod::Chebyshev, 0u},
        {            "Taylor+Chebyshev",                            BoundingPolicy({BoundingMethod::Taylor, BoundingMethod::Chebyshev}), 0u},
        {"Taylor+Chebyshev+Bernstein/2", BoundingPolicy({BoundingMethod::Taylor, BoundingMethod::Chebyshev, BoundingMethod::Bernstein}), 2u}
    };
    for (const bool is_child: {false, true}) {
        const auto& domain = is_child ? child : parent;
        const std::string workload = is_child ? "tanh/d4/child" : "tanh/d4/parent";
        // Each pair satisfies x+y+xy=(1+x)(1+y)-1, with nonnegative factors.
        // The dyadic extrema are attained at vertices on these exact boxes.
        const B oracle = is_child ? B(-0.25_x, 0.6875_x, dp) : B(-0.25_x, 1.0_x, dp);
        for (const DegreeType sweep_grade: {DegreeType(6u), DegreeType(8u), DegreeType(10u),
                                            DegreeType(12u), DegreeType(14u)}) {
            const auto argument = coupled_argument<M>(domain, dp, sweep_grade);
            const auto input_accuracy = midpoint_accuracy(argument).upper_raw();
            const auto sweep_label = std::to_string(static_cast<unsigned int>(sweep_grade));
            for (const auto& policy: policies) {
                const std::string policy_label = policy.label;
                const B inner = input_bound(argument, policy);
                if (inner.lower_raw() > oracle.lower_raw() || inner.upper_raw() < oracle.upper_raw()) {
                    throw std::runtime_error("Input bound excludes an exact attained extremum: " +
                                             workload + "/" + backend + "/" + policy_label);
                }
                // Independent timing, once per prepared argument and policy.
                // Full approximate timings below already include this cost.
                measure(runner, timings, workload, backend, "-", "-/" + sweep_label,
                        "input/" + policy_label, [&] { return input_bound(argument, policy); });
                for (const DegreeType approximation_grade: {DegreeType(6u), DegreeType(8u), DegreeType(10u),
                                                            DegreeType(12u), DegreeType(14u)}) {
                    const auto approximation_label = std::to_string(static_cast<unsigned int>(approximation_grade));
                    const auto grades = approximation_label + "/" + sweep_label;
                    for (const auto method: {ApproximationMethod::Taylor, ApproximationMethod::Chebyshev}) {
                        const std::string method_name = method == ApproximationMethod::Taylor ? "Taylor" : "Chebyshev";
                        const auto build = [&] {
                            return approximate(Tanh{}, argument, method, approximation_grade, 4u,
                                               policy.method, policy.depth);
                        };
                        const auto result = build();
                        if (!(result.domain() == domain) || result.precision() != dp || result.degree() > sweep_grade) {
                            throw std::runtime_error("Unexpected degree, domain or precision");
                        }
                        const B output(cast_singleton(result.range()));
                        check_point_overlap(Tanh{}, result,
                                            workload + "/" + backend + "/" + method_name + "/" + grades + "/" + policy_label, output);
                        const auto outer = tanh_scalar_remainder(inner, method, approximation_grade);
                        const auto oracle_outer = tanh_scalar_remainder(oracle, method, approximation_grade);
                        const auto radii = accumulate_coefficient_radii(result, B(0u, dp)).upper_raw();
                        const auto error = midpoint_accuracy(result).upper_raw();
                        const auto hit = [&](unsigned bits) -> std::string {
                            const B target = B(1u, dp) / B(1u << bits, dp);
                            return error <= target.lower_raw() ? "hit" : "miss";
                        };
                        measure(runner, timings, workload, backend, method_name, grades,
                                "approximate/" + policy_label, build);
                        quality.add_row({workload, backend, method_name, approximation_label, sweep_label, policy_label,
                                         std::to_string(static_cast<unsigned int>(result.degree())),
                                         std::to_string(result.number_of_nonzeros()),
                                         shown(inner.lower_raw()), shown(inner.upper_raw()),
                                         shown(oracle.lower_raw()), shown(oracle.upper_raw()), shown(input_accuracy),
                                         shown(outer), shown(oracle_outer), shown(result.error().raw()),
                                         shown(radii), shown(error), hit(8u), hit(12u), hit(16u),
                                         shown(output.lower_raw()), shown(output.upper_raw())});
                    }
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
        // Preserve complete table rows independently of terminal width or pipes.
        Ariadne::Logger::instance().configuration().set_handles_multiline_output(false);
        // 2 bases * 2 boxes * 5 sweeps * 7 bounds * (1 input + 5 outer degrees * 2 methods).
        const Bench::Runner runner(command_line, 1540u);
        auto style = Bench::TableOptions::ruled();
        style.group_columns = {0u, 1u, 2u};
        Bench::Report timings("Native model approximation with selectable input bounding", command_line.summary_fields());
        timings.set_dimension_columns({{"Workload"}, {"Storage"}, {"Approximation"}, {"Outer/Sweep"}, {"Stage"}});
        timings.set_table_options(style);
        timings.set_time_unit(Bench::ReportTimeUnit::Microseconds);
        timings.set_parameter_header("Bounds DP | tanh/d4 | ordinary range, explicit methods and intersections | 7 samples");
        Bench::Table quality({{"Workload"}, {"Storage"}, {"Approximation"}, {"Outer"}, {"Sweep"}, {"Input bounding"}, {"Degree"}, {"Terms"}, {"Inner lower"}, {"Inner upper"}, {"Exact lower"}, {"Exact upper"}, {"Input error"}, {"Scalar analytic bound"}, {"Exact-range scalar bound"}, {"Remainder"}, {"Coefficient radii"}, {"Midpoint error"}, {"2^-8"}, {"2^-12"}, {"2^-16"}, {"Native lower"}, {"Native upper"}}, style);
        campaign<ValidatedBoundsTaylorModelDP>("Taylor/DP", runner, timings, quality);
        campaign<ValidatedBoundsChebyshevModelDP>("Chebyshev/DP", runner, timings, quality);
        timings.print();
        LOGGING_PRINTLN("Certified input bounds and resulting model quality (display rounded only)")
        LOGGING_PRINTLN(quality.str())
        return 0;
    } catch (const std::exception& error) {
        LOGGING_PRINTLN("benchmark_native_model_input_bounding: " << error.what())
        return 1;
    }
}
