/***************************************************************************
 *            benchmark_native_model_accuracy.cpp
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

/** @file benchmark_native_model_accuracy.cpp
 *  @brief Compare native polynomial model strategies at equal certified accuracy.
 */

#include <limits>
#include <optional>
#include <string_view>
#include <vector>

#include "function/bernstein_model.hpp"
#include "native_model_benchmark.hpp"

namespace {
using namespace Ariadne;
using namespace Ariadne::NativeModelBenchmarkDetail;
namespace Bench = Ariadne::Benchmarking;

template<class M, class OP>
ScaledFunctionPatch<M> construct_accuracy_candidate(OP op, const BoxDomainType& domain,
                                                    typename M::PrecisionType precision,
                                                    DegreeType outer_grade, ApproximationMethod method) {
    // The workload has mathematical total degree two. Sparse models
    // use that degree, whereas the dense Bernstein tensor has degree one
    // on every active axis, and its degree() returns their sum.
    // Composition with an outer degree-n polynomial can multiply either
    // representation degree by n. Do not truncate either representation.
    const SizeType input_representation_degree = [&]() -> SizeType {
        if constexpr (requires(const M& model) { model.expansion(); }) {
            return 2u;
        } else {
            return domain.dimension();
        }
    }();
    if (input_representation_degree == 0u ||
        input_representation_degree > std::numeric_limits<DegreeType>::max() ||
        outer_grade > std::numeric_limits<DegreeType>::max() / input_representation_degree) {
        throw std::invalid_argument("Benchmark outer grade exceeds the model-degree budget range");
    }
    const auto model_degree_cap = static_cast<DegreeType>(input_representation_degree * outer_grade);
    const auto argument = coupled_argument<M>(domain, precision, model_degree_cap);
    if (argument.model().degree() != input_representation_degree) {
        throw std::runtime_error("Coupled benchmark input representation degree changed; revisit the composition degree cap");
    }
    return approximate(op, argument, method, outer_grade, 4u);
}

template<class M>
void report_selection(Bench::Table& table, const std::string& workload,
                      const std::string& backend, const std::string& method,
                      const std::string& target, const char* route, const Selection<M>& result) {
    table.add_row({workload, backend, method, target, route, result.patch ? "hit" : "miss",
                   std::to_string(static_cast<unsigned int>(result.requested)),
                   std::to_string(result.attempts), shown(result.last_error)});
}

template<class M, class OP>
void workload(const std::string& name, OP op, const std::string& backend,
              typename M::PrecisionType pr, bool mixed_only, const Bench::Runner& runner,
              Bench::Report& timings, Bench::Table& quality, Bench::Table& selections) {
    using B = Bounds<typename M::RawFloatType>;
    using S = ScaledFunctionPatch<M>;
    for (const SizeType dimension: {SizeType(2u), SizeType(4u)}) {
        BoxDomainType domain(dimension, IntervalDomainType(-1, 1));
        for (SizeType i = 1u; i < dimension; i += 2u) {
            domain[i] = IntervalDomainType(-0.5_x, 1.5_x);
        }
        BoxDomainType child = domain;
        child[0u] = IntervalDomainType(-1, 0);
        const std::string label = name + "/d" + std::to_string(dimension);
        for (const unsigned bits: {4u, 8u, 12u, 16u}) {
            const auto budget = (B(1u, pr) / B(1u << bits, pr)).lower_raw();
            const std::string target = "2^-" + std::to_string(bits);
            std::vector<ApproximationMethod> methods;
            if constexpr (requires(const M& model) { model.expansion(); }) {
                // The baseline already covers both sparse bases with Taylor
                // and Chebyshev approximation. Only direct Bernstein is missing.
                methods = mixed_only
                            ? std::vector<ApproximationMethod>{ApproximationMethod::Bernstein}
                            : std::vector<ApproximationMethod>{ApproximationMethod::Taylor, ApproximationMethod::Chebyshev};
            } else {
                // Native Bernstein approximation/storage was measured in F5b.
                methods = mixed_only
                            ? std::vector<ApproximationMethod>{ApproximationMethod::Taylor, ApproximationMethod::Chebyshev}
                            : std::vector<ApproximationMethod>{ApproximationMethod::Bernstein};
            }
            for (const auto method: methods) {
                const std::string method_name =
                    method == ApproximationMethod::Taylor ? "Taylor" : method == ApproximationMethod::Chebyshev ? "Chebyshev"
                                                                                                                : "Bernstein";
                const auto build_parent = [&](DegreeType grade) { return construct_accuracy_candidate<M>(op, domain, pr, grade, method); };
                const auto build_child = [&](DegreeType grade) { return construct_accuracy_candidate<M>(op, child, pr, grade, method); };
                const auto parent = select_model<M>(build_parent, budget);
                const auto rebuilt = select_model<M>(build_child, budget);
                measure(runner, timings, label, backend, method_name, target, "parent/search",
                        [&] { return select_model<M>(build_parent, budget); });
                measure(runner, timings, label, backend, method_name, target, "child/search",
                        [&] { return select_model<M>(build_child, budget); });
                report_selection(selections, label, backend, method_name, target, "parent", parent);
                report_selection(selections, label, backend, method_name, target, "rebuild", rebuilt);

                // Reuse is conditional on an existing certified parent. A miss
                // is not a successful strategy, even if a different grade could work.
                if (parent.patch) {
                    const S restricted = restriction(*parent.patch, child);
                    if (!(restricted.domain() == child) || restricted.precision() != pr) {
                        throw std::runtime_error("Restricted child domain or precision changed");
                    }
                    const auto error = midpoint_accuracy(restricted).upper_raw();
                    const bool hit = error <= budget;
                    selections.add_row({label, backend, method_name, target, "restrict", hit ? "hit" : "miss",
                                        std::to_string(static_cast<unsigned int>(parent.requested)),
                                        "1", shown(error)});
                    measure(runner, timings, label, backend, method_name, target, "parent/build-selected",
                            [&] { return build_parent(parent.requested); });
                    // Charge the certificate check to the reuse decision.
                    measure(runner, timings, label, backend, method_name, target, "child/restrict+check",
                            [&] {
                                S candidate = restriction(*parent.patch, child);
                                const bool accepted = midpoint_accuracy(candidate).upper_raw() <= budget;
                                Bench::keep_alive(accepted);
                                return candidate;
                            });
                    record(op, *parent.patch, label, backend, method_name, target, "parent", runner, timings, quality);
                    if (hit) {
                        record(op, restricted, label, backend, method_name, target, "restricted", runner, timings, quality);
                    }
                } else {
                    selections.add_row({label, backend, method_name, target, "restrict", "no-parent", "-", "0", "-"});
                }
                if (rebuilt.patch) {
                    if (!(rebuilt.patch->domain() == child) || rebuilt.patch->precision() != pr) {
                        throw std::runtime_error("Rebuilt child domain or precision changed");
                    }
                    measure(runner, timings, label, backend, method_name, target, "child/build-selected",
                            [&] { return build_child(rebuilt.requested); });
                    record(op, *rebuilt.patch, label, backend, method_name, target, "rebuilt", runner, timings, quality);
                }
            }
        }
    }
}

template<class M>
void campaign(const std::string& backend, typename M::PrecisionType pr,
              bool mixed_only, const Bench::Runner& runner, Bench::Report& timings, Bench::Table& quality,
              Bench::Table& selections) {
    workload<M>("tanh", Tanh{}, backend, pr, mixed_only, runner, timings, quality, selections);
    workload<M>("exp", Exp{}, backend, pr, mixed_only, runner, timings, quality, selections);
}

} // namespace

int main(int argc, const char* argv[]) {
    try {
        // This campaign selector is local to this executable. Forward
        // all other arguments unchanged to the shared benchmark parser.
        bool mixed_only = false;
        std::vector<const char*> benchmark_args{argv[0]};
        for (int i = 1; i < argc; ++i) {
            if (std::string_view(argv[i]) == "--mixed-only") {
                mixed_only = true;
            } else {
                benchmark_args.push_back(argv[i]);
            }
        }
        const int benchmark_argc = static_cast<int>(benchmark_args.size());
        benchmark_args.push_back(nullptr);
        Bench::CommandLine command_line;
        if (!command_line.acquire(benchmark_argc, benchmark_args.data())) {
            return 0;
        }
        // Preserve complete table rows independently of terminal width or pipes.
        Ariadne::Logger::instance().configuration().set_handles_multiline_output(false);
        // Five baseline or four complementary storage/approximation pairs.
        // 3 precisions * 2 workloads * 2 dimensions * 4 budgets,
        // up to 11 timing rows per configuration.
        const SizeType pair_count = mixed_only ? 4u : 5u;
        const Bench::Runner runner(command_line, pair_count * 3u * 2u * 2u * 4u * 11u);
        auto style = Bench::TableOptions::ruled();
        style.group_columns = {0u, 1u, 2u, 3u};
        Bench::Report timings(mixed_only ? "Mixed polynomial model equal certified accuracy (F6b)"
                                         : "Native polynomial model equal certified accuracy",
                              command_line.summary_fields());
        timings.set_dimension_columns({{"Workload"}, {"Storage"}, {"Approximation"}, {"Budget"}, {"Stage"}});
        timings.set_table_options(style);
        timings.set_time_unit(Bench::ReportTimeUnit::Microseconds);
        timings.set_parameter_header(mixed_only
                                         ? "Mixed-only | Bounds DP53/MP53/MP128 | 7 samples | grades 2,4,6,8,10 | model cap=input representation degree x outer grade"
                                         : "Bounds DP53/MP53/MP128 | 7 samples | grades 2,4,6,8,10 | model cap=input representation degree x outer grade");
        Bench::Table quality({{"Workload"}, {"Storage"}, {"Approximation"}, {"Budget"}, {"Box"}, {"Degree"}, {"Terms/controls"}, {"Remainder"}, {"Midpoint error"}, {"Native lower"}, {"Native upper"}, {"Native width"}, {"Bernstein lower"}, {"Bernstein upper"}, {"Bernstein width"}}, style);
        Bench::Table selections({{"Workload"}, {"Storage"}, {"Approximation"}, {"Budget"}, {"Route"}, {"Status"}, {"Requested grade"}, {"Attempts"}, {"Last error"}}, style);
        campaign<ValidatedBoundsTaylorModelDP>("Taylor/DP", dp, mixed_only, runner, timings, quality, selections);
        campaign<ValidatedBoundsChebyshevModelDP>("Chebyshev/DP", dp, mixed_only, runner, timings, quality, selections);
        campaign<ValidatedBoundsBernsteinModelDP>("Bernstein/DP53", dp, mixed_only, runner, timings, quality, selections);
        campaign<ValidatedBoundsTaylorModelMP>("Taylor/MP53", MultiplePrecision(53u), mixed_only, runner, timings, quality, selections);
        campaign<ValidatedBoundsChebyshevModelMP>("Chebyshev/MP53", MultiplePrecision(53u), mixed_only, runner, timings, quality, selections);
        campaign<ValidatedBoundsBernsteinModelMP>("Bernstein/MP53", MultiplePrecision(53u), mixed_only, runner, timings, quality, selections);
        campaign<ValidatedBoundsTaylorModelMP>("Taylor/MP128", MultiplePrecision(128u), mixed_only, runner, timings, quality, selections);
        campaign<ValidatedBoundsChebyshevModelMP>("Chebyshev/MP128", MultiplePrecision(128u), mixed_only, runner, timings, quality, selections);
        campaign<ValidatedBoundsBernsteinModelMP>("Bernstein/MP128", MultiplePrecision(128u), mixed_only, runner, timings, quality, selections);
        timings.print();
        LOGGING_PRINTLN("Certified accuracy selections (misses are not successful timings)")
        LOGGING_PRINTLN(selections.str())
        LOGGING_PRINTLN("Certified model and range quality for successful routes (display rounded only)")
        LOGGING_PRINTLN(quality.str())
        return 0;
    } catch (const std::exception& error) {
        LOGGING_PRINTLN("benchmark_native_model_accuracy: " << error.what())
        return 1;
    }
}
