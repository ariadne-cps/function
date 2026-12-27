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

#include "native_model_benchmark.hpp"

namespace {
using namespace Ariadne;
using namespace Ariadne::NativeModelBenchmarkDetail;
namespace Bench = Ariadne::Benchmarking;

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
        // Preserve complete table rows independently of terminal width or pipes.
        Ariadne::Logger::instance().configuration().set_handles_multiline_output(false);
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
