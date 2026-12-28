/***************************************************************************
 *            benchmark_taylor_bernstein_range.cpp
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

/** @file benchmark_taylor_bernstein_range.cpp
 *  @brief Compare certified Taylor and Bernstein model range enclosures and costs.
 */

#include <array>
#include <optional>
#include <stdexcept>
#include <string>

#include "function/box_function.hpp"
#include "function/function.hpp"
#include "function/scaling.hpp"
#include "function/taylor_function.hpp"

#include "ariadne-benchmarking.hpp"

namespace {
using namespace Ariadne;
namespace Bench = Ariadne::Benchmarking;

using Patch = ValidatedScalarMultivariateTaylorFunctionModelDP;
using BenchmarkFunction = ValidatedScalarMultivariateFunction;
using Bound = FloatDPBounds;
constexpr unsigned repetitions = 7u;
constexpr unsigned iterations = 8u;

//! \brief Validated direct interval evaluation, independent of the Taylor approximation.
Bound direct_range(const BenchmarkFunction& function, const BoxDomainType& box) {
    return cast_singleton(apply(function, UpperBoxType(box)));
}

//! \brief Compute three deterministic diagnostic point enclosures outside the timed region.
//! \details Overlap is necessary, not sufficient, for correctness when the reference is an interval.
std::array<Bound, 3u> point_references(const BenchmarkFunction& function, const BoxDomainType& box) {
    std::array<Bound, 3u> references{Bound(0, dp), Bound(0, dp), Bound(0, dp)};
    for (SizeType sample = 0u; sample != references.size(); ++sample) {
        BoxDomainType point(box.dimension(), IntervalDomainType(0, 0));
        for (SizeType axis_index = 0u; axis_index != box.dimension(); ++axis_index) {
            const auto& axis = box[axis_index];
            // All benchmark endpoints and midpoints are exactly representable in DP.
            const FloatDP coordinate = sample == 0u ? axis.lower_bound()
                                     : sample == 1u ? FloatDP(med(axis), dp)
                                                    : axis.upper_bound();
            point[axis_index] = IntervalDomainType(coordinate, coordinate);
        }
        references[sample] = direct_range(function, point);
    }
    return references;
}

//! \brief Report model degree, sparse term count and uniform remainder separately from bound widths.
void record_model(Bench::Table& metadata, const std::string& workload, const std::string& grade,
                  const char* domain_label, const Patch& patch) {
    metadata.add_row({workload, grade, domain_label, std::to_string(patch.degree()),
                      std::to_string(patch.model().number_of_terms()),
                      Bench::Table::number(patch.error().raw().get_d(), 12u)});
}

//! \brief Time repeated model construction without charging it to the range methods.
Patch construct_model(const BenchmarkFunction& function, const BoxDomainType& domain,
                      DegreeType degree_limit, const std::string& workload, const std::string& grade,
                      const Bench::Runner& runner, Bench::Report& timings) {
    const SweeperDP sweeper = GradedSweeper<FloatDP>(dp, degree_limit);
    std::optional<Patch> result;
    const auto samples = runner.run(workload + "/" + grade + "/construct", repetitions, [] {}, [&] {
        for (unsigned k = 0u; k != iterations; ++k) {
            result.emplace(domain, function, sweeper);
            Bench::keep_alive(*result);
        } }, [&] {
        if (!result || result->argument_size() != domain.dimension()) {
            throw std::runtime_error("Taylor construction changed dimension");
        } }, static_cast<double>(iterations));
    timings.add_row({workload, grade, "full", "construct"}, Bench::summarize(samples));
    return *result;
}

//! \brief Measure one range operation and independently report its resulting enclosure.
//! \details The diagnostic point evaluations and numeric display conversions are outside timing.
template<class Operation>
void measure_range(const std::string& workload, const std::string& grade,
                   const char* domain_label, const char* method, const Operation& operation,
                   const std::array<Bound, 3u>& references,
                   const Bench::Runner& runner, Bench::Report& timings, Bench::Table& quality) {
    const std::string name = workload + "/" + grade + "/" + domain_label + "/" + method;
    Bound result(0, dp);
    const auto samples = runner.run(name, repetitions, [] {}, [&] {
        for (unsigned k = 0u; k != iterations; ++k) {
            result = operation();
            Bench::keep_alive(result);
        } }, [&] {
        for (const auto& reference: references) {
            if (!consistent(result, reference)) {
                throw std::runtime_error("Disjoint diagnostic point enclosure: " + name);
            }
        } }, static_cast<double>(iterations));
    timings.add_row({workload, grade, domain_label, method}, Bench::summarize(samples));
    const Bound width = Bound(result.upper_raw()) - Bound(result.lower_raw());
    quality.add_row({workload, grade, domain_label, method,
                     Bench::Table::number(result.lower_raw().get_d(), 12u),
                     Bench::Table::number(result.upper_raw().get_d(), 12u),
                     Bench::Table::number(width.upper_raw().get_d(), 12u)});
}

//! \brief Compare methods for the same requested physical domain and source model.
void measure_box(const BenchmarkFunction& function, const Patch& model, const BoxDomainType& box,
                 bool full, const std::string& workload, const std::string& grade,
                 const Bench::Runner& runner, Bench::Report& timings,
                 Bench::Table& quality, Bench::Table& metadata) {
    const char* domain_label = full ? "full" : "subbox";
    const auto references = point_references(function, box);
    const Patch prepared = full ? model : restriction(model, box);
    record_model(metadata, workload, grade, domain_label, prepared);
    const auto native = [&]() -> Bound {
        if (full) {
            return cast_singleton(model.range());
        }
        return cast_singleton(restriction(model, box).range());
    };
    const auto bernstein = [&](SizeType depth) -> Bound {
        return cast_singleton(model.range(box, BoundingMethod::Bernstein, depth));
    };
    const auto combined = [&]() -> Bound {
        return cast_singleton(model.range(box, BoundingPolicy({BoundingMethod::Taylor, BoundingMethod::Bernstein}), 2u));
    };
    if (!refines(bernstein(2u), bernstein(0u)) || !refines(bernstein(4u), bernstein(2u))) {
        throw std::runtime_error("Bernstein subdivision did not refine its parent enclosure");
    }
    measure_range(workload, grade, domain_label, "direct/apply", [&] { return direct_range(function, box); }, references, runner, timings, quality);
    measure_range(workload, grade, domain_label, "native/prepared", [&] { return cast_singleton(prepared.range()); }, references, runner, timings, quality);
    if (!full) {
        measure_range(workload, grade, domain_label, "native/restrict+range", native,
                      references, runner, timings, quality);
    }
    for (const SizeType depth: {SizeType(0u), SizeType(2u), SizeType(4u)}) {
        const std::string method = "Bernstein/" + std::to_string(depth);
        measure_range(workload, grade, domain_label, method.c_str(), [&] { return bernstein(depth); }, references, runner, timings, quality);
    }
    measure_range(workload, grade, domain_label, "Taylor+Bernstein/2", combined,
                  references, runner, timings, quality);
}

//! \brief Exercise several sweeping grades for a fixed independently defined function.
void measure_workload(const char* label, const BenchmarkFunction& function, const Bench::Runner& runner,
                      Bench::Report& timings, Bench::Table& quality, Bench::Table& metadata) {
    const BoxDomainType domain{
        {    -1,     1},
        {-0.5_x, 1.5_x}
    };
    const BoxDomainType subbox{
        {-0.5_x, 0.25_x},
        {     0,  0.5_x}
    };
    const std::string workload(label);
    for (const DegreeType degree_limit: {DegreeType(2u), DegreeType(4u), DegreeType(6u), DegreeType(8u)}) {
        const std::string grade = std::to_string(degree_limit);
        const Patch model = construct_model(function, domain, degree_limit, workload, grade, runner, timings);
        measure_box(function, model, domain, true, workload, grade, runner, timings, quality, metadata);
        measure_box(function, model, subbox, false, workload, grade, runner, timings, quality, metadata);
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
        const Bench::Runner runner(command_line, 224u);
        auto style = Bench::TableOptions::ruled();
        style.group_columns = {0u, 1u, 2u};
        Bench::Report timings("Taylor and Bernstein ranges: time per call", command_line.summary_fields());
        timings.set_dimension_columns({{"Workload"}, {"Grade"}, {"Box"}, {"Method"}});
        timings.set_table_options(style);
        timings.set_time_unit(Bench::ReportTimeUnit::Microseconds);
        timings.set_parameter_header("DP validated | 8 calls per sample | 7 samples | 2 variables");
        Bench::Table quality({
                                 {"Workload"},
                                 {"Grade"},
                                 {"Box"},
                                 {"Method"},
                                 {"Lower", 0u, Bench::TableAlignment::Right},
                                 {"Upper", 0u, Bench::TableAlignment::Right},
                                 {"Width", 0u, Bench::TableAlignment::Right}
        },
                             style);
        Bench::Table metadata({
                                  {"Workload"},
                                  {"Grade"},
                                  {"Box"},
                                  {"Degree", 0u, Bench::TableAlignment::Right},
                                  {"Terms", 0u, Bench::TableAlignment::Right},
                                  {"Remainder", 0u, Bench::TableAlignment::Right}
        },
                              style);

        // A synthetic two-state field (x'=y, y'=-x/2), not the Barr3 fixture.
        // Derive the residual functions before model construction: the value
        // remainder of a Taylor model provides no derivative certificate.
        const auto x = EffectiveScalarMultivariateFunction::coordinate(2u, 0u);
        const auto y = EffectiveScalarMultivariateFunction::coordinate(2u, 1u);
        const auto polynomial = sqr(x + y) + sqr(sqr(x - y)) / 16 + sqr(sqr(sqr(x))) / 64;
        const auto polynomial_residual = polynomial + derivative(polynomial, 0u) * y - derivative(polynomial, 1u) * x / 2;
        const auto h = tanh((x + 2 * y) / 4);
        const auto barrier = h + sqr(x) / 8;
        const auto barrier_residual = barrier + (1 - sqr(h)) * (y - x) / 4 + x * y / 4;
        measure_workload("polynomial/B", BenchmarkFunction(polynomial), runner, timings, quality, metadata);
        measure_workload("polynomial/R", BenchmarkFunction(polynomial_residual), runner, timings, quality, metadata);
        measure_workload("tanh/B", BenchmarkFunction(barrier), runner, timings, quality, metadata);
        measure_workload("tanh/R", BenchmarkFunction(barrier_residual), runner, timings, quality, metadata);
        timings.print();
        LOGGING_PRINTLN("Certified enclosure endpoints and widths (approximate display only)")
        LOGGING_PRINTLN(quality.str())
        LOGGING_PRINTLN("Prepared Taylor models (full and restricted); original uniform error included in each bound")
        LOGGING_PRINTLN(metadata.str())
        return 0;
    } catch (const std::exception& error) {
        LOGGING_PRINTLN("benchmark_taylor_bernstein_range: " << error.what())
        return 1;
    }
}
