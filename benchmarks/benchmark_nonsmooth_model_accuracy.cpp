/***************************************************************************
 *            benchmark_nonsmooth_model_accuracy.cpp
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

/** @file benchmark_nonsmooth_model_accuracy.cpp
 *  @brief Compare certified approximations of continuous nonsmooth functions.
 *  @details Motivated by Huang, Fan, Li, Chen and Zhu, "ReachNN: Reachability
 *  Analysis of Neural-Network Controlled Systems", ACM Transactions on
 *  Embedded Computing Systems 18(5s), 2019, DOI 10.1145/3358228; and Huang,
 *  Fan, Chen, Li and Zhu, "POLAR: A Polynomial Arithmetic Framework for
 *  Verifying Neural-Network Controlled Systems", ATVA 2022, LNCS 13505,
 *  pp. 414-430, DOI 10.1007/978-3-031-19992-9_27 (preprint arXiv:2106.13867).
 *  This measures scalar Function models, not network abstraction or
 *  reachability, and does not implement their remainder algorithms.
 */

#include "function/bernstein_model.hpp"
#include "native_model_benchmark.hpp"

namespace {
using namespace Ariadne;
using namespace Ariadne::NativeModelBenchmarkDetail;
namespace Bench = Ariadne::Benchmarking;

//! \brief Independently known exact dyadic input and output values.
struct Sample {
    ExactDouble input;
    ExactDouble output;
};

template<class M, class Build>
void workload(const std::string& name, const std::string& backend,
              const BoxDomainType& domain, const Bounds<typename M::RawFloatType>& oracle,
              std::initializer_list<Sample> samples, Build build,
              const Bench::Runner& runner, Bench::Report& timings, Bench::Table& quality) {
    using F = typename M::RawFloatType;
    using B = Bounds<F>;
    using S = ScaledFunctionPatch<M>;
    const auto pr = oracle.precision();
    for (const auto method: {ApproximationMethod::Taylor, ApproximationMethod::Chebyshev, ApproximationMethod::Bernstein}) {
        const std::string method_name = method == ApproximationMethod::Taylor ? "Taylor" : method == ApproximationMethod::Chebyshev ? "Chebyshev"
                                                                                                                                    : "Bernstein";
        for (const DegreeType grade: {DegreeType(4u), DegreeType(8u), DegreeType(16u)}) {
            for (const SizeType depth: {SizeType(2u), SizeType(6u)}) {
                const auto grade_label = std::to_string(static_cast<unsigned int>(grade)) + "/" + std::to_string(depth);
                const auto construct = [&] { return build(method, grade, depth); };
                const S result = construct();
                if (!(result.domain() == domain) || result.precision() != pr) {
                    throw std::runtime_error("Approximation changed domain or precision: " + name + "/" + backend);
                }
                const auto bound = [&] {
                    return B(cast_singleton(result.range(BoundingMethod::Bernstein, 2u)));
                };
                const B range = bound();
                if (range.lower_raw() > oracle.lower_raw() || range.upper_raw() < oracle.upper_raw()) {
                    throw std::runtime_error("Certified range excludes an attained extremum: " + name + "/" + backend);
                }
                for (const auto& sample: samples) {
                    const B expected(sample.output, pr);
                    const B actual = evaluation_bounds(result, Vector<B>{B(sample.input, pr)});
                    if (!decide(refines(expected, actual))) {
                        throw std::runtime_error("Certified evaluation excludes an exact sample: " +
                                                 name + "/" + backend + "/" + method_name + "/" + grade_label);
                    }
                }
                const auto error = midpoint_accuracy(result).upper_raw();
                const auto hit = [&](unsigned bits) -> std::string {
                    return error <= (B(1u, pr) / B(1u << bits, pr)).lower_raw() ? "hit" : "miss";
                };
                const B width = B(range.upper_raw()) - B(range.lower_raw());
                const B lower_excess = B(oracle.lower_raw()) - B(range.lower_raw());
                const B upper_excess = B(range.upper_raw()) - B(oracle.upper_raw());
                const std::string nonnegative = range.lower_raw() >= 0 ? "proved" : "not-proved";
                const std::string confined = range.lower_raw() >= oracle.lower_raw() &&
                                                     range.upper_raw() <= oracle.upper_raw()
                                               ? "proved"
                                               : "not-proved";
                measure(runner, timings, name, backend, method_name, grade_label, "construct", construct);
                measure(runner, timings, name, backend, method_name, grade_label, "Bernstein/2", bound);
                quality.add_row({name, backend, method_name, grade_label,
                                 std::to_string(static_cast<unsigned int>(result.degree())),
                                 std::to_string(stored_term_count(result)), shown(result.error().raw()), shown(error),
                                 hit(2u), hit(4u), hit(6u), hit(8u),
                                 shown(range.lower_raw()), shown(range.upper_raw()), shown(width.upper_raw()),
                                 shown(lower_excess.upper_raw()), shown(upper_excess.upper_raw()),
                                 nonnegative, confined});
            }
        }
    }
}

template<class M>
void campaign(const std::string& backend, typename M::PrecisionType pr,
              const Bench::Runner& runner, Bench::Report& timings, Bench::Table& quality) {
    using F = typename M::RawFloatType;
    using B = Bounds<F>;
    using S = ScaledFunctionPatch<M>;
    const Sweeper<F> full = TrivialSweeper<F>(pr);
    const BoxDomainType symmetric{
        {-1, 1}
    };
    const BoxDomainType unit{
        {0, 1}
    };
    const S x = S::coordinate(symmetric, 0u, full);
    const S u = S::coordinate(unit, 0u, full);
    const S zero = S::zero(symmetric, full);
    // Keep input bounding independent of storage and approximation.
    const auto abs_model = [&](const S& argument, ApproximationMethod method, DegreeType grade, SizeType depth) {
        return approximate(Abs{}, argument, method, grade, depth, BoundingMethod::Bernstein, 0u);
    };
    workload<M>("abs/cusp", backend, symmetric, B(0u, 1u, pr), {
                                                                   {-1.0_x, 1.0_x},
                                                                   {-0.5_x, 0.5_x},
                                                                   { 0.0_x, 0.0_x},
                                                                   { 0.5_x, 0.5_x},
                                                                   { 1.0_x, 1.0_x}
    },
                [&](auto method, auto grade, auto depth) { return abs_model(x, method, grade, depth); }, runner, timings, quality);
    workload<M>("relu/cusp", backend, symmetric, B(0u, 1u, pr), {
                                                                    {-1.0_x, 0.0_x},
                                                                    {-0.5_x, 0.0_x},
                                                                    { 0.0_x, 0.0_x},
                                                                    { 0.5_x, 0.5_x},
                                                                    { 1.0_x, 1.0_x}
    },
                [&](auto method, auto grade, auto depth) { return approximate(Max{}, x, zero, method, grade, depth, BoundingMethod::Bernstein, 0u); }, runner, timings, quality);
    // Saturation at +/-1/2 is a difference of two shifted absolute
    // values. Avoid nested approximation (and artificial degree growth).
    const S left = x + B(0.5_x, pr);
    const S right = x - B(0.5_x, pr);
    workload<M>("saturation/two-kinks", backend, symmetric, B(-0.5_x, 0.5_x, pr), {
                                                                                      {-1.0_x, -0.5_x},
                                                                                      {-0.5_x, -0.5_x},
                                                                                      { 0.0_x,  0.0_x},
                                                                                      { 0.5_x,  0.5_x},
                                                                                      { 1.0_x,  0.5_x}
    },
                [&](auto method, auto grade, auto depth) { return (abs_model(left, method, grade, depth) - abs_model(right, method, grade, depth)) / B(2u, pr); }, runner, timings, quality);
    workload<M>("sqrt/endpoint", backend, unit, B(0u, 1u, pr), {
                                                                   {   0.0_x,  0.0_x},
                                                                   {0.0625_x, 0.25_x},
                                                                   {  0.25_x,  0.5_x},
                                                                   {0.5625_x, 0.75_x},
                                                                   {   1.0_x,  1.0_x}
    },
                [&](auto method, auto grade, auto depth) { return approximate(Sqrt{}, u, method, grade, depth, BoundingMethod::Bernstein, 0u); }, runner, timings, quality);
    workload<M>("cbrt/crossing", backend, symmetric, B(-1, 1, pr), {
                                                                       {  -1.0_x, -1.0_x},
                                                                       {-0.125_x, -0.5_x},
                                                                       {   0.0_x,  0.0_x},
                                                                       { 0.125_x,  0.5_x},
                                                                       {   1.0_x,  1.0_x}
    },
                [&](auto method, auto grade, auto depth) { return approximate(Root{}, x, 3, method, grade, depth, BoundingMethod::Bernstein, 0u); }, runner, timings, quality);
}
} // namespace

int main(int argc, const char* argv[]) {
    try {
        Bench::CommandLine command_line;
        if (!command_line.acquire(argc, argv)) {
            return 0;
        }
        Ariadne::Logger::instance().configuration().set_handles_multiline_output(false);
        // 9 backends * 5 workloads * 3 methods * 3 grades * 2 depths * 2 stages.
        const Bench::Runner runner(command_line, 1620u);
        auto style = Bench::TableOptions::ruled();
        style.group_columns = {0u, 1u, 2u};
        Bench::Report timings("Nonsmooth and singular certified model accuracy", command_line.summary_fields());
        timings.set_dimension_columns({{"Workload"}, {"Storage"}, {"Approximation"}, {"Grade/Depth"}, {"Stage"}});
        timings.set_table_options(style);
        timings.set_time_unit(Bench::ReportTimeUnit::Microseconds);
        timings.set_parameter_header("Bounds DP53/MP53/MP128 | 7 samples | no sweeping | input Bernstein/0 | output Bernstein/2");
        Bench::Table quality({{"Workload"}, {"Storage"}, {"Approximation"}, {"Grade/Depth"}, {"Degree"}, {"Terms/controls"}, {"Remainder"}, {"Midpoint error"}, {"2^-2"}, {"2^-4"}, {"2^-6"}, {"2^-8"}, {"Lower"}, {"Upper"}, {"Width"}, {"Lower excess"}, {"Upper excess"}, {"Nonnegative"}, {"Exact-range confinement"}}, style);
        campaign<ValidatedBoundsTaylorModelDP>("Taylor/DP53", dp, runner, timings, quality);
        campaign<ValidatedBoundsChebyshevModelDP>("Chebyshev/DP53", dp, runner, timings, quality);
        campaign<ValidatedBoundsBernsteinModelDP>("Bernstein/DP53", dp, runner, timings, quality);
        campaign<ValidatedBoundsTaylorModelMP>("Taylor/MP53", MultiplePrecision(53u), runner, timings, quality);
        campaign<ValidatedBoundsChebyshevModelMP>("Chebyshev/MP53", MultiplePrecision(53u), runner, timings, quality);
        campaign<ValidatedBoundsBernsteinModelMP>("Bernstein/MP53", MultiplePrecision(53u), runner, timings, quality);
        campaign<ValidatedBoundsTaylorModelMP>("Taylor/MP128", MultiplePrecision(128u), runner, timings, quality);
        campaign<ValidatedBoundsChebyshevModelMP>("Chebyshev/MP128", MultiplePrecision(128u), runner, timings, quality);
        campaign<ValidatedBoundsBernsteinModelMP>("Bernstein/MP128", MultiplePrecision(128u), runner, timings, quality);
        timings.print();
        LOGGING_PRINTLN("Certified nonsmooth approximation quality (display rounded only)")
        LOGGING_PRINTLN(quality.str())
        return 0;
    } catch (const std::exception& error) {
        LOGGING_PRINTLN("benchmark_nonsmooth_model_accuracy: " << error.what())
        return 1;
    }
}
