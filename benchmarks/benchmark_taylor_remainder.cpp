/***************************************************************************
 *            benchmark_taylor_remainder.cpp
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

/** @file benchmark_taylor_remainder.cpp
 *  @brief Compare native interval and symbolic Taylor composition.
 */

#include <stdexcept>
#include <string>
#include <type_traits>

#include "function/taylor_function.hpp"
#include "function/taylor_remainder_policy.hpp"

#include "ariadne-benchmarking.hpp"

namespace {
using namespace Ariadne;
namespace Bench = Ariadne::Benchmarking;

constexpr unsigned steps = 64u;
constexpr unsigned repetitions = 7u;

//! \brief Upper support bound of the conventional independent error box.
//! \details The directions used here have coefficients in {-1,0,1}.
template<class Raw>
FloatUpperBound<typename Raw::PrecisionType>
    remainder_support(const ValidatedVectorMultivariateTaylorFunctionModel<Raw>& f,
                      const Vector<Raw>& direction) {
    using X = FloatBounds<typename Raw::PrecisionType>;
    X result(0u, f.precision());
    for (SizeType i = 0u; i != f.result_size(); ++i) {
        result += abs(X(direction[i])) * X(f.model(i).error().raw());
    }
    return FloatUpperBound<typename Raw::PrecisionType>(result.upper_raw());
}

//! \brief Upper support bound retaining the correlated generator representation.
template<class Raw>
FloatUpperBound<typename Raw::PrecisionType>
    remainder_support(const TaylorRemainderDetail::SymbolicTaylorFunction<Raw>& f,
                      const Vector<Raw>& direction) {
    return f.symbolic_remainder().support(direction);
}

//! \brief Time identical composition loops, selected statically by State.
//! \details The initial state and both outer patches are built before
//! timing. Reset each sample outside the timed region. The interval
//! instantiation calls the original compose without policy dispatch.
template<class Raw, class State>
void measure_case(const char* precision_label, const char* workload, const std::string& policy_label,
                  const State& initial,
                  const ValidatedVectorMultivariateTaylorFunctionModel<Raw>& left,
                  const ValidatedVectorMultivariateTaylorFunctionModel<Raw>& right,
                  const Bench::Runner& runner, Bench::Report& timings, Bench::Table& quality) {
    using PR = typename Raw::PrecisionType;
    using X = FloatBounds<PR>;
    const PR precision = initial.precision();
    const std::string name = std::string(precision_label) + "/" + workload + "/" + policy_label;
    State current(initial);
    const auto samples = runner.run(name, repetitions, [&] { current = initial; }, [&] {
        for (unsigned k = 0u; k != steps; ++k) {
            current = compose(k % 2u == 0u ? left : right, current);
        }
        Bench::keep_alive(current); }, [&] {
        if (current.result_size() != initial.result_size() || current.argument_size() != initial.argument_size()) {
            throw std::runtime_error("Taylor composition changed dimension: " + name);
        }
        if constexpr (!std::is_same_v<State, ValidatedVectorMultivariateTaylorFunctionModel<Raw>>) {
            if (current.symbolic_remainder().number_of_generators() > current.remainder_policy().max_generators) {
                throw std::runtime_error("generator budget exceeded: " + name);
            }
        } }, static_cast<double>(steps));
    timings.add_row({precision_label, workload, policy_label}, Bench::summarize(samples));

    // Quality reporting is deliberately outside the timed loop.
    Vector<Raw> axis_x(2u, Raw(0u, precision));
    axis_x[0u] = Raw(1u, precision);
    Vector<Raw> axis_y(2u, Raw(0u, precision));
    axis_y[1u] = Raw(1u, precision);
    const Vector<Raw> diagonal(2u, Raw(1u, precision));
    Vector<Raw> antidiagonal(diagonal);
    antidiagonal[1u] = Raw(-1, precision);
    const auto values = current(Vector<X>(2u, X(0u, precision)));
    const X x_width = X(values[0u].upper_raw()) - X(values[0u].lower_raw());
    const X y_width = X(values[1u].upper_raw()) - X(values[1u].lower_raw());
    std::string generators = "-";
    if constexpr (!std::is_same_v<State, ValidatedVectorMultivariateTaylorFunctionModel<Raw>>) {
        generators = std::to_string(current.symbolic_remainder().number_of_generators());
    }
    quality.add_row({precision_label, workload, policy_label, generators,
                     Bench::Table::number(remainder_support(current, axis_x).raw().get_d(), 9u),
                     Bench::Table::number(remainder_support(current, axis_y).raw().get_d(), 9u),
                     Bench::Table::number(remainder_support(current, diagonal).raw().get_d(), 9u),
                     Bench::Table::number(remainder_support(current, antidiagonal).raw().get_d(), 9u),
                     Bench::Table::number(x_width.upper_raw().get_d(), 9u),
                     Bench::Table::number(y_width.upper_raw().get_d(), 9u)});
}

//! \brief Build generic stable affine and quadratic maps and compare policies.
//! \details Both maps in a pair have distinct, noncommuting linear parts.
//! With degree-four sweeping, the nonlinear workload exercises actual
//! polynomial composition and truncation without unbounded degree growth.
//! Both cases start from the same uncertain polynomial state. Each local
//! map carries identical independent scalar errors in every policy.
template<class PR>
void measure(const char* label, PR precision, const Bench::Runner& runner,
             Bench::Report& timings, Bench::Table& quality) {
    using Raw = Float<PR>;
    using X = FloatBounds<PR>;
    using P = ValidatedVectorMultivariateTaylorFunctionModel<Raw>;
    using E = typename P::ErrorType;
    const X one(1u, precision);
    const X half = one / X(2u, precision);
    const X eighth = one / X(8u, precision);
    const X local_radius = one / X(64u, precision);
    const Sweeper<Raw> sweeper = GradedSweeper<Raw>(precision, 4u);
    const BoxDomainType domain{
        {-1, 1},
        {-1, 1}
    };
    const P coordinates = P::identity(domain, sweeper);
    const auto x = coordinates[0u];
    const auto y = coordinates[1u];
    const X three_eighths = X(3u, precision) * eighth;
    P initial({eighth * x, eighth * y});
    initial.model(0u).set_error(initial.model(0u).error() + E(local_radius.upper_raw()));
    initial.model(1u).set_error(initial.model(1u).error() + E(local_radius.upper_raw()));
    for (const bool nonlinear: {false, true}) {
        const char* workload = nonlinear ? "quadratic" : "affine";
        const X coefficient = nonlinear ? local_radius : X(0u, precision);
        P left({half * x - three_eighths * y + coefficient * sqr(x),
                eighth * x + half * y + coefficient * x * y});
        P right({half * x + eighth * y + coefficient * x * y,
                 -three_eighths * x + half * y + coefficient * sqr(y)});
        for (SizeType i = 0u; i != 2u; ++i) {
            left.model(i).set_error(left.model(i).error() + E(local_radius.upper_raw()));
            right.model(i).set_error(right.model(i).error() + E(local_radius.upper_raw()));
        }
        measure_case(label, workload, "interval", initial, left, right, runner, timings, quality);
        static_assert(std::is_same_v<P, ValidatedVectorTaylorFunction<Raw>>);
        for (const SizeType budget: {SizeType(0u), SizeType(8u), SizeType(32u), SizeType(6u * steps + 2u)}) {
            const auto symbolic = make_taylor_function_with_remainder(initial, SymbolicRemainderPolicy(budget));
            measure_case(label, workload, "symbolic/" + std::to_string(budget), symbolic,
                         left, right, runner, timings, quality);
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
        const Bench::Runner runner(command_line, 10u);
        auto style = Bench::TableOptions::ruled();
        style.group_columns = {0u, 1u};
        Bench::Report timings("Taylor composition: time per step", command_line.summary_fields());
        timings.set_dimension_columns({{"Precision"}, {"Workload"}, {"Policy"}});
        timings.set_table_options(style);
        timings.set_time_unit(Bench::ReportTimeUnit::Microseconds);
        timings.set_parameter_header("64 steps per sample | 7 samples | degree 4 | alternating maps");
        Bench::Table quality({
                                 {"Precision"},
                                 {"Workload"},
                                 {"Policy"},
                                 {"Generators", 0u, Bench::TableAlignment::Right},
                                 {"h(1,0)", 0u, Bench::TableAlignment::Right},
                                 {"h(0,1)", 0u, Bench::TableAlignment::Right},
                                 {"h(1,1)", 0u, Bench::TableAlignment::Right},
                                 {"h(1,-1)", 0u, Bench::TableAlignment::Right},
                                 {"width x", 0u, Bench::TableAlignment::Right},
                                 {"width y", 0u, Bench::TableAlignment::Right}
        },
                             style);
        measure("DP", dp, runner, timings, quality);
        measure("MP80", MultiplePrecision(80u), runner, timings, quality);
        timings.print();
        LOGGING_PRINTLN("Final remainder supports and widths at the domain centre (approximate display)")
        LOGGING_PRINTLN(quality.str())
        return 0;
    } catch (const std::exception& error) {
        LOGGING_PRINTLN("benchmark_taylor_remainder: " << error.what())
        return 1;
    }
}
