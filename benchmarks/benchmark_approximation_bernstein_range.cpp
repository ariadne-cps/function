/***************************************************************************
 *            benchmark_approximation_bernstein_range.cpp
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

/** @file benchmark_approximation_bernstein_range.cpp
 *  @brief Compare the certified approximation and Bernstein bounding costs of three bases.
 */

#include <array>
#include <optional>
#include <stdexcept>
#include <string>
#include <vector>

#include "function/polynomial_approximation.hpp"
#include "function/taylor_model.hpp"

#include "ariadne-algebra.hpp"
#include "ariadne-benchmarking.hpp"

namespace {
using namespace Ariadne;
namespace Bench = Ariadne::Benchmarking;

using Bound = FloatDPBounds;
using Power = MultivariatePolynomial<Bound>;
using Taylor = ValidatedBoundsTaylorModelDP;
using Chebyshev = MultivariateChebyshevPolynomial<Bound>;
using Bernstein = MultivariateBernsteinPolynomial<Bound>;

// The Taylor path uses the existing model; the other two use native
// Algebra polynomials plus an independent uniform remainder. No claim
// of completed ChebyshevModel or BernsteinModel implementation is made.
template<class P>
struct Approximation {
    P polynomial;
    FloatDP remainder;
};

//! \brief A complete approximation certificate, including coefficient uncertainty.
template<class P>
Bound accuracy(const Approximation<P>& approximation) {
    Bound width(0, dp);
    if constexpr (Same<P, Bernstein>) {
        // Nonnegative partition of unity in the unit coordinate.
        for (SizeType i = 0u; i <= approximation.polynomial.degree(0u); ++i) {
            const Bound coefficient = approximation.polynomial[MultiIndex{static_cast<DegreeType>(i)}];
            width = Bound(max(width.upper_raw(), coefficient.error().raw()));
        }
    } else {
        // Every monomial or Chebyshev mode has magnitude <= 1 on [-1,1].
        for (const auto& term: approximation.polynomial.expansion()) {
            const Bound coefficient(term.coefficient());
            width += Bound(coefficient.error().raw());
        }
    }
    return Bound(approximation.remainder) + width;
}

//! \brief Use the same outward affine pullback as the existing Taylor range.
Bernstein convert(const Power& centered, const Bound& offset, const Bound& scale) {
    const Power coordinate = Power::coordinate(1u, 0u, Bound(0, dp));
    const Vector<Power> arguments{scale * coordinate + offset};
    return Bernstein::from_monomial(compose(centered, arguments));
}

template<class P>
Bernstein prepare(const Approximation<P>& approximation, bool subbox) {
    const Bound offset(subbox ? -0.5_x : -1.0_x, dp);
    const Bound scale(subbox ? 1u : 2u, dp);
    if constexpr (Same<P, Bernstein>) {
        if (!subbox) {
            return approximation.polynomial;
        }
        // Physical t in [-1/2,1/2] corresponds to u in [1/4,3/4].
        return approximation.polynomial.affine_restrict(
            Vector<Bound>{Bound(0.25_x, dp)}, Vector<Bound>{Bound(0.5_x, dp)});
    } else if constexpr (Same<P, Taylor>) {
        return convert(Power(approximation.polynomial.expansion()), offset, scale);
    } else {
        return convert(approximation.polynomial.to_monomial(), offset, scale);
    }
}

//! \brief Bound a prepared control net by the same binary splitting rule.
Bound partition_range(const Bernstein& polynomial, SizeType depth) {
    const Bound parent = polynomial.range();
    if (depth == 0u || polynomial.degree(0u) == 0u) {
        return parent;
    }
    const auto children = polynomial.subdivide(0u, Bound(0.5_x, dp));
    const Bound left = partition_range(children.first, depth - 1u);
    const Bound right = partition_range(children.second, depth - 1u);
    return refinement(parent, coarsening(left, right));
}

Bound enclose(const Bernstein& polynomial, const FloatDP& remainder, SizeType depth) {
    return partition_range(polynomial, depth) + Bound(-remainder, remainder);
}

//! \brief Cold query: charge conversion and physical restriction if required.
template<class P>
Bound cold_range(const Approximation<P>& approximation, bool subbox, SizeType depth) {
    if constexpr (Same<P, Taylor>) {
        if (!subbox) {
            return cast_singleton(approximation.polynomial.range(BoundingMethod::Bernstein, depth));
        }
        const Box<Interval<FloatDP>> box{Interval<FloatDP>(-0.5_x, 0.5_x, dp)};
        return cast_singleton(approximation.polynomial.range(box, BoundingMethod::Bernstein, depth));
    } else if constexpr (Same<P, Bernstein>) {
        if (!subbox) {
            return enclose(approximation.polynomial, approximation.remainder, depth);
        }
        return enclose(prepare(approximation, true), approximation.remainder, depth);
    } else {
        return enclose(prepare(approximation, subbox), approximation.remainder, depth);
    }
}

SweeperDP sweeper() { return TrivialSweeper<FloatDP>(dp); }

//! \brief Taylor construction through the actual certified model API.
template<class OP>
Approximation<Taylor> taylor_approximation(OP op, const FloatDP& radius, DegreeType degree) {
    const Taylor argument = Taylor::coordinate(1u, 0u, sweeper()) * Bound(radius);
    const Taylor result = validated_taylor_approximation(op, argument, FloatDP(0, dp), degree);
    return {result, result.error().raw()};
}

//! \brief Use the reusable Function interpolation and certificate API.
template<class OP>
Approximation<Chebyshev> chebyshev_approximation(OP op, const FloatDP& radius, DegreeType degree) {
    const auto source = certified_chebyshev_interpolation(op, Bound(-radius, radius), degree);
    return {source.polynomial, source.remainder.raw()};
}

//! \brief Same interpolant stored as a Taylor (monomial) model.
//! \details Storage conversion is charged to construction, not to the query.
template<class OP>
Approximation<Taylor> interpolant_as_taylor(OP op, const FloatDP& radius, DegreeType degree) {
    const auto source = chebyshev_approximation(op, radius, degree);
    const Power monomial = source.polynomial.to_monomial();
    const Taylor model(monomial.expansion(), FloatDPError(source.remainder), sweeper());
    return {model, model.error().raw()};
}

//! \brief Same interpolant stored in native Bernstein form.
template<class OP>
Approximation<Bernstein> interpolant_as_bernstein(OP op, const FloatDP& radius, DegreeType degree) {
    const auto source = chebyshev_approximation(op, radius, degree);
    return {prepare(source, false), source.remainder};
}

//! \brief Classical Bernstein sampling, a separate algorithmic baseline.
//! \details At u=i/n sample f(r*(2u-1)). The binomial expectation has
//! variance <= r^2/n in physical x. Taylor's order-two remainder around
//! each evaluation point yields M2*r^2/n, M2=sup|f''/2|.
//! It is NOT assumed to be the best approximation in Bernstein basis.
template<class OP>
Approximation<Bernstein> sampled_bernstein(OP op, const FloatDP& radius, DegreeType degree) {
    ARIADNE_PRECONDITION(degree != 0u);
    Bernstein polynomial(MultiIndex{degree}, dp);
    for (unsigned i = 0u; i <= static_cast<unsigned>(degree); ++i) {
        const Bound u = Bound(i, dp) / Bound(static_cast<unsigned>(degree), dp);
        polynomial.set_coefficient(MultiIndex{static_cast<DegreeType>(i)}, op(Bound(radius) * (2 * u - 1)));
    }
    const auto derivative_radius = certified_taylor_truncation_error(
        op, Bound(-radius, radius), FloatDP(0, dp), 1u);
    const Bound remainder = Bound(derivative_radius.raw()) / Bound(static_cast<unsigned>(degree), dp);
    return {polynomial, remainder.upper_raw()};
}

template<class P>
struct Selection {
    std::optional<Approximation<P>> selected;
    DegreeType requested_degree = 0u;
    SizeType attempts = 0u;
    FloatDP last_accuracy = FloatDP(0, dp);
};

//! \brief Select the first successful degree in the declared finite grid.
//! \details A fixed-degree control uses no target; unsuccessful searches
//! retain their cost and last certificate, but get no success timings.
template<class P, class Builder, class Degrees>
Selection<P> select(const Builder& build, const Degrees& degrees, const std::optional<FloatDP>& target) {
    Selection<P> result;
    for (const auto degree: degrees) {
        const auto candidate = build(degree);
        const Bound error = accuracy(candidate);
        ++result.attempts;
        result.requested_degree = degree;
        result.last_accuracy = error.upper_raw();
        if (!target || result.last_accuracy <= *target) {
            result.selected.emplace(candidate);
            break;
        }
    }
    return result;
}

struct Reports {
    Bench::Report timing;
    Bench::Table quality;
    Bench::Table totals;
};

template<class Operation>
double measure(const Bench::Runner& runner, Reports& reports,
               const std::string& workload, const std::string& target,
               const std::string& method, const std::string& stage, Operation operation) {
    const auto samples = runner.run(workload + "/" + target + "/" + method + "/" + stage, 7u, [] {}, [&] {
        const auto result = operation();
        Bench::keep_alive(result); }, [] {}, 1.0);
    const auto summary = Bench::summarize(samples);
    reports.timing.add_row({workload, target, method, stage}, summary);
    return summary.median; // Runner reports nanoseconds, independent of display unit.
}

std::string shown(const FloatDP& value) { return Bench::Table::number(value.get_d(), 15u); }
std::string micros(double nanoseconds) { return Bench::Table::number(nanoseconds / 1000.0, 3u); }

template<class OP>
void check_bound(OP op, const FloatDP& radius, bool subbox, const Bound& enclosure) {
    const Bound extent = subbox ? Bound(radius) / 2 : Bound(radius);
    for (const Bound& t: {-extent, -extent / 2, Bound(0, dp), extent / 2, extent}) {
        const Bound reference = op(t);
        if (!consistent(enclosure, reference)) {
            throw std::runtime_error("Disjoint independent scalar diagnostic");
        }
    }
}

template<class P, class OP, class Builder, class Degrees>
void compare(const std::string& workload, OP op, const FloatDP& radius,
             const std::string& target_label, const std::optional<FloatDP>& target,
             const std::string& method, const Builder& build, const Degrees& degrees,
             const Bench::Runner& runner, Reports& reports) {
    const auto chosen = select<P>(build, degrees, target);
    const auto search = measure(runner, reports, workload, target_label, method, "search",
                                [&] { return select<P>(build, degrees, target); });
    if (!chosen.selected) {
        reports.quality.add_row({workload, target_label, method, "miss",
                                 std::to_string(static_cast<unsigned int>(chosen.requested_degree)), "-", "-", std::to_string(chosen.attempts),
                                 "-", shown(chosen.last_accuracy), "-", "-", "-", "-", "-", "-", "-", "-"});
        reports.totals.add_row({workload, target_label, method, micros(search), "-", "-", "-", "-"});
        return;
    }
    const auto& approximation = *chosen.selected;
    const auto degree = chosen.requested_degree;
    const auto build_time = measure(runner, reports, workload, target_label, method, "build/selected",
                                    [&] { return build(degree); });
    // For native Bernstein, the prepared full-box representation already
    // exists. Do not charge a copy as a fictitious conversion.
    std::optional<Bernstein> converted;
    double conversion_time = 0.0;
    if constexpr (!Same<P, Bernstein>) {
        converted.emplace(prepare(approximation, false));
        conversion_time = measure(runner, reports, workload, target_label, method, "prepare/full",
                                  [&] { return prepare(approximation, false); });
    }
    const Bernstein& prepared = [&]() -> const Bernstein& {
        if constexpr (Same<P, Bernstein>) {
            return approximation.polynomial;
        } else {
            return *converted;
        }
    }();
    const Approximation<Bernstein> prepared_approximation{prepared, approximation.remainder};
    const Bound converted_accuracy = accuracy(prepared_approximation);
    const Bound full0 = cold_range(approximation, false, 0u);
    const Bound full2 = cold_range(approximation, false, 2u);
    const Bound sub2 = cold_range(approximation, true, 2u);
    const Bound prepared0 = enclose(prepared, approximation.remainder, 0u);
    const Bound prepared2 = enclose(prepared, approximation.remainder, 2u);
    if (!refines(full2, full0) || !refines(prepared2, prepared0) || !consistent(full0, prepared0) || !consistent(full2, prepared2)) {
        throw std::runtime_error("Inconsistent cold/prepared Bernstein enclosure");
    }
    check_bound(op, radius, false, full0);
    check_bound(op, radius, false, full2);
    check_bound(op, radius, true, sub2);
    measure(runner, reports, workload, target_label, method, "cold/full/0",
            [&] { return cold_range(approximation, false, 0u); });
    const auto cold = measure(runner, reports, workload, target_label, method, "cold/full/2",
                              [&] { return cold_range(approximation, false, 2u); });
    measure(runner, reports, workload, target_label, method, "cold/subbox/2",
            [&] { return cold_range(approximation, true, 2u); });
    measure(runner, reports, workload, target_label, method, "prepared/full/0",
            [&] { return enclose(prepared, approximation.remainder, 0u); });
    const auto cached = measure(runner, reports, workload, target_label, method, "prepared/full/2",
                                [&] { return enclose(prepared, approximation.remainder, 2u); });
    const std::string status = !target ? "fixed" : converted_accuracy.upper_raw() <= *target ? "hit"
                                                                                             : "native-only";
    reports.quality.add_row({workload, target_label, method, status,
                             std::to_string(static_cast<unsigned int>(degree)), std::to_string(static_cast<unsigned int>(approximation.polynomial.degree())),
                             std::to_string(approximation.polynomial.number_of_terms()), std::to_string(chosen.attempts),
                             shown(approximation.remainder), shown(chosen.last_accuracy), shown(converted_accuracy.upper_raw()),
                             std::to_string(prepared.number_of_terms()),
                             shown(full0.lower_raw()), shown(full0.upper_raw()),
                             shown(full2.lower_raw()), shown(full2.upper_raw()),
                             shown(sub2.lower_raw()), shown(sub2.upper_raw())});
    // Derived cost projections, NOT independently timed end-to-end runs.
    // Search includes all attempted degrees and the successful construction.
    reports.totals.add_row({workload, target_label, method, micros(search), micros(build_time + cold),
                            micros(search + cold), micros(search + 16.0 * cold),
                            micros(search + conversion_time + 16.0 * cached)});
}

template<class OP>
void workload(const std::string& name, OP op, const FloatDP& radius, const Bench::Runner& runner, Reports& reports) {
    const std::array<DegreeType, 8u> spectral{2u, 4u, 6u, 8u, 12u, 16u, 24u, 32u};
    const std::array<DegreeType, 7u> sampled{2u, 4u, 8u, 16u, 32u, 64u, 128u};
    const std::array<DegreeType, 1u> fixed{8u};
    const auto t = [&](DegreeType n) { return taylor_approximation(op, radius, n); };
    const auto c = [&](DegreeType n) { return chebyshev_approximation(op, radius, n); };
    const auto cm = [&](DegreeType n) { return interpolant_as_taylor(op, radius, n); };
    const auto cb = [&](DegreeType n) { return interpolant_as_bernstein(op, radius, n); };
    const auto b = [&](DegreeType n) { return sampled_bernstein(op, radius, n); };
    for (const unsigned bits: {4u, 8u, 12u}) {
        const std::string label = "2^-" + std::to_string(bits);
        const FloatDP target = pow(Bound(0.5_x, dp), Nat(bits)).upper_raw();
        compare<Taylor>(name, op, radius, label, target, "Taylor/monomial", t, spectral, runner, reports);
        compare<Chebyshev>(name, op, radius, label, target, "interpolant/Chebyshev", c, spectral, runner, reports);
        compare<Taylor>(name, op, radius, label, target, "interpolant/monomial", cm, spectral, runner, reports);
        compare<Bernstein>(name, op, radius, label, target, "interpolant/Bernstein", cb, spectral, runner, reports);
        compare<Bernstein>(name, op, radius, label, target, "sampled/Bernstein", b, sampled, runner, reports);
    }
    compare<Chebyshev>(name, op, radius, "fixed-d8", std::nullopt, "interpolant/Chebyshev", c, fixed, runner, reports);
    compare<Taylor>(name, op, radius, "fixed-d8", std::nullopt, "interpolant/monomial", cm, fixed, runner, reports);
    compare<Bernstein>(name, op, radius, "fixed-d8", std::nullopt, "interpolant/Bernstein", cb, fixed, runner, reports);
}

//! \brief Compare actual multivariate Taylor models, not standalone Algebra polynomials.
//! \details Both methods use the same coupled input, nonzero uniform error,
//! certificate depth and sweep grade. The input construction is untimed.
void coupled_workload(SizeType dimension, const Bench::Runner& runner, Reports& reports, Bench::Table& quality) {
    const std::string name = "coupled/tanh-softplus/d" + std::to_string(dimension);
    const Bound uncertainty(-0.03125_x, 0.03125_x, dp);
    for (const DegreeType grade: {DegreeType(2u), DegreeType(4u), DegreeType(6u), DegreeType(8u)}) {
        const SweeperDP graded = GradedSweeper<FloatDP>(dp, grade);
        Taylor argument = Taylor::coordinate(dimension, 0u, graded) * Bound(0, dp);
        for (SizeType i = 0u; i != dimension; i += 2u) {
            const Taylor x = Taylor::coordinate(dimension, i, graded);
            const Taylor y = Taylor::coordinate(dimension, i + 1u, graded);
            argument += (x + y) / 8 + (x * y) / 8;
        }
        const Bound input_error = Bound(argument.error().raw()) + Bound(0.03125_x, dp);
        argument.set_error(FloatDPError(input_error.upper_raw()));
        const std::string grade_label = "grade-" + std::to_string(static_cast<unsigned int>(grade));
        for (const auto method: {ApproximationMethod::Taylor, ApproximationMethod::Chebyshev}) {
            const std::string label = method == ApproximationMethod::Taylor ? "Taylor/model" : "Chebyshev/model";
            const auto inner = approximate(Tanh{}, argument, method, grade, 4u);
            const auto result = approximate(Softplus{}, inner, method, grade, 4u);
            const Bound native(cast_singleton(result.range()));
            const Bound bernstein(cast_singleton(result.range(BoundingMethod::Bernstein, 2u)));
            // Independent interval references at deterministic coupled points.
            // These are necessary containment diagnostics, not a proof over the box.
            for (const Bound& t: {Bound(-1, dp), Bound(-0.5_x, dp), Bound(0, dp), Bound(0.5_x, dp), Bound(1, dp)}) {
                for (const bool alternating: {false, true}) {
                    Vector<Bound> point(dimension, t);
                    Bound scalar(0, dp);
                    for (SizeType i = 0u; i != dimension; i += 2u) {
                        if (alternating) {
                            point[i + 1u] = -t;
                        }
                        scalar += (point[i] + point[i + 1u]) / 8 + (point[i] * point[i + 1u]) / 8;
                    }
                    const Bound reference = softplus(tanh(scalar + uncertainty));
                    const auto value = evaluate(result, point);
                    if (!refines(reference, value) || !refines(reference, native) || !refines(reference, bernstein)) {
                        throw std::runtime_error("Coupled model containment diagnostic failed: " + name + "/" + grade_label + "/" + label);
                    }
                }
            }
            measure(runner, reports, name, grade_label, label, "compose/tanh+softplus", [&] {
                const auto intermediate = approximate(Tanh{}, argument, method, grade, 4u);
                return approximate(Softplus{}, intermediate, method, grade, 4u); });
            measure(runner, reports, name, grade_label, label, "native/full", [&] { return result.range(); });
            measure(runner, reports, name, grade_label, label, "Bernstein/full/2",
                    [&] { return result.range(BoundingMethod::Bernstein, 2u); });
            const Bound native_width = Bound(native.upper_raw()) - Bound(native.lower_raw());
            const Bound bernstein_width = Bound(bernstein.upper_raw()) - Bound(bernstein.lower_raw());
            quality.add_row({name, grade_label, label,
                             std::to_string(static_cast<unsigned int>(result.degree())),
                             std::to_string(result.number_of_terms()), shown(argument.error().raw()),
                             shown(inner.error().raw()), shown(result.error().raw()),
                             shown(native_width.upper_raw()), shown(bernstein_width.upper_raw())});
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
        // Upper bound on timing rows; misses intentionally omit later stages.
        const Bench::Runner runner(command_line, 624u);
        auto style = Bench::TableOptions::ruled();
        style.group_columns = {0u, 1u};
        Reports reports{
            Bench::Report("Certified approximation and Bernstein range", command_line.summary_fields()),
            Bench::Table({{"Workload"}, {"Target"}, {"Method"}, {"Status"}, {"Requested"}, {"Degree"}, {"Terms"}, {"Attempts"}, {"Remainder"}, {"Native error"}, {"Prepared error"}, {"Control terms"}, {"Full0 lower"}, {"Full0 upper"}, {"Full2 lower"}, {"Full2 upper"}, {"Sub2 lower"}, {"Sub2 upper"}}, style),
            Bench::Table({{"Workload"}, {"Target"}, {"Method"}, {"Search us"}, {"Build+Q1 us"}, {"Search+Q1 us"}, {"Search+Q16 cold us"}, {"Search+Q16 cached us"}}, style)};
        reports.timing.set_dimension_columns({{"Workload"}, {"Target"}, {"Method"}, {"Stage"}});
        reports.timing.set_table_options(style);
        reports.timing.set_time_unit(Bench::ReportTimeUnit::Microseconds);
        reports.timing.set_parameter_header("DP Bounds | 7 samples | 1, 2 and 4 variables | separate approximation and range");
        workload("tanh/r=0.5", Tanh{}, FloatDP(0.5_x, dp), runner, reports);
        workload("tanh/r=1", Tanh{}, FloatDP(1, dp), runner, reports);
        workload("exp/r=1", Exp{}, FloatDP(1, dp), runner, reports);
        workload("cos/r=2", Cos{}, FloatDP(2, dp), runner, reports);
        Bench::Table coupled_quality({{"Workload"}, {"Grade"}, {"Method"}, {"Degree"}, {"Terms"}, {"Input error"}, {"Inner error"}, {"Final error"}, {"Native width"}, {"Bernstein width"}}, style);
        coupled_workload(2u, runner, reports, coupled_quality);
        coupled_workload(4u, runner, reports, coupled_quality);
        reports.timing.print();
        LOGGING_PRINTLN("Coupled multivariate models: certified uniform remainders and range widths")
        LOGGING_PRINTLN(coupled_quality.str())
        LOGGING_PRINTLN("Certified approximation budgets and Bernstein enclosures (display rounded only)")
        LOGGING_PRINTLN(reports.quality.str())
        LOGGING_PRINTLN("Derived projections from median stage times; not independent end-to-end measurements")
        LOGGING_PRINTLN(reports.totals.str())
        return 0;
    } catch (const std::exception& error) {
        LOGGING_PRINTLN("benchmark_approximation_bernstein_range: " << error.what())
        return 1;
    }
}
