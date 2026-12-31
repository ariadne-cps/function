/***************************************************************************
 *            benchmark_polynomial_regime_bounding.cpp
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

/** @file benchmark_polynomial_regime_bounding.cpp
 *  @brief Compare storage and bounding on exactly polynomial workloads.
 *  @details Motivated by Dang and Salinas, "Image Computation for Polynomial
 *  Dynamical Systems Using the Bernstein Expansion", CAV 2009, pp. 219-232,
 *  DOI 10.1007/978-3-642-02658-4_19; Dreossi, Dang and Piazza, "Parallelotope
 *  Bundles for Polynomial Reachability", HSCC 2016, pp. 297-306, DOI
 *  10.1145/2883817.2883838, and "Reachability Computation for Polynomial
 *  Dynamical Systems", Formal Methods in System Design 50(1), 2017, pp. 1-38,
 *  DOI 10.1007/s10703-016-0266-3; and Ben Sassi, Sankaranarayanan, Chen and
 *  Abraham, "Linear Relaxations of Polynomial Positivity for Polynomial
 *  Lyapunov Function Synthesis", IMA Journal of Mathematical Control and
 *  Information 33(3), 2016, pp. 723-756, DOI 10.1093/imamci/dnv003
 *  (preprint arXiv:1407.2952). This is a Function-level range experiment,
 *  not an implementation of their reachability or LP algorithms.
 */

#include "function/bernstein_model.hpp"
#include "native_model_benchmark.hpp"

namespace {
using namespace Ariadne;
using namespace Ariadne::NativeModelBenchmarkDetail;
namespace Bench = Ariadne::Benchmarking;

struct RangePolicy {
    const char* name;
    BoundingMethod method;
    SizeType depth;
};

//! \brief Compare exact mathematical inputs, not sampled approximants.
template<class M, class Build>
void workload(const std::string& name, const std::string& backend,
              const BoxDomainType& domain, const Bounds<typename M::RawFloatType>& oracle,
              Build build, const Bench::Runner& runner, Bench::Report& timings, Bench::Table& quality) {
    using F = typename M::RawFloatType;
    using B = Bounds<F>;
    using S = ScaledFunctionPatch<M>;
    const auto pr = oracle.precision();
    const S model = build();
    if (!(model.domain() == domain) || model.precision() != pr || model.error().raw() != F(0u, pr)) {
        throw std::runtime_error("Exact polynomial construction changed domain, precision or remainder: " + name + "/" + backend);
    }
    const auto accuracy = midpoint_accuracy(model).upper_raw();
    const auto terms = stored_term_count(model);
    measure(runner, timings, name, backend, "Exact", "-", "construct", build);
    const RangePolicy policies[] = {
        {     "Taylor",    BoundingMethod::Taylor, 0u},
        {  "Chebyshev", BoundingMethod::Chebyshev, 0u},
        {"Bernstein/0", BoundingMethod::Bernstein, 0u},
        {"Bernstein/1", BoundingMethod::Bernstein, 1u},
        {"Bernstein/2", BoundingMethod::Bernstein, 2u},
        {"Bernstein/4", BoundingMethod::Bernstein, 4u}
    };
    for (const auto& policy: policies) {
        const auto bound = [&] { return B(cast_singleton(model.range(policy.method, policy.depth))); };
        const B range = bound();
        if (range.lower_raw() > oracle.lower_raw() || range.upper_raw() < oracle.upper_raw()) {
            throw std::runtime_error("Range excludes an analytically attained extremum: " +
                                     name + "/" + backend + "/" + policy.name);
        }
        const B width = B(range.upper_raw()) - B(range.lower_raw());
        const B oracle_width = B(oracle.upper_raw()) - B(oracle.lower_raw());
        const B excess = width - oracle_width;
        const std::string sign = range.lower_raw() > 0 ? "positive" : range.lower_raw() >= 0 ? "nonnegative"
                                                                                             : "not-proved";
        measure(runner, timings, name, backend, "Exact", "-", policy.name, bound);
        quality.add_row({name, backend, policy.name,
                         std::to_string(static_cast<unsigned int>(model.degree())), std::to_string(terms),
                         shown(model.error().raw()), shown(accuracy),
                         shown(range.lower_raw()), shown(range.upper_raw()), shown(width.upper_raw()),
                         shown(oracle.lower_raw()), shown(oracle.upper_raw()), shown(excess.upper_raw()), sign});
    }
}

template<class M>
void campaign(const std::string& backend, typename M::PrecisionType pr,
              const Bench::Runner& runner, Bench::Report& timings, Bench::Table& quality) {
    using F = typename M::RawFloatType;
    using B = Bounds<F>;
    using S = ScaledFunctionPatch<M>;
    const Sweeper<F> full = TrivialSweeper<F>(pr);

    // Multiaffine functions attain extrema at vertices. Increasing the
    // dimension with sparse pair interactions exposes dense storage cost.
    for (const SizeType dimension: {SizeType(2u), SizeType(4u), SizeType(8u)}) {
        const BoxDomainType domain(dimension, IntervalDomainType(0, 1));
        workload<M>("multiaffine/d" + std::to_string(dimension), backend, domain, B(0u, dimension / 2u, pr), [&] {
                S result = S::zero(domain, full);
                for (SizeType i = 0u; i != dimension; i += 2u) {
                    const S x = S::coordinate(domain, i, full);
                    const S y = S::coordinate(domain, i + 1u, full);
                    result = result + x + y - x*y*B(2u, pr);
                }
                return result; }, runner, timings, quality);
    }
    // Logistic map r=4 on [0,1]; its maximum is attained at x=1/2.
    const BoxDomainType unit{
        {0, 1}
    };
    workload<M>("logistic/d1", backend, unit, B(0u, 1u, pr), [&] {
            const S x = S::coordinate(unit, 0u, full);
            return x*(B(1u, pr) - x)*B(4u, pr); }, runner, timings, quality);

    // First component of a dyadic Hénon-map variant, a=3/2.
    const BoxDomainType henon{
        {     -1,      1},
        {-0.25_x, 0.25_x}
    };
    workload<M>("henon/d2", backend, henon, B(-0.75_x, 1.25_x, pr), [&] {
            const S x = S::coordinate(henon, 0u, full);
            const S y = S::coordinate(henon, 1u, full);
            return y + B(1u, pr) - sqr(x)*B(1.5_x, pr); }, runner, timings, quality);

    // SIR incidence on an independent box; no simplex constraint assumed.
    const BoxDomainType positive{
        {0, 1},
        {0, 1}
    };
    workload<M>("sir-incidence/d2", backend, positive, B(0u, 1u, pr), [&] {
            const S s = S::coordinate(positive, 0u, full);
            const S i = S::coordinate(positive, 1u, full);
            return s*i; }, runner, timings, quality);

    // Strict positivity with an interior minimum and a nontrivial
    // dependency. This is a sign-certificate proxy, not a Lyapunov proof.
    const BoxDomainType symmetric{
        {-1, 1}
    };
    workload<M>("positive-quartic/d1", backend, symmetric, B(0.125_x, 0.6875_x, pr), [&] {
            const S x = S::coordinate(symmetric, 0u, full);
            return sqr(sqr(x) - B(0.25_x, pr)) + B(0.125_x, pr); }, runner, timings, quality);
}
} // namespace

int main(int argc, const char* argv[]) {
    try {
        Bench::CommandLine command_line;
        if (!command_line.acquire(argc, argv)) {
            return 0;
        }
        Ariadne::Logger::instance().configuration().set_handles_multiline_output(false);
        // 9 backends * 7 workloads * (1 construction + 6 bounding queries).
        const Bench::Runner runner(command_line, 441u);
        auto style = Bench::TableOptions::ruled();
        style.group_columns = {0u, 1u};
        Bench::Report timings("Exact polynomial storage and certified bounding", command_line.summary_fields());
        timings.set_dimension_columns({{"Workload"}, {"Storage"}, {"Approximation"}, {"Budget"}, {"Stage"}});
        timings.set_table_options(style);
        timings.set_time_unit(Bench::ReportTimeUnit::Microseconds);
        timings.set_parameter_header("Bounds DP53/MP53/MP128 | exact polynomial arithmetic | no sweeping | 7 samples");
        Bench::Table quality({{"Workload"}, {"Storage"}, {"Bounding"}, {"Degree"}, {"Terms/controls"}, {"Remainder"}, {"Midpoint error"}, {"Lower"}, {"Upper"}, {"Width"}, {"Exact lower"}, {"Exact upper"}, {"Excess width"}, {"Sign certificate"}}, style);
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
        LOGGING_PRINTLN("Certified polynomial bounds and attained analytic extrema (display rounded only)")
        LOGGING_PRINTLN(quality.str())
        return 0;
    } catch (const std::exception& error) {
        LOGGING_PRINTLN("benchmark_polynomial_regime_bounding: " << error.what())
        return 1;
    }
}
