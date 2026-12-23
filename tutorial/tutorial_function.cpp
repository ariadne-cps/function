/***************************************************************************
 *            tutorial_function.cpp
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
 *  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the
 *  GNU General Public License for more details.
 *
 *  You should have received a copy of the GNU General Public License
 *  along with Ariadne Function. If not, see <https://www.gnu.org/licenses/>.
 */

#include <iostream>
#include <stdexcept>

#include "algebra/sweeper.hpp"
#include "algebra/vector.hpp"
#include "function/function.hpp"
#include "function/taylor_function.hpp"
#include "function/taylor_model.hpp"
#include "numeric/numeric.hpp"

#include "ariadne-function.hpp"

using namespace Ariadne;

template<class T>
void show(const char* label, const T& value) {
    std::cout << label << ": " << value << "\n";
}

// Check independently derived endpoints even in a Release tutorial build.
template<class R>
void show_bernstein(const char* label, const R& enclosure, const R& expected) {
    show(label, enclosure);
    if (!same(enclosure, expected)) {
        throw std::runtime_error(label);
    }
}

void tutorial_bernstein_ranges(DoublePrecision precision, const SweeperDP& sweeper) {
    std::cout << "\n=== Certified Bernstein ranges ===\n";
    using Model = ValidatedTaylorModelDP;
    using Scalar = ValidatedScalarMultivariateTaylorFunctionModelDP;
    using VectorModel = ValidatedVectorMultivariateTaylorFunctionModelDP;
    using R = FloatDPUpperInterval;
    const auto t0 = Model::coordinate(2u, 0u, sweeper);
    const auto t1 = Model::coordinate(2u, 1u, sweeper);
    auto normalized = t0 * t0 + t1 * t1;
    const auto remainder = FloatDPError(FloatDP(0.125_x, precision));
    normalized.set_error(remainder);
    const BoxDomainType normalized_subbox{
        {-0.5_x, 0.5_x},
        {-0.5_x, 0.5_x}
    };

    // The true polynomial range is [0,2]; the uniform error is 1/8.
    // The control hull without subdivision is a valid but coarser enclosure.
    show("normalized.range()", normalized.range());
    show_bernstein("normalized.range(BoundingMethod::Native)", normalized.range(BoundingMethod::Native), normalized.range());
    show_bernstein("normalized.range(BoundingMethod::Combined, 2)", normalized.range(BoundingMethod::Combined, 2u), R(-0.125_x, 2.125_x, precision));
    show_bernstein("normalized.range(subbox, BoundingMethod::Combined, 2)", normalized.range(normalized_subbox, BoundingMethod::Combined, 2u), R(-0.125_x, 0.625_x, precision));
    show_bernstein("normalized.range(BoundingMethod::Bernstein)", normalized.range(BoundingMethod::Bernstein), R(-2.125_x, 2.125_x, precision));
    show_bernstein("normalized.range(BoundingMethod::Bernstein, 1)", normalized.range(BoundingMethod::Bernstein, 1u), R(-1.125_x, 2.125_x, precision));
    show_bernstein("normalized.range(BoundingMethod::Bernstein, 2)", normalized.range(BoundingMethod::Bernstein, 2u), R(-0.125_x, 2.125_x, precision));
    show_bernstein("normalized.range(subbox, BoundingMethod::Bernstein)", normalized.range(normalized_subbox, BoundingMethod::Bernstein), R(-0.625_x, 0.625_x, precision));
    show_bernstein("normalized.range(subbox, BoundingMethod::Bernstein, 2)", normalized.range(normalized_subbox, BoundingMethod::Bernstein, 2u), R(-0.125_x, 0.625_x, precision));

    // Physical coordinates are x0=4+2*t0 and x1=-2+t1.
    // The subbox maps to [-1/2,1/2]^2 without restricting the model.
    const BoxDomainType physical_domain{
        { 2,  6},
        {-3, -1}
    };
    const BoxDomainType physical_subbox{
        {     3,      5},
        {-2.5_x, -1.5_x}
    };
    const Scalar first(physical_domain, normalized);
    auto second_model = t1 * t1;
    second_model.set_error(FloatDPError(FloatDP(0.25_x, precision)));
    const Scalar second(physical_domain, second_model);
    const VectorModel vector = join(first, second);
    show_bernstein("scalar.range(BoundingMethod::Bernstein)", first.range(BoundingMethod::Bernstein), R(-2.125_x, 2.125_x, precision));
    show_bernstein("scalar.range(BoundingMethod::Bernstein, 2)", first.range(BoundingMethod::Bernstein, 2u), R(-0.125_x, 2.125_x, precision));
    show_bernstein("scalar.range(subbox, BoundingMethod::Bernstein)", first.range(physical_subbox, BoundingMethod::Bernstein), R(-0.625_x, 0.625_x, precision));
    show_bernstein("scalar.range(subbox, BoundingMethod::Bernstein, 2)", first.range(physical_subbox, BoundingMethod::Bernstein, 2u), R(-0.125_x, 0.625_x, precision));
    // Vector bounds are componentwise, with independent uniform errors.
    const auto vector_unsplit = vector.range(physical_subbox, BoundingMethod::Bernstein);
    const auto vector_split = vector.range(physical_subbox, BoundingMethod::Bernstein, 2u);
    show_bernstein("vector.range(subbox, BoundingMethod::Bernstein)[0]", vector_unsplit[0u], R(-0.625_x, 0.625_x, precision));
    show_bernstein("vector.range(subbox, BoundingMethod::Bernstein)[1]", vector_unsplit[1u], R(-0.5_x, 0.5_x, precision));
    show_bernstein("vector.range(subbox, BoundingMethod::Bernstein, 2)[0]", vector_split[0u], R(-0.125_x, 0.625_x, precision));
    show_bernstein("vector.range(subbox, BoundingMethod::Bernstein, 2)[1]", vector_split[1u], R(-0.25_x, 0.5_x, precision));

    // Multiple precision: construct a physical quadratic with the existing
    // MP vector bridge (the C++ version uses the same trivial sweeper).
    const MultiplePrecision mp_precision(128_bits);
    const auto x0 = EffectiveScalarMultivariateFunction::coordinate(2u, 0u) - 4;
    const auto x1 = EffectiveScalarMultivariateFunction::coordinate(2u, 1u) + 2;
    const auto function = EffectiveVectorMultivariateFunction({x0 * x0 + x1 * x1, x1 * x1});
    const ValidatedVectorMultivariateTaylorFunctionModelMP mp_model(physical_domain, function, TrivialSweeper<FloatMP>(mp_precision));
    const auto mp_unsplit = mp_model.range(physical_subbox, BoundingMethod::Bernstein);
    const auto mp_split = mp_model.range(physical_subbox, BoundingMethod::Bernstein, 2u);
    using MPRange = FloatMPUpperInterval;
    show_bernstein("mp_vector.range(subbox, BoundingMethod::Bernstein)[0]", mp_unsplit[0u], MPRange(-1.25_x, 1.25_x, mp_precision));
    show_bernstein("mp_vector.range(subbox, BoundingMethod::Bernstein)[1]", mp_unsplit[1u], MPRange(-0.25_x, 0.25_x, mp_precision));
    show_bernstein("mp_vector.range(subbox, BoundingMethod::Bernstein, 2)[0]", mp_split[0u], MPRange(0, 1.25_x, mp_precision));
    show_bernstein("mp_vector.range(subbox, BoundingMethod::Bernstein, 2)[1]", mp_split[1u], MPRange(0, 0.25_x, mp_precision));
}

void tutorial_certified_approximation(DoublePrecision precision, const SweeperDP& sweeper) {
    std::cout << "\n=== Certified approximation methods ===\n";
    using Model = ValidatedTaylorModelDP;
    using Bound = FloatDPBounds;
    const auto unit = Model::coordinate(1u, 0u, sweeper);
    auto argument = Model::constant(1u, Bound(0.25_x, precision), sweeper) + unit * Model::constant(1u, Bound(0.5_x, precision), sweeper);
    argument.set_error(FloatDPError(FloatDP(0.125_x, precision)));
    const Vector<Bound> point{Bound(0, precision)};
    const Bound input_bounds(0.125_x, 0.375_x, precision);
    const auto demonstrate = [&]<class OP>(const char* name, OP op) {
        std::cout << name << ":\n";
        const Bound expected = op(input_bounds);
        const auto taylor = approximate(op, argument, ApproximationMethod::Taylor, 4u, 2u);
        const auto chebyshev = approximate(op, argument, ApproximationMethod::Chebyshev, 4u, 2u);
        show("Taylor approximation", taylor);
        show("Chebyshev approximation in Taylor representation", chebyshev);
        const Bound taylor_value(evaluate(taylor, point));
        const Bound chebyshev_value(evaluate(chebyshev, point));
        if (!refines(expected, taylor_value) || !refines(expected, chebyshev_value)) {
            throw std::runtime_error("Certified approximation did not enclose the reference interval");
        }
        show("Taylor range (Native)", taylor.range(BoundingMethod::Native));
        show("Chebyshev range (Combined)", chebyshev.range(BoundingMethod::Combined, 2u));
    };
    demonstrate("tanh", Tanh{});
    demonstrate("sigmoid", Sigmoid{});
    demonstrate("softplus", Softplus{});
}

int main() {
    DoublePrecision dp;

    std::cout << "=== Effective functions ===\n";

    auto x0 = EffectiveScalarMultivariateFunction::coordinate(2, 0);
    auto x1 = EffectiveScalarMultivariateFunction::coordinate(2, 1);
    auto f = sqrt(sqr(x0) + sqr(x1));
    auto g = EffectiveVectorMultivariateFunction({x0 + x1, x0 * x1});

    show("f", f);
    show("g", g);

    auto approximate_point = FloatDPApproximationVector({3, 4}, dp);
    auto bounded_point = FloatDPBoundsVector({3, 4}, dp);

    show("f(approximate_point)", f(approximate_point));
    show("f(bounded_point)", f(bounded_point));
    show("g(approximate_point)", g(approximate_point));
    show("g(bounded_point)", evaluate(g, bounded_point));

    auto df_dx0 = derivative(f, 0);
    show("derivative(f,0)", df_dx0);

    auto identity2 = EffectiveVectorMultivariateFunction::identity(2);
    show("compose(f,identity2)", compose(f, identity2));
    show("join(f,g)", join(f, g));

    std::cout << "\n=== Taylor function models ===\n";

    auto domain = BoxDomainType({
        {-1, +1},
        {-1, +1}
    });
    SweeperDP sweeper(ThresholdSweeper<FloatDP>(dp, ApproximateDouble(1e-8)));

    auto tx = ValidatedScalarMultivariateTaylorFunctionModelDP::coordinate(domain, 0, sweeper);
    auto ty = ValidatedScalarMultivariateTaylorFunctionModelDP::coordinate(domain, 1, sweeper);
    auto tidentity = ValidatedVectorMultivariateTaylorFunctionModelDP::identity(domain, sweeper);

    auto tf = 1 + 2 * tx + 3 * tx * ty + sqr(tx);
    auto tv = ValidatedVectorMultivariateTaylorFunctionModelDP({tx + ty, tx * ty});

    show("domain", tf.domain());
    show("codomain", tf.codomain());
    show("range", tf.range());
    show("tf", tf);
    show("tv", tv);

    show("derivative(tf,0)", derivative(tf, 0));
    show("antiderivative(tf,0)", antiderivative(tf, 0));

    auto subdomain = BoxDomainType({
        { -0.5_x,  0.5_x},
        {-0.25_x, 0.25_x}
    });
    show("restriction(tf,subdomain)", restriction(tf, subdomain));

    auto outer_domain = tidentity.codomain();
    auto polynomial_function = sqr(x0) + x1;
    auto outer_model = ValidatedScalarMultivariateTaylorFunctionModelDP(
        outer_domain, polynomial_function, sweeper);

    show("compose(polynomial_function,tidentity)", compose(polynomial_function, tidentity));
    show("compose(outer_model,tidentity)", compose(outer_model, tidentity));

    auto coarse = tx + FloatDPBounds(-1, 1, dp);
    show("inconsistent(tx,coarse)", inconsistent(tx, coarse));
    show("refines(tx,coarse)", refines(tx, coarse));
    show("refinement(tx,coarse)", refinement(tx, coarse));

    tutorial_bernstein_ranges(dp, sweeper);
    tutorial_certified_approximation(dp, sweeper);
    return 0;
}
