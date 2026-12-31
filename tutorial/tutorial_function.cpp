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

#include "algebra/polynomial.hpp"
#include "algebra/polynomial.tpl.hpp"
#include "algebra/sweeper.hpp"
#include "algebra/vector.hpp"
#include "function/bernstein_model.hpp"
#include "function/chebyshev_model.hpp"
#include "function/configured_polynomial_operations.hpp"
#include "function/function.hpp"
#include "function/scaled_function_patch.hpp"
#include "function/taylor_function.hpp"
#include "function/taylor_model.hpp"
#include "function/taylor_multifunction.hpp"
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
    show_bernstein("normalized.range(BoundingMethod::Taylor)", normalized.range(BoundingMethod::Taylor), normalized.range());
    show_bernstein("normalized.range(BoundingPolicy({BoundingMethod::Taylor, BoundingMethod::Bernstein}), 2)", normalized.range(BoundingPolicy({BoundingMethod::Taylor, BoundingMethod::Bernstein}), 2u), R(-0.125_x, 2.125_x, precision));
    show_bernstein("normalized.range(subbox, BoundingPolicy({BoundingMethod::Taylor, BoundingMethod::Bernstein}), 2)", normalized.range(normalized_subbox, BoundingPolicy({BoundingMethod::Taylor, BoundingMethod::Bernstein}), 2u), R(-0.125_x, 0.625_x, precision));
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
        show("Taylor range", taylor.range(BoundingMethod::Taylor));
        show("Chebyshev range (Combined)", chebyshev.range(BoundingPolicy({BoundingMethod::Taylor, BoundingMethod::Bernstein}), 2u));
    };
    demonstrate("tanh", Tanh{});
    demonstrate("sigmoid", Sigmoid{});
    demonstrate("softplus", Softplus{});
}

// The same physical-model contract applies to Raw and Bounds coefficients,
// independently of the arithmetic precision.
template<class Model>
void tutorial_physical_taylor_refinement(const char* variant_name, const typename Model::PropertiesType& sweeper) {
    using Scalar = ScalarScaledFunctionPatch<Model>;
    using Raw = typename Model::RawFloatType;
    using Bound = typename Model::ValidatedNumericType;
    const auto precision = sweeper.precision();
    std::cout << "\n=== Physical refinement and snapshots: " << variant_name << " ===\n";
    const BoxDomainType physical_box{
        {2, 6}
    };
    const auto coordinate = Scalar::coordinate(physical_box, 0u, sweeper);
    const auto normalized = (coordinate - Bound(4, precision)) / Bound(2, precision);
    auto first_band = normalized;
    auto second_band = normalized + Bound(1.5_x, precision);
    const typename Model::ErrorType unit_error(Raw(1, precision));
    first_band.set_error(unit_error);
    second_band.set_error(unit_error);

    // At x=5, s=(x-4)/2=1/2. The two bands are [-1/2,3/2]
    // and [1,3]. Their common-function enclosure is [1,3/2].
    // In general refinement encloses the intersection, not necessarily
    // a subset of both models.
    const Vector<Bound> point{Bound(5, precision)};
    const auto combined = refinement(first_band, second_band);
    auto first_vector = join(first_band, -first_band);
    const auto second_vector = join(second_band, -second_band);
    const auto combined_vector = refinement(first_vector, second_vector);
    const auto check = [&](const char* label, const Bound& actual, const Bound& expected) {
        show(label, actual);
        if (!same(actual, expected)) {
            throw std::runtime_error(label);
        }
    };
    check("scalar refinement at x=5", combined(point), Bound(1.0_x, 1.5_x, precision));
    const auto combined_values = combined_vector(point);
    check("vector refinement[0]", combined_values[0u], Bound(1.0_x, 1.5_x, precision));
    check("vector refinement[1]", combined_values[1u], Bound(-1.5_x, -1.0_x, precision));

    // The generic single-valued interface owns a copy, but exposes only
    // the argument dimension, not the physical box. Evaluate within [2,6].
    const auto scalar_snapshot = first_band.function();
    const auto vector_snapshot = first_vector.function();
    // clobber is deliberately destructive: unlike simplify, it does not
    // preserve the original enclosure.
    first_band.clobber();
    first_vector.clobber();
    check("scalar after clobber", first_band(point), Bound(0.5_x, precision));
    check("vector after clobber[0]", first_vector(point)[0u], Bound(0.5_x, precision));
    check("scalar snapshot", scalar_snapshot(point), Bound(-0.5_x, 1.5_x, precision));
    const auto snapshot_values = vector_snapshot(point);
    check("vector snapshot[0]", snapshot_values[0u], Bound(-0.5_x, 1.5_x, precision));
    check("vector snapshot[1]", snapshot_values[1u], Bound(-1.5_x, 0.5_x, precision));
}

// The Interval representation describes set-valued images, not a
// single-valued function with uncertain numerical evaluation.
template<class F>
void tutorial_physical_interval_patches(const char* variant_name, const Sweeper<F>& sweeper) {
    using M = ValidatedIntervalTaylorModel<F>;
    using Scalar = ScalarScaledFunctionPatch<M>;
    using Ivl = typename M::NumericType;
    using B = typename M::ValidatedNumericType;
    const auto precision = sweeper.precision();
    std::cout << "\n=== Physical Interval patches: " << variant_name << " ===\n";
    const BoxDomainType physical_box{
        {2, 6}
    };
    const auto coordinate = Scalar::coordinate(physical_box, 0u, sweeper);
    const Vector<B> sample{B(5, precision)};
    const Vector<Ivl> native_sample{Ivl(5, 5, precision)};

    // At x=5, x+[2,3]+[-1/8,1/8] has image [55/8,65/8].
    // Coefficient uncertainty and the uniform remainder are distinct.
    auto uncertain = coordinate + Ivl(2, 3, precision);
    uncertain.set_error(typename M::ErrorType(F(0.125_x, precision)));
    auto vector_patch = join(uncertain, -uncertain);
    const Ivl expected(6.875_x, 8.125_x, precision);
    show_bernstein("Bounds argument", evaluate(uncertain, sample), expected);
    show_bernstein("Interval argument", evaluate(uncertain, native_sample), expected);
    const auto values = evaluate(vector_patch, sample);
    show_bernstein("vector image[0]", values[0u], expected);
    show_bernstein("vector image[1]", values[1u], -expected);

    // Clobber is intentionally destructive to the remainder; it leaves
    // the non-singleton coefficient untouched. The vector is a copy.
    uncertain.clobber();
    show_bernstein("after clobber", evaluate(uncertain, sample), Ivl(7, 8, precision));
    const auto independent_values = evaluate(vector_patch, sample);
    show_bernstein("independent vector image", independent_values[0u], expected);

    // Bounding uses native Interval endpoints at the model precision.
    auto normalized = (coordinate - Ivl(4, 4, precision)) / Ivl(2, 2, precision);
    auto quadratic = normalized * normalized;
    quadratic.set_error(typename M::ErrorType(F(0.125_x, precision)));
    const BoxDomainType physical_subbox{
        {3, 5}
    };
    show_bernstein("Combined full range", quadratic.range(BoundingPolicy({BoundingMethod::Taylor, BoundingMethod::Bernstein}), 2u), Ivl(-0.125_x, 1.125_x, precision));
    show_bernstein("Combined subbox range", quadratic.range(physical_subbox, BoundingPolicy({BoundingMethod::Taylor, BoundingMethod::Bernstein}), 2u), Ivl(-0.125_x, 0.375_x, precision));

    // Refinement encloses all common total selections. Constant images
    // intersect exactly in this example; arbitrary empty fibres are not
    // represented by the common-selection refinement operation.
    const auto first_constant = Scalar::constant(physical_box, Ivl(0, 4, precision), sweeper);
    const auto second_constant = Scalar::constant(physical_box, Ivl(2, 6, precision), sweeper);
    const auto refined = refinement(first_constant, second_constant);
    show_bernstein("constant refinement", evaluate(refined, sample), Ivl(2, 4, precision));
    const auto refined_vector = refinement(join(first_constant, -first_constant),
                                           join(second_constant, -second_constant));
    const auto refined_values = evaluate(refined_vector, sample);
    show_bernstein("vector refinement[0]", refined_values[0u], Ivl(2, 4, precision));
    show_bernstein("vector refinement[1]", refined_values[1u], Ivl(-4, -2, precision));

    // s and 1 agree at x=6, but there is no common total selection on [2,6].
    const auto one = Scalar::constant(physical_box, Ivl(1, 1, precision), sweeper);
    const Vector<B> endpoint{B(6, precision)};
    show_bernstein("pointwise contact at x=6", evaluate(normalized, endpoint), evaluate(one, endpoint));
    if (!inconsistent(normalized, one)) {
        throw std::runtime_error("Expected incompatibility of total selections");
    }
}

// The stored basis, approximation method and bounding method are separate choices.
template<class M>
void tutorial_chebyshev_models(const char* label, typename M::PrecisionType precision) {
    using F = typename M::RawFloatType;
    using B = typename M::ValidatedNumericType;
    using R = typename M::RangeType;
    using S = ScaledFunctionPatch<M>;
    using V = VectorScaledFunctionPatch<M>;
    const Sweeper<F> policy = TrivialSweeper<F>(precision);
    std::cout << "\n=== Native Chebyshev models: " << label << " ===\n";

    // In the normalized variable t, t^2 = (T_0(t) + T_2(t))/2.
    const M t = M::coordinate(1u, 0u, policy);
    M quadratic = sqr(t);
    show("T_0 coefficient", quadratic[MultiIndex{0u}]);
    show("T_2 coefficient", quadratic[MultiIndex{2u}]);
    const Vector<B> normalized_point{B(0.5_x, precision)};
    show_bernstein("normalized value", evaluate(quadratic, normalized_point), B(0.25_x, precision));

    // On [2,6], t=(x-4)/2. Differentiate only the exact polynomial,
    // before introducing a uniform value remainder.
    const BoxDomainType domain{
        {2, 6}
    };
    const BoxDomainType subbox{
        {3, 5}
    };
    const Vector<B> point{B(5u, precision)};
    const S exact_patch(domain, quadratic);
    show_bernstein("physical derivative", checked_derivative(exact_patch, 0u)(point), B(0.5_x, precision));
    quadratic.set_error(Error<F>(F(0.125_x, precision)));
    const S patch(domain, quadratic);
    show_bernstein("physical value", patch(point), B(0.125_x, 0.375_x, precision));

    // Bernstein bounding does not replace the stored Chebyshev model.
    show("native range", patch.range());
    show_bernstein("Bernstein range", patch.range(BoundingMethod::Bernstein, 1u), R(-0.125_x, 1.125_x, precision));
    show_bernstein("combined subbox range", patch.range(subbox, BoundingPolicy({BoundingMethod::Chebyshev, BoundingMethod::Bernstein}), 1u), R(-0.125_x, 0.375_x, precision));

    // Restrict both outputs together; the physical point is unchanged.
    const V pair(domain, Vector<M>{quadratic, t});
    const auto children = split(pair, 0u);
    const auto image = children.second(point);
    show("upper child domain", children.second.domain());
    show_bernstein("upper child first value", image[0u], B(0.125_x, 0.375_x, precision));
    show_bernstein("upper child second value", image[1u], B(0.5_x, precision));
}

// The stored basis, scalar approximation method and input bounding method
// are independent. This example uses a native Chebyshev physical patch.
void tutorial_approximation_choices(DoublePrecision pr) {
    using M = ValidatedBoundsChebyshevModelDP;
    using S = ScaledFunctionPatch<M>;
    using B = FloatDPBounds;
    const Sweeper<FloatDP> policy = TrivialSweeper<FloatDP>(pr);
    const BoxDomainType domain{
        {2, 6}
    };
    const S x = S::coordinate(domain, 0u, policy);
    const S t = (x - B(4u, pr)) / B(2u, pr);
    const S positive = sqr(sqr(t) - B(0.25_x, pr)) + B(0.125_x, pr);
    std::cout << "\n=== Independent approximation and input bounding choices ===\n";
    // The true input is positive everywhere, but the native range alone
    // cannot certify this. Subdivide its Bernstein control hull before log.
    const B native(cast_singleton(positive.range()));
    const B bernstein(cast_singleton(positive.range(BoundingMethod::Bernstein, 2u)));
    show("native input range", native);
    show("Bernstein input range", bernstein);
    if (!(native.lower_raw() <= 0) || !(bernstein.lower_raw() > 0)) {
        throw std::runtime_error("Expected Bernstein positivity certificate");
    }
    const S logarithm = approximate(Log{}, positive, ApproximationMethod::Taylor, 2u, 2u,
                                    BoundingMethod::Bernstein, 2u);
    const Vector<B> point{B(5u, pr)};
    const B actual_log = logarithm(point);
    show("log with certified positive input", actual_log);
    if (!refines(log(B(0.125_x, pr)), actual_log)) {
        throw std::runtime_error("Logarithm did not enclose its independent reference");
    }

    // On the child [3,4], the physical derivative of t=(x-4)/2
    // remains 1/2, despite the new normalized chart having radius 1/2.
    // Approximate exp(t) independently for the value and the chain rule.
    // A uniform value remainder does not certify its derivative.
    const BoxDomainType child{
        {3, 4}
    };
    const S inner = restriction(t, child);
    const S factor = checked_derivative(inner, 0u);
    const S value = approximate(Exp{}, inner, ApproximationMethod::Chebyshev, 4u, 4u,
                                BoundingMethod::Bernstein, 0u);
    const S outer_derivative = approximate(Exp{}, inner, ApproximationMethod::Taylor, 6u, 4u,
                                           BoundingMethod::Bernstein, 0u);
    const S derivative_model = outer_derivative * factor;
    const Vector<B> child_point{B(3.5_x, pr)};
    const B expected = exp(B(-0.25_x, pr));
    show_bernstein("physical inner derivative", factor(child_point), B(0.5_x, pr));
    show("independent value enclosure", value(child_point));
    show("independent derivative enclosure", derivative_model(child_point));
    if (!(value.domain() == child) || !(derivative_model.domain() == child) ||
        !refines(expected, value(child_point)) ||
        !refines(expected / B(2u, pr), derivative_model(child_point))) {
        throw std::runtime_error("Independent physical derivative certificate failed");
    }
}

// Choose the storage once, independently of the approximation and range method.
void tutorial_configured_polynomial_models(DoublePrecision pr) {
    using B = FloatDPBounds;
    const PolynomialModelConfiguration configuration(
        ApproximationMethod::Taylor, PolynomialBasis::Chebyshev,
        BoundingMethod::Bernstein, 2u);
    const ConfiguredPolynomialModelFactory<B> factory(configuration, TrivialSweeper<FloatDP>(pr));
    const BoxDomainType domain{
        {2, 6}
    };
    const Vector<B> point{B(5u, pr)};
    std::cout << "\n=== Configured polynomial model construction ===\n";
    factory.create_coordinate(domain, 0u, [&](const auto& x) {
        const auto t = (x - B(4u, pr)) / B(2u, pr);
        const auto positive = sqr(sqr(t) - B(0.25_x, pr)) + B(0.125_x, pr);
        const B certified(cast_singleton(configured_range(positive, configuration)));
        if (!(certified.lower_raw() > 0)) {
            throw std::runtime_error("Configured range did not certify positivity");
        }
        const auto logarithm = approximate(Log{}, positive, configuration, 2u, 2u);
        const B actual = logarithm(point);
        show("configured logarithm", actual);
        if (!refines(log(B(0.125_x, pr)), actual)) {
            throw std::runtime_error("Configured logarithm enclosure failed");
        }
        // Conversion is explicit. It changes neither the DP domain nor
        // the arithmetic precision, but may widen coefficient enclosures.
        if constexpr (Same<typename std::remove_cvref_t<decltype(x)>::ModelType, ValidatedBoundsChebyshevModelDP>) {
            const auto monomial = to_taylor_patch(t);
            const auto restored = to_chebyshev_patch(monomial);
            show_bernstein("converted coordinate", restored(point), B(0.5_x, pr));
            if (!(restored.domain() == domain) || !(restored.precision() == pr)) {
                throw std::runtime_error("Basis conversion metadata mismatch");
            }
        }
    });
}

void tutorial_bernstein_models(DoublePrecision precision) {
    using B = FloatDPBounds;
    using Model = ValidatedBoundsBernsteinModelDP;
    const auto properties = TrivialSweeper<FloatDP>(precision);
    const auto x = Model::coordinate(1u, 0u, properties);
    const auto positive = x + B(2u, precision);
    const Vector<B> point{B(0u, precision)};
    const B expected = exp(B(2u, precision));

    std::cout << "\n=== Native Bernstein approximation and preset ===\n";
    const auto bernstein_configuration = PolynomialModelConfiguration::bernstein();
    const auto direct = approximate(Exp{}, positive, bernstein_configuration, 4u, 2u);
    const B direct_value = evaluate(direct, point);
    show("direct Bernstein approximation at x=0", direct_value);
    show("direct Bernstein degree", direct.degree());
    show("direct Bernstein controls", direct.number_of_terms());
    if (direct_value.lower_raw() > expected.lower_raw() ||
        direct_value.upper_raw() < expected.upper_raw()) {
        throw std::runtime_error("Direct Bernstein approximation did not enclose exp(2)");
    }

    // The approximation method and stored basis are independent choices.
    const PolynomialModelConfiguration mixed_configuration(
        ApproximationMethod::Chebyshev, PolynomialBasis::Bernstein,
        BoundingMethod::Bernstein);
    const auto chebyshev_in_bernstein = approximate(Exp{}, positive, mixed_configuration, 4u, 2u);
    const B mixed_value = evaluate(chebyshev_in_bernstein, point);
    show("Chebyshev approximation stored in Bernstein basis", mixed_value);
    if (mixed_value.lower_raw() > expected.lower_raw() ||
        mixed_value.upper_raw() < expected.upper_raw()) {
        throw std::runtime_error("Chebyshev-in-Bernstein approximation did not enclose exp(2)");
    }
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
    tutorial_approximation_choices(dp);
    tutorial_configured_polynomial_models(dp);
    tutorial_bernstein_models(dp);

    const Sweeper<FloatDP> dp_trivial = TrivialSweeper<FloatDP>(dp);
    const Sweeper<FloatMP> mp_trivial = TrivialSweeper<FloatMP>(MultiplePrecision(128_bits));
    tutorial_physical_taylor_refinement<ValidatedTaylorModelDP>("Raw DP", dp_trivial);
    tutorial_physical_taylor_refinement<ValidatedTaylorModelMP>("Raw MP", mp_trivial);
    tutorial_physical_taylor_refinement<ValidatedBoundsTaylorModelDP>("Bounds DP", dp_trivial);
    tutorial_physical_taylor_refinement<ValidatedBoundsTaylorModelMP>("Bounds MP", mp_trivial);
    tutorial_physical_interval_patches("Interval DP", dp_trivial);
    tutorial_physical_interval_patches("Interval MP", mp_trivial);
    tutorial_chebyshev_models<ValidatedBoundsChebyshevModelDP>("Bounds DP", dp);
    tutorial_chebyshev_models<ValidatedBoundsChebyshevModelMP>("Bounds MP", MultiplePrecision(128u));
    tutorial_chebyshev_models<ValidatedIntervalChebyshevModelDP>("Interval DP", dp);
    tutorial_chebyshev_models<ValidatedIntervalChebyshevModelMP>("Interval MP", MultiplePrecision(128u));
    return 0;
}
