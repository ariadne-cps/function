/***************************************************************************
 *            tests/polynomial_model_contract.hpp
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

/** @file tests/polynomial_model_contract.hpp
 *  @brief Reusable semantic tests for polynomial models on the unit box.
 */

#ifndef ARIADNE_TEST_POLYNOMIAL_MODEL_CONTRACT_HPP
#define ARIADNE_TEST_POLYNOMIAL_MODEL_CONTRACT_HPP

#include "function/polynomial_model_concepts.hpp"

#include "ariadne-testing.hpp"

namespace Ariadne {

//! \brief Basis-independent tests, initially instantiated with Taylor models.
//! \details These check mathematical values, not coefficients or storage.
template<class M>
class TestPolynomialModelContract : public Testing::ContextFixture {
    using X = typename M::ValidatedNumericType;
    using F = typename M::RawFloatType;
    using PR = typename M::PrecisionType;
    PR _precision;
    typename M::PropertiesType _properties;
    typename M::PropertiesType _coarse_properties;

    //! \brief Check containment of a known value at a normalized coordinate.
    void check_value(const M& model, const X& point, const X& expected) {
        const auto actual = evaluate(model, Vector<X>{point});
        ARIADNE_TESTING_PROVE(refines(expected, actual));
    }

  public:
    //! \brief Supply basis-specific approximation properties.
    TestPolynomialModelContract(Testing::Context& context, typename M::PropertiesType properties,
                                typename M::PropertiesType coarse_properties)
        : Testing::ContextFixture(context), _precision(properties.precision()), _properties(properties),
          _coarse_properties(coarse_properties) {}

    //! \brief Verify construction, arithmetic and range semantics.
    void test_arithmetic_and_range() {
        static_assert(PolynomialModelConstruction<M>);
        static_assert(PolynomialModelArithmetic<M>);
        static_assert(PolynomialModelEvaluation<M>);
        static_assert(PolynomialModelValidatedRange<M>);
        const auto pr = _precision;
        const auto x = M::coordinate(1u, 0u, _properties);
        const auto zero = M::zero(1u, _properties);
        const auto constant_two = M::constant(1u, X(2u, pr), _properties);
        ARIADNE_TESTING_EXPECT_EQUAL(x.argument_size(), 1u);
        check_value(zero, X(0.5_x, pr), X(0u, pr));
        check_value(constant_two, X(-0.5_x, pr), X(2u, pr));
        check_value(x, X(-0.5_x, pr), X(-0.5_x, pr));
        const M p = (x + constant_two) * (x - constant_two);
        check_value(p, X(0.5_x, pr), X(-3.75_x, pr));
        check_value(p, X(-0.5_x, pr), X(-3.75_x, pr));
        ARIADNE_TESTING_PROVE(refines(Interval<F>(-4, -3, pr), p.range()));
        check_value(x / constant_two, X(0.5_x, pr), X(0.25_x, pr));
        check_value(pow(x, 3u), X(-0.5_x, pr), X(-0.125_x, pr));
    }

    //! \brief Verify composition, substitution and normalized split semantics.
    void test_composition_and_domain() {
        static_assert(PolynomialModelComposition<M>);
        static_assert(PolynomialModelDomainOperations<M>);
        const auto pr = _precision;
        const auto x = M::coordinate(1u, 0u, _properties);
        const M half_x = x / X(2u, pr);
        const M composed = compose(sqr(x), Vector<M>{half_x});
        check_value(composed, X(0.5_x, pr), X(0.0625_x, pr));
        const auto children = split(x, 0u);
        check_value(children.first, X(0.5_x, pr), X(-0.25_x, pr));
        check_value(children.second, X(0.5_x, pr), X(0.75_x, pr));
        const auto two_dimensional = M::coordinate(2u, 1u, _properties);
        const auto partial = partial_evaluate(two_dimensional, 1u, X(0.25_x, pr));
        check_value(partial, X(0.5_x, pr), X(0.25_x, pr));
    }

    //! \brief Check polynomial calculus only with a zero initial remainder.
    void test_calculus() {
        static_assert(PolynomialModelCalculus<M>);
        const auto pr = _precision;
        const auto x = M::coordinate(1u, 0u, _properties);
        check_value(derivative(sqr(x), 0u), X(0.5_x, pr), X(1u, pr));
        check_value(antiderivative(x, 0u), X(0.5_x, pr), X(0.125_x, pr));
    }

    //! \brief Check that an explicit remainder survives evaluation and arithmetic.
    void test_remainder() {
        static_assert(PolynomialModelSimplification<M>);
        static_assert(PolynomialModelValidatedRelations<M>);
        const auto pr = _precision;
        M uncertain = M::coordinate(1u, 0u, _properties);
        uncertain.set_error(typename M::ErrorType(F(0.25_x, pr)));
        const auto point = X(0.5_x, pr);
        const auto actual = evaluate(uncertain, Vector<X>{point});
        ARIADNE_TESTING_PROVE(refines(X(0.25_x, 0.75_x, pr), actual));
        const M scaled = uncertain * X(2u, pr);
        ARIADNE_TESTING_PROVE(refines(X(0.5_x, 1.5_x, pr),
                                      evaluate(scaled, Vector<X>{point})));
        uncertain.sweep();
        ARIADNE_TESTING_PROVE(refines(X(0.25_x, 0.75_x, pr),
                                      evaluate(uncertain, Vector<X>{point})));
        ARIADNE_TESTING_PROVE(consistent(uncertain, uncertain));
    }

    //! \brief Check elementary functions on their valid domains.
    void test_elementary_functions() {
        static_assert(PolynomialModelElementaryFunctions<M>);
        const auto pr = _precision;
        const auto x = M::coordinate(1u, 0u, _properties);
        const auto zero = X(0u, pr);
        const auto one = X(1u, pr);
        const auto small = x / X(4u, pr);
        check_value(exp(small), zero, one);
        check_value(log(one + small), zero, zero);
        check_value(sqrt(one + small), zero, one);
        check_value(sin(small), zero, zero);
        check_value(cos(small), zero, one);
        check_value(tan(small), zero, zero);
        check_value(tanh(small), zero, zero);
    }

    //! \brief Verify independent compatible construction, assignment and clear.
    void test_lifecycle() {
        static_assert(PolynomialModelLifecycle<M>);
        const auto pr = _precision;
        const auto coordinate_model = M::coordinate(1u, 0u, _properties);
        auto copied = coordinate_model;
        ARIADNE_TESTING_PROVE(same(copied, coordinate_model));
        auto created = copied.create();
        const Vector<X> argument{X(0.5_x, pr)};
        ARIADNE_TESTING_EXPECT_EQUAL(created.argument_size(), 1u);
        ARIADNE_TESTING_PROVE(refines(evaluate(created, argument), X(0u, pr)));
        created = X(3u, pr);
        copied.swap(created);
        ARIADNE_TESTING_PROVE(refines(evaluate(copied, argument), X(3u, pr)));
        check_value(created, argument[0u], argument[0u]);
        check_value(coordinate_model, argument[0u], argument[0u]);
        const auto ball_model = copied.create_ball(typename M::ErrorType(F(0.25_x, pr)));
        ARIADNE_TESTING_PROVE(refines(X(-0.25_x, 0.25_x, pr), evaluate(ball_model, argument)));
        copied = ball_model;
        copied.clear();
        ARIADNE_TESTING_EXPECT_EQUAL(copied.argument_size(), 1u);
        ARIADNE_TESTING_PROVE(refines(evaluate(copied, argument), X(0u, pr)));
        check_value(copied, argument[0u], X(0u, pr));
    }

    //! \brief Check vector construction and affine maps on normalized coordinates.
    void test_vector_construction() {
        static_assert(PolynomialModelVectorConstruction<M>);
        const auto pr = _precision;
        const Vector<X> argument{X(0.5_x, pr), X(-0.25_x, pr)};
        const auto coordinates = M::coordinates(2u, _properties);
        const auto zeros = M::zeros(3u, 2u, _properties);
        const Vector<typename M::NumericType> values{X(2u, pr), X(-3, pr)};
        const auto constants = M::constants(2u, values, _properties);
        const auto scaled_coordinates = M::scalings(BoxDomainType{
                                                        { 2, 6},
                                                        {-2, 2}
        },
                                                    _properties);
        ARIADNE_TESTING_EXPECT_EQUAL(coordinates.size(), 2u);
        ARIADNE_TESTING_EXPECT_EQUAL(zeros.size(), 3u);
        ARIADNE_TESTING_EXPECT_EQUAL(constants.size(), 2u);
        ARIADNE_TESTING_EXPECT_EQUAL(scaled_coordinates.size(), 2u);
        for (SizeType i = 0u; i != 2u; ++i) {
            ARIADNE_TESTING_PROVE(refines(argument[i], evaluate(coordinates[i], argument)));
            ARIADNE_TESTING_PROVE(refines(values[i], evaluate(constants[i], argument)));
        }
        for (SizeType i = 0u; i != 3u; ++i) {
            ARIADNE_TESTING_EXPECT_EQUAL(zeros[i].argument_size(), 2u);
            ARIADNE_TESTING_PROVE(refines(X(0u, pr), evaluate(zeros[i], argument)));
        }
        ARIADNE_TESTING_PROVE(refines(X(5u, pr), evaluate(scaled_coordinates[0u], argument)));
        ARIADNE_TESTING_PROVE(refines(X(-0.5_x, pr), evaluate(scaled_coordinates[1u], argument)));
        const auto scaling_model = M::scaling(2u, 0u, IntervalDomainType(2, 6), _properties);
        ARIADNE_TESTING_PROVE(refines(X(5u, pr), evaluate(scaling_model, argument)));
    }

    //! \brief Check nonsmooth order operations and certified refinement relations.
    void test_order_and_relations() {
        static_assert(PolynomialModelOrderOperations<M>);
        static_assert(PolynomialModelValidatedRelations<M>);
        const auto pr = _precision;
        const auto coordinate_model = M::coordinate(1u, 0u, _properties);
        for (const auto& model: {abs(coordinate_model), max(coordinate_model, -coordinate_model),
                                 -min(coordinate_model, -coordinate_model)}) {
            check_value(model, X(-0.75_x, pr), X(0.75_x, pr));
            check_value(model, X(0u, pr), X(0u, pr));
            check_value(model, X(0.5_x, pr), X(0.5_x, pr));
        }
        auto narrow = coordinate_model;
        auto wide = coordinate_model;
        narrow.set_error(typename M::ErrorType(F(0.25_x, pr)));
        wide.set_error(typename M::ErrorType(F(0.5_x, pr)));
        ARIADNE_TESTING_PROVE(refines(narrow, wide));
        ARIADNE_TESTING_PROVE(consistent(narrow, wide));
        const M combined = refinement(narrow, wide);
        const Vector<X> argument{X(0.5_x, pr)};
        ARIADNE_TESTING_PROVE(refines(X(0.25_x, 0.75_x, pr), evaluate(combined, argument)));
        ARIADNE_TESTING_PROVE(refines(evaluate(combined, argument), X(0u, 1u, pr)));
        const M separated = coordinate_model + X(4u, pr);
        ARIADNE_TESTING_PROVE(inconsistent(coordinate_model, separated));
        ARIADNE_TESTING_EXPECT_EXCEPTION(refinement(coordinate_model, separated));
    }

    //! \brief Verify embedding, explicit error coordinates and variable abstraction.
    void test_reconditioning() {
        static_assert(PolynomialModelReconditioning<M>);
        const auto pr = _precision;
        const auto coordinate_model = M::coordinate(1u, 0u, _properties);
        const M embedded = embed(1u, coordinate_model, 1u);
        ARIADNE_TESTING_EXPECT_EQUAL(embedded.argument_size(), 3u);
        const Vector<X> extended_argument{X(-0.75_x, pr), X(0.5_x, pr), X(-0.25_x, pr)};
        ARIADNE_TESTING_PROVE(refines(X(0.5_x, pr), evaluate(embedded, extended_argument)));
        auto uncertain = coordinate_model;
        uncertain.set_error(typename M::ErrorType(F(0.25_x, pr)));
        const M lifted = embed_error(uncertain);
        ARIADNE_TESTING_EXPECT_EQUAL(lifted.argument_size(), 2u);
        const Vector<X> lower_argument{X(0.5_x, pr), X(-1, pr)};
        const Vector<X> upper_argument{X(0.5_x, pr), X(1u, pr)};
        ARIADNE_TESTING_PROVE(refines(X(0.25_x, pr), evaluate(lifted, lower_argument)));
        ARIADNE_TESTING_PROVE(refines(X(0.75_x, pr), evaluate(lifted, upper_argument)));
        const M projected = discard_variables(lifted, Array<SizeType>{1u});
        ARIADNE_TESTING_EXPECT_EQUAL(projected.argument_size(), 1u);
        const Vector<X> argument{X(0.5_x, pr)};
        ARIADNE_TESTING_PROVE(refines(X(0.25_x, 0.75_x, pr), evaluate(projected, argument)));
        const auto coordinates = M::coordinates(2u, _properties);
        const M sum = coordinates[0u] + coordinates[1u] * X(2u, pr);
        const M abstracted = discard_variables(sum, Array<SizeType>{1u});
        ARIADNE_TESTING_EXPECT_EQUAL(abstracted.argument_size(), 1u);
        ARIADNE_TESTING_PROVE(refines(X(-1.5_x, 2.5_x, pr), evaluate(abstracted, argument)));
    }

    //! \brief Explicit sweeping and policy changes preserve known function values.
    void test_accuracy_control() {
        static_assert(PolynomialModelAccuracyControl<M>);
        const auto pr = _precision;
        const auto coordinate_model = M::coordinate(1u, 0u, _properties);
        M model = coordinate_model + sqr(coordinate_model) / X(16u, pr);
        const auto verify = [&](const M& candidate) {
            check_value(candidate, X(-1, pr), X(-0.9375_x, pr));
            check_value(candidate, X(0u, pr), X(0u, pr));
            check_value(candidate, X(1u, pr), X(1.0625_x, pr));
            ARIADNE_TESTING_PROVE(refines(candidate.range(), Interval<F>(-2, 2, pr)));
        };
        verify(model);
        model.sweep(_coarse_properties);
        verify(model);
        model.set_properties(_coarse_properties);
        model.simplify();
        verify(model);
        model.simplify(_coarse_properties);
        verify(model);
    }

    //! \brief Check all normalized gradient components at a point and on a box.
    void test_normalized_gradient() {
        static_assert(PolynomialModelGradient<M>);
        const auto pr = _precision;
        const auto coordinate_x = M::coordinate(3u, 0u, _properties);
        const auto coordinate_y = M::coordinate(3u, 1u, _properties);
        const auto coordinate_z = M::coordinate(3u, 2u, _properties);
        const M polynomial = sqr(coordinate_x) + coordinate_x * coordinate_y + X(2u, pr) * coordinate_z;
        const Vector<X> argument{X(0.5_x, pr), X(-0.25_x, pr), X(0u, pr)};
        const auto point_gradient = gradient(polynomial, argument);
        ARIADNE_TESTING_EXPECT_EQUAL(point_gradient.size(), 3u);
        ARIADNE_TESTING_PROVE(refines(X(0.75_x, pr), point_gradient[0u]));
        ARIADNE_TESTING_PROVE(refines(X(0.5_x, pr), point_gradient[1u]));
        ARIADNE_TESTING_PROVE(refines(X(2u, pr), point_gradient[2u]));
        const Vector<X> argument_box{X(0.25_x, 0.5_x, pr),
                                     X(-0.5_x, -0.25_x, pr),
                                     X(-1, 1, pr)};
        const auto box_gradient = gradient(polynomial, argument_box);
        ARIADNE_TESTING_EXPECT_EQUAL(box_gradient.size(), 3u);
        ARIADNE_TESTING_PROVE(refines(X(0u, 0.75_x, pr), box_gradient[0u]));
        ARIADNE_TESTING_PROVE(refines(X(0.25_x, 0.5_x, pr), box_gradient[1u]));
        ARIADNE_TESTING_PROVE(refines(X(2u, pr), box_gradient[2u]));
    }

    //! \brief Verify magnitude and radius bounds for a centered uncertain polynomial.
    void test_model_bounds() {
        static_assert(PolynomialModelBounds<M>);
        const auto pr = _precision;
        const auto coordinate_x = M::coordinate(2u, 0u, _properties);
        const auto coordinate_y = M::coordinate(2u, 1u, _properties);
        M model = coordinate_x - coordinate_y;
        model.set_error(typename M::ErrorType(F(0.125_x, pr)));
        const F required_bound(2.125_x, pr);
        const F generous_bound(3u, pr);
        ARIADNE_TESTING_PROVE(model.radius().raw() >= required_bound);
        ARIADNE_TESTING_PROVE(model.radius().raw() <= generous_bound);
        ARIADNE_TESTING_PROVE(model.norm().raw() >= required_bound);
        ARIADNE_TESTING_PROVE(model.norm().raw() <= generous_bound);
        ARIADNE_TESTING_PROVE(norm(model).raw() >= required_bound);
        ARIADNE_TESTING_PROVE(mag(model).raw() >= required_bound);
        ARIADNE_TESTING_PROVE(model.tolerance() > F(0u, pr));
        ARIADNE_TESTING_PROVE(model.tolerance() < F(1u, pr));
        const Vector<X> upper_corner{X(1u, pr), X(-1, pr)};
        const Vector<X> lower_corner{X(-1, pr), X(1u, pr)};
        ARIADNE_TESTING_PROVE(refines(X(1.875_x, 2.125_x, pr), evaluate(model, upper_corner)));
        ARIADNE_TESTING_PROVE(refines(X(-2.125_x, -1.875_x, pr), evaluate(model, lower_corner)));
    }
};

//! \brief Semantic cases for numerical variants of normalized polynomial models.
//! \details Approximate and validated methods are registered independently.
//! The tests do not prescribe how coefficient uncertainty is stored internally.
template<class M>
class TestPolynomialModelNumericContract : public Testing::ContextFixture {
    using F = typename M::RawFloatType;
    using PR = typename M::PrecisionType;
    PR _precision;
    typename M::PropertiesType _properties;

  public:
    //! \brief Supply the basis-specific accuracy control at the selected precision.
    TestPolynomialModelNumericContract(Testing::Context& context, typename M::PropertiesType properties)
        : Testing::ContextFixture(context), _precision(properties.precision()), _properties(properties) {}

    //! \brief Check approximate arithmetic and calculus at exact dyadic arguments.
    void test_approximate_arithmetic() {
        static_assert(PolynomialModelConstruction<M>);
        static_assert(PolynomialModelApproximateEvaluation<M>);
        static_assert(PolynomialModelCalculus<M>);
        using X = typename M::ApproximateNumericType;
        const auto pr = _precision;
        const auto coordinate_x = M::coordinate(2u, 0u, _properties);
        const auto coordinate_y = M::coordinate(2u, 1u, _properties);
        const M polynomial = (coordinate_x + X(2u, pr)) * (coordinate_y - X(1u, pr));
        ARIADNE_TESTING_EXPECT_EQUAL(polynomial.precision(), pr);
        ARIADNE_TESTING_EXPECT_EQUAL(polynomial.argument_size(), 2u);
        const Vector<X> argument{X(0.5_x, pr), X(-0.25_x, pr)};
        const auto check = [&](const M& candidate, const F& expected) {
            const auto actual = evaluate(candidate, argument);
            ARIADNE_TESTING_EXPECT_EQUAL(actual.raw(), expected);
        };
        check(polynomial, F(-3.125_x, pr));
        check(polynomial + X(1u, pr), F(-2.125_x, pr));
        check(polynomial - X(1u, pr), F(-4.125_x, pr));
        check(derivative(polynomial, 0u), F(-1.25_x, pr));
        check(derivative(polynomial, 1u), F(2.5_x, pr));
        check(antiderivative(coordinate_x, 0u), F(0.125_x, pr));
    }

    //! \brief Preserve coefficient uncertainty and a uniform remainder independently.
    void test_validated_coefficient_uncertainty() {
        static_assert(PolynomialModelConstruction<M>);
        static_assert(PolynomialModelValidatedRange<M>);
        static_assert(PolynomialModelEvaluation<M>);
        using X = typename M::NumericType;
        using A = typename M::ValidatedNumericType;
        using E = typename M::ErrorType;
        const auto pr = _precision;
        const auto coordinate_model = M::coordinate(1u, 0u, _properties);
        const M uncertain_constant = M::constant(1u, X(2, 3, pr), _properties);
        M model = uncertain_constant * coordinate_model + X(1u, pr);
        const Vector<A> positive{A(0.5_x, pr)};
        const Vector<A> negative{A(-0.5_x, pr)};
        const Vector<A> box{A(-0.5_x, 0.5_x, pr)};
        ARIADNE_TESTING_PROVE(refines(X(2u, 2.5_x, pr), evaluate(model, positive)));
        ARIADNE_TESTING_PROVE(refines(X(-0.5_x, 0u, pr), evaluate(model, negative)));
        model.set_error(model.error() + E(F(0.125_x, pr)));
        ARIADNE_TESTING_EXPECT_EQUAL(model.precision(), pr);
        ARIADNE_TESTING_PROVE(refines(X(1.875_x, 2.625_x, pr), evaluate(model, positive)));
        ARIADNE_TESTING_PROVE(refines(X(-0.625_x, 0.125_x, pr), evaluate(model, negative)));
        ARIADNE_TESTING_PROVE(refines(X(-0.625_x, 2.625_x, pr), evaluate(model, box)));
        // Point evaluation and range enclosure can use different numeric types.
        using R = typename M::RangeType;
        ARIADNE_TESTING_PROVE(refines(R(-2.125_x, 4.125_x, pr), model.range()));
        ARIADNE_TESTING_PROVE(refines(evaluate(model, positive), X(1.5_x, 3u, pr)));
        ARIADNE_TESTING_PROVE(refines(evaluate(model, negative), X(-1, 0.5_x, pr)));
        const M scaled = model * X(2u, pr);
        ARIADNE_TESTING_PROVE(refines(X(3.75_x, 5.25_x, pr), evaluate(scaled, positive)));
        ARIADNE_TESTING_PROVE(refines(X(-1.25_x, 0.25_x, pr), evaluate(scaled, negative)));
    }
};

} // namespace Ariadne

#endif
