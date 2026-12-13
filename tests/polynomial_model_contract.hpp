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

    //! \brief Check containment of a known value at a normalized coordinate.
    void check_value(const M& model, const X& point, const X& expected) {
        const auto actual = evaluate(model, Vector<X>{point});
        ARIADNE_TESTING_PROVE(refines(expected, actual));
    }

  public:
    //! \brief Supply basis-specific approximation properties.
    TestPolynomialModelContract(Testing::Context& context, typename M::PropertiesType properties)
        : Testing::ContextFixture(context), _precision(properties.precision()), _properties(properties) {}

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
};

} // namespace Ariadne

#endif
