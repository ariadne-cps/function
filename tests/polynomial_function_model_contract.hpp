/***************************************************************************
 *            tests/polynomial_function_model_contract.hpp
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

/** @file tests/polynomial_function_model_contract.hpp
 *  @brief Reusable semantic tests for polynomial function models on physical domains.
 */

#ifndef ARIADNE_TEST_POLYNOMIAL_FUNCTION_MODEL_CONTRACT_HPP
#define ARIADNE_TEST_POLYNOMIAL_FUNCTION_MODEL_CONTRACT_HPP

#include "function/function_model.hpp"
#include "function/function_patch.hpp"
#include "function/polynomial_model_concepts.hpp"

#include "ariadne-testing.hpp"

namespace Ariadne {

//! \brief Expected enclosure quality for the uncertain affine example.
//! \details The common containment assertions are independent of this choice.
//! The quality limit accounts only for loss of correlation intrinsic to
//! storing the affine polynomial as independent interval Bernstein controls.
enum class AffineUncertaintyQuality { SingleMode,
                                      IndependentBernsteinControls };

//! \brief Common physical-domain tests for scalar and vector function models.
//! \details Neither the normalized coefficients nor the underlying concrete
//! polynomial representation are inspected. The scalar and vector types
//! are provided separately to avoid imposing a specific class hierarchy.
template<class S, class V, AffineUncertaintyQuality quality = AffineUncertaintyQuality::SingleMode>
class TestPolynomialFunctionModelContract : public Testing::ContextFixture {
    using X = typename S::NumericType;
    using PR = typename S::PrecisionType;
    PR _precision;
    typename S::PropertiesType _properties;

    //! \brief Check that scalar evaluation contains an independently known value.
    void check_scalar(const S& model, const Vector<X>& argument, const X& expected) {
        ARIADNE_TESTING_PROVE(refines(expected, evaluate(model, argument)));
    }

    //! \brief Check each component of a vector evaluation.
    void check_vector(const V& model, const Vector<X>& argument, const Vector<X>& expected) {
        const auto actual = evaluate(model, argument);
        ARIADNE_TESTING_EXPECT_EQUAL(actual.size(), expected.size());
        for (SizeType i = 0u; i != expected.size(); ++i) {
            ARIADNE_TESTING_PROVE(refines(expected[i], actual[i]));
        }
    }

  public:
    //! \brief Supply model-specific approximation properties.
    TestPolynomialFunctionModelContract(Testing::Context& context, typename S::PropertiesType properties)
        : Testing::ContextFixture(context), _precision(properties.precision()), _properties(properties) {}

    //! \brief Check physical-coordinate construction, arithmetic and range.
    void test_scalar_physical_domain() {
        static_assert(PolynomialScalarFunctionModel<S>);
        const auto pr = _precision;
        const BoxDomainType domain{
            { 2, 6},
            {-2, 2}
        };
        const Vector<X> argument{X(5u, pr), X(-0.5_x, pr)};
        const auto coordinate_x = S::coordinate(domain, 0u, _properties);
        const auto coordinate_y = S::coordinate(domain, 1u, _properties);
        const auto zero_model = S::zero(domain, _properties);
        const auto constant_model = S::constant(domain, X(2u, pr), _properties);
        ARIADNE_TESTING_EXPECT_EQUAL(coordinate_x.argument_size(), 2u);
        ARIADNE_TESTING_EXPECT_EQUAL(coordinate_x.domain(), domain);
        check_scalar(coordinate_x, argument, X(5u, pr));
        check_scalar(coordinate_y, argument, X(-0.5_x, pr));
        check_scalar(zero_model, argument, X(0u, pr));
        check_scalar(constant_model, argument, X(2u, pr));
        check_scalar(coordinate_x * coordinate_y + constant_model, argument, X(-0.5_x, pr));
        check_scalar(coordinate_x / constant_model, argument, X(2.5_x, pr));
        ARIADNE_TESTING_PROVE(refines(Interval<Float<PR>>(2, 6, pr), coordinate_x.range()));
        const Vector<X> outside{X(7u, pr), X(0u, pr)};
        const Vector<X> wrong_size{X(5u, pr)};
        ARIADNE_TESTING_EXPECT_EXCEPTION(evaluate(coordinate_x, outside));
        ARIADNE_TESTING_EXPECT_EXCEPTION(coordinate_x(outside));
        ARIADNE_TESTING_EXPECT_EXCEPTION(evaluate(coordinate_x, wrong_size));
        ARIADNE_TESTING_EXPECT_EXCEPTION(coordinate_x(wrong_size));
        const V coordinates = join(coordinate_x, coordinate_y);
        ARIADNE_TESTING_EXPECT_EXCEPTION(evaluate(coordinates, outside));
        ARIADNE_TESTING_EXPECT_EXCEPTION(coordinates(outside));
        ARIADNE_TESTING_EXPECT_EXCEPTION(evaluate(coordinates, wrong_size));
        ARIADNE_TESTING_EXPECT_EXCEPTION(coordinates(wrong_size));
    }

    //! \brief Restriction, split and substitution use physical, not normalized, coordinates.
    void test_physical_restriction() {
        static_assert(PolynomialScalarFunctionModel<S>);
        const auto pr = _precision;
        const BoxDomainType domain{
            { 2, 6},
            {-2, 2}
        };
        const BoxDomainType subdomain{
            { 3, 5},
            {-1, 1}
        };
        const auto coordinate_x = S::coordinate(domain, 0u, _properties);
        const auto coordinate_y = S::coordinate(domain, 1u, _properties);
        const S model = coordinate_x * coordinate_y + X(2u, pr);
        const S restricted = restriction(model, subdomain);
        ARIADNE_TESTING_EXPECT_EQUAL(restricted.domain(), subdomain);
        check_scalar(restricted, Vector<X>{X(4u, pr), X(-0.5_x, pr)}, X(0u, pr));
        const auto children = split(model, 0u);
        const BoxDomainType lower_domain{
            { 2, 4},
            {-2, 2}
        };
        const BoxDomainType upper_domain{
            { 4, 6},
            {-2, 2}
        };
        ARIADNE_TESTING_EXPECT_EQUAL(children.first.domain(), lower_domain);
        ARIADNE_TESTING_EXPECT_EQUAL(children.second.domain(), upper_domain);
        check_scalar(children.first, Vector<X>{X(3u, pr), X(-0.5_x, pr)}, X(0.5_x, pr));
        check_scalar(children.second, Vector<X>{X(5u, pr), X(-0.5_x, pr)}, X(-0.5_x, pr));
        const S substituted = partial_evaluate(model, 1u, X(-0.5_x, pr));
        ARIADNE_TESTING_EXPECT_EQUAL(substituted.argument_size(), 1u);
        check_scalar(substituted, Vector<X>{X(5u, pr)}, X(-0.5_x, pr));
        const BoxDomainType outside{
            { 1, 5},
            {-1, 1}
        };
        ARIADNE_TESTING_EXPECT_EXCEPTION(restriction(model, outside));
    }

    //! \brief Check vector construction, component replacement, join and Cartesian product.
    void test_vector_structure() {
        static_assert(PolynomialVectorFunctionModel<V, S>);
        const auto pr = _precision;
        const BoxDomainType domain{
            { 2, 6},
            {-2, 2}
        };
        const Vector<X> argument{X(5u, pr), X(-0.5_x, pr)};
        const auto coordinate_x = S::coordinate(domain, 0u, _properties);
        const auto coordinate_y = S::coordinate(domain, 1u, _properties);
        const V identity = V::identity(domain, _properties);
        ARIADNE_TESTING_EXPECT_EQUAL(identity.result_size(), 2u);
        check_vector(identity, argument, argument);
        V joined = join(coordinate_y, coordinate_x);
        check_vector(joined, argument, Vector<X>{X(-0.5_x, pr), X(5u, pr)});
        joined.set(0u, coordinate_x * coordinate_y);
        check_scalar(joined.get(0u), argument, X(-2.5_x, pr));
        check_vector(joined, argument, Vector<X>{X(-2.5_x, pr), X(5u, pr)});
        const BoxDomainType subdomain{
            { 3, 5},
            {-1, 1}
        };
        const V restricted = restriction(joined, subdomain);
        ARIADNE_TESTING_EXPECT_EQUAL(restricted.domain(), subdomain);
        check_vector(restricted, argument, Vector<X>{X(-2.5_x, pr), X(5u, pr)});
        const BoxDomainType first_domain{
            {2, 6}
        };
        const BoxDomainType second_domain{
            {-2, 2}
        };
        const V product_model = combine(S::coordinate(first_domain, 0u, _properties),
                                        S::coordinate(second_domain, 0u, _properties));
        ARIADNE_TESTING_EXPECT_EQUAL(product_model.domain(), domain);
        check_vector(product_model, argument, argument);
    }

    //! \brief Qualify vector domain operations and every Cartesian-product component.
    void test_physical_vector_partition() {
        const auto pr = _precision;
        const BoxDomainType first_domain{
            {2, 6}
        };
        const BoxDomainType second_domain{
            {-1, 1}
        };
        const BoxDomainType domain{
            { 2, 6},
            {-1, 1}
        };
        const BoxDomainType lower_domain{
            { 2, 4},
            {-1, 1}
        };
        const BoxDomainType upper_domain{
            { 4, 6},
            {-1, 1}
        };
        const auto x = S::coordinate(domain, 0u, _properties);
        const auto y = S::coordinate(domain, 1u, _properties);
        const S scalar = x * y;
        const V vector_model = join(x, scalar);
        const Vector<X> sample{X(5u, pr), X(-0.5_x, pr)};
        const auto children = split(vector_model, 0u);
        ARIADNE_TESTING_EXPECT_EQUAL(children.first.domain(), lower_domain);
        ARIADNE_TESTING_EXPECT_EQUAL(children.second.domain(), upper_domain);
        check_vector(children.first, Vector<X>{X(3u, pr), X(-0.5_x, pr)},
                     Vector<X>{X(3u, pr), X(-1.5_x, pr)});
        check_vector(children.second, sample, Vector<X>{X(5u, pr), X(-2.5_x, pr)});
        const V restricted = restriction(vector_model, upper_domain);
        ARIADNE_TESTING_EXPECT_EQUAL(restricted.domain(), upper_domain);
        check_vector(restricted, sample, Vector<X>{X(5u, pr), X(-2.5_x, pr)});
        const V fixed = partial_evaluate(vector_model, 1u, X(-0.5_x, pr));
        ARIADNE_TESTING_EXPECT_EQUAL(fixed.domain(), first_domain);
        check_vector(fixed, Vector<X>{X(5u, pr)}, Vector<X>{X(5u, pr), X(-2.5_x, pr)});

        const V anchored = antiderivative(vector_model, 0u, X(4u, pr));
        const V unanchored = antiderivative(vector_model, 0u);
        const Vector<X> anchor_point{X(4u, pr), X(-0.5_x, pr)};
        const Vector<X> primitive_value{X(4.5_x, pr), X(-2.25_x, pr)};
        check_vector(anchored, sample, primitive_value);
        check_vector(anchored, anchor_point, Vector<X>{X(0u, pr), X(0u, pr)});
        check_vector(unanchored, sample, primitive_value);
        check_vector(unanchored, anchor_point, Vector<X>{X(0u, pr), X(0u, pr)});

        const BoxDomainType before{
            {10, 12}
        };
        const BoxDomainType after{
            {7, 9}
        };
        const BoxDomainType embedded_domain{
            {10, 12},
            { 2,  6},
            {-1,  1},
            { 7,  9}
        };
        const Vector<X> extended{X(11u, pr), X(5u, pr), X(-0.5_x, pr), X(8u, pr)};
        const S embedded_scalar = embed(before, scalar, after);
        const V embedded_vector = embed(before, vector_model, after);
        ARIADNE_TESTING_EXPECT_EQUAL(embedded_scalar.domain(), embedded_domain);
        ARIADNE_TESTING_EXPECT_EQUAL(embedded_vector.domain(), embedded_domain);
        check_scalar(embedded_scalar, extended, X(-2.5_x, pr));
        check_vector(embedded_vector, extended, Vector<X>{X(5u, pr), X(-2.5_x, pr)});

        const S first = S::coordinate(first_domain, 0u, _properties);
        const S second = S::coordinate(second_domain, 0u, _properties);
        const V first_pair = join(first, first);
        const V second_pair = join(second, second);
        const auto verify_product = [&](const V& candidate, const Vector<X>& expected) {
            ARIADNE_TESTING_EXPECT_EQUAL(candidate.domain(), domain);
            ARIADNE_TESTING_EXPECT_EQUAL(candidate.result_size(), expected.size());
            check_vector(candidate, sample, expected);
        };
        verify_product(combine(first, second), Vector<X>{X(5u, pr), X(-0.5_x, pr)});
        verify_product(combine(first, second_pair), Vector<X>{X(5u, pr), X(-0.5_x, pr), X(-0.5_x, pr)});
        verify_product(combine(first_pair, second), Vector<X>{X(5u, pr), X(5u, pr), X(-0.5_x, pr)});
        verify_product(combine(first_pair, second_pair), Vector<X>{X(5u, pr), X(5u, pr), X(-0.5_x, pr), X(-0.5_x, pr)});
    }

    //! \brief Qualify ordinary elementary operations with a nonzero uniform error.
    void test_physical_elementary_enclosures() {
        using F = typename S::ModelType::RawFloatType;
        const auto pr = _precision;
        const BoxDomainType domain{
            {2, 6}
        };
        auto x = S::coordinate(domain, 0u, _properties);
        x.set_properties(GradedSweeper<F>(pr, 2u));
        S centered = (x - X(4u, pr)) / X(8u, pr);
        S positive = centered + X(1u, pr);
        const typename S::ErrorType remainder(F(0.015625_x, pr));
        centered.set_error(remainder);
        positive.set_error(remainder);
        const auto verify = [&](auto operation, const S& input, const X& offset) {
            const S result = operation(input);
            ARIADNE_TESTING_EXPECT_EQUAL(result.domain(), domain);
            ARIADNE_TESTING_EXPECT_EQUAL(result.precision(), pr);
            const auto check_at = [&](Int sample, ExactDouble lo, ExactDouble hi) {
                const X reference = operation(offset + X(lo, hi, pr));
                check_scalar(result, Vector<X>{X(sample, pr)}, reference);
            };
            check_at(3, -0.140625_x, -0.109375_x);
            check_at(4, -0.015625_x, 0.015625_x);
            check_at(5, 0.109375_x, 0.140625_x);
            ARIADNE_TESTING_EXPECT_EQUAL(input.error().raw(), remainder.raw());
        };
        const X zero(0u, pr), one(1u, pr);
        verify([](const auto& a) { return sqr(a); }, centered, zero);
        verify([](const auto& a) { return rec(a); }, positive, one);
        verify([](const auto& a) { return exp(a); }, centered, zero);
        verify([](const auto& a) { return log(a); }, positive, one);
        verify([](const auto& a) { return sqrt(a); }, positive, one);
        verify([](const auto& a) { return sin(a); }, centered, zero);
        verify([](const auto& a) { return cos(a); }, centered, zero);
        verify([](const auto& a) { return tan(a); }, centered, zero);
        verify([](const auto& a) { return tanh(a); }, centered, zero);
    }

    //! \brief Qualify ordinary inverse circular functions and activation enclosures.
    void test_physical_inverse_and_activation_enclosures() {
        using F = typename S::ModelType::RawFloatType;
        const auto pr = _precision;
        const BoxDomainType domain{
            {2, 6}
        };
        const Sweeper<F> properties = GradedSweeper<F>(pr, 2u);
        const auto x = S::coordinate(domain, 0u, properties);
        S interior = (x - X(4u, pr)) / X(8u, pr);
        const S unit = (x - X(4u, pr)) / X(2u, pr);
        const typename S::ErrorType remainder(F(0.015625_x, pr));
        interior.set_error(remainder);
        const auto verify = [&](auto operation) {
            const S result = operation(interior);
            ARIADNE_TESTING_EXPECT_EQUAL(result.domain(), domain);
            ARIADNE_TESTING_EXPECT_EQUAL(result.precision(), pr);
            check_scalar(result, Vector<X>{X(3u, pr)}, operation(X(-0.140625_x, -0.109375_x, pr)));
            check_scalar(result, Vector<X>{X(4u, pr)}, operation(X(-0.015625_x, 0.015625_x, pr)));
            check_scalar(result, Vector<X>{X(5u, pr)}, operation(X(0.109375_x, 0.140625_x, pr)));
            ARIADNE_TESTING_EXPECT_EQUAL(interior.error().raw(), remainder.raw());
        };
        const auto arcsine = [](const auto& a) { return asin(a); };
        const auto arccosine = [](const auto& a) { return acos(a); };
        verify(arcsine);
        verify(arccosine);
        verify([](const auto& a) { return atan(a); });
        verify([](const auto& a) { return sigmoid(a); });
        verify([](const auto& a) { return softplus(a); });
        const auto verify_closed_domain = [&](auto operation) {
            const S result = operation(unit);
            ARIADNE_TESTING_EXPECT_EQUAL(result.domain(), domain);
            ARIADNE_TESTING_EXPECT_EQUAL(result.precision(), pr);
            check_scalar(result, Vector<X>{X(2u, pr)}, operation(X(-1, pr)));
            check_scalar(result, Vector<X>{X(4u, pr)}, operation(X(0u, pr)));
            check_scalar(result, Vector<X>{X(6u, pr)}, operation(X(1u, pr)));
            ARIADNE_TESTING_EXPECT_EXCEPTION(operation(unit + X(0.125_x, pr)));
        };
        verify_closed_domain(arcsine);
        verify_closed_domain(arccosine);
        ARIADNE_TESTING_EXPECT_EQUAL(unit.error().raw(), F(0u, pr));
    }

    //! \brief Test checked composition and calculus with exact polynomial inputs.
    void test_composition_and_calculus() {
        static_assert(PolynomialFunctionModelCalculus<S, V>);
        const auto pr = _precision;
        const BoxDomainType domain{
            { 2, 6},
            {-2, 2}
        };
        const BoxDomainType outer_domain{
            { 0, 8},
            {-4, 4}
        };
        const Vector<X> argument{X(5u, pr), X(-0.5_x, pr)};
        const auto coordinate_x = S::coordinate(domain, 0u, _properties);
        const auto coordinate_y = S::coordinate(domain, 1u, _properties);
        const auto outer_x = S::coordinate(outer_domain, 0u, _properties);
        const auto outer_y = S::coordinate(outer_domain, 1u, _properties);
        const V inner = join(coordinate_x, coordinate_y / X(2u, pr));
        check_scalar(compose(outer_x * outer_y, inner), argument, X(-1.25_x, pr));
        check_vector(compose(V::identity(outer_domain, _properties), inner),
                     argument, Vector<X>{X(5u, pr), X(-0.25_x, pr)});
        const V outside = join(coordinate_x + X(10u, pr), coordinate_y);
        ARIADNE_TESTING_EXPECT_EXCEPTION(compose(outer_x, outside));
        check_scalar(derivative(coordinate_x * coordinate_x, 0u), argument, X(10u, pr));
        check_vector(derivative(join(coordinate_x, coordinate_x * coordinate_y), 0u),
                     argument, Vector<X>{X(1u, pr), X(-0.5_x, pr)});
        check_scalar(checked_derivative(coordinate_x * coordinate_x, 0u), argument, X(10u, pr));
        check_vector(checked_derivative(join(coordinate_x, coordinate_x * coordinate_y), 0u),
                     argument, Vector<X>{X(1u, pr), X(-0.5_x, pr)});
        S uncertain = coordinate_x * coordinate_x;
        using Raw = typename S::ModelType::RawFloatType;
        uncertain.set_error(typename S::ErrorType(Raw(0.125_x, pr)));
        ARIADNE_TESTING_EXPECT_EXCEPTION(checked_derivative(uncertain, 0u));
        check_scalar(polynomial_derivative(uncertain, 0u), argument, X(10u, pr));
        const V uncertain_vector = join(coordinate_x, uncertain);
        ARIADNE_TESTING_EXPECT_EXCEPTION(checked_derivative(uncertain_vector, 0u));
        check_vector(polynomial_derivative(uncertain_vector, 0u), argument, Vector<X>{X(1u, pr), X(10u, pr)});
        ARIADNE_TESTING_EXPECT_EQUAL(uncertain.error().raw(), Raw(0.125_x, pr));
        ARIADNE_TESTING_EXPECT_EXCEPTION(checked_derivative(coordinate_x, 2u));
        ARIADNE_TESTING_EXPECT_EXCEPTION(polynomial_derivative(uncertain_vector, 2u));
        const BoxDomainType degenerate_domain{
            { 2, 2},
            {-2, 2}
        };
        const S degenerate = S::constant(degenerate_domain, X(2u, pr), _properties);
        ARIADNE_TESTING_EXPECT_EXCEPTION(checked_derivative(degenerate, 0u));
        ARIADNE_TESTING_EXPECT_EXCEPTION(polynomial_derivative(degenerate, 0u));
        const S primitive = antiderivative(coordinate_x, 0u, X(4u, pr));
        check_scalar(primitive, argument, X(4.5_x, pr));
        check_scalar(primitive, Vector<X>{X(4u, pr), X(-0.5_x, pr)}, X(0u, pr));
    }

    //! \brief Test compatible factory creation without choosing a concrete factory type.
    void test_factory_creation() {
        static_assert(PolynomialFunctionModelCreation<S, V>);
        const auto pr = _precision;
        const BoxDomainType domain{
            { 2, 6},
            {-2, 2}
        };
        const Vector<X> argument{X(5u, pr), X(-0.5_x, pr)};
        const auto prototype = S::coordinate(domain, 0u, _properties);
        auto creator = factory(prototype);
        const S zero_model = creator.create_zero();
        const S constant_model = creator.create_constant(typename S::GenericNumericType(3));
        const V identity = creator.create_identity();
        const V zeros = factory(identity).create_zeros(3u);
        ARIADNE_TESTING_EXPECT_EQUAL(zero_model.domain(), domain);
        ARIADNE_TESTING_EXPECT_EQUAL(zero_model.precision(), pr);
        ARIADNE_TESTING_EXPECT_EQUAL(zeros.domain(), domain);
        ARIADNE_TESTING_EXPECT_EQUAL(zeros.result_size(), 3u);
        check_scalar(zero_model, argument, X(0u, pr));
        check_scalar(constant_model, argument, X(3u, pr));
        check_vector(identity, argument, argument);
        check_vector(zeros, argument, Vector<X>(3u, X(0u, pr)));
    }

    //! \brief Check the native Jacobian on a rectangular, anisotropic physical domain.
    void test_physical_jacobian() {
        static_assert(PolynomialFunctionModelJacobian<V>);
        const auto pr = _precision;
        const BoxDomainType domain{
            { 2, 6},
            {-1, 1}
        };
        const auto coordinate_x = S::coordinate(domain, 0u, _properties);
        const auto coordinate_y = S::coordinate(domain, 1u, _properties);
        const V vector_model = join(join(sqr(coordinate_x) + coordinate_y,
                                         coordinate_x * coordinate_y),
                                    coordinate_y);
        const Vector<X> argument{X(5u, pr), X(-0.5_x, pr)};
        const auto actual_jacobian = vector_model.jacobian(argument);
        ARIADNE_TESTING_EXPECT_EQUAL(actual_jacobian.row_size(), 3u);
        ARIADNE_TESTING_EXPECT_EQUAL(actual_jacobian.column_size(), 2u);
        ARIADNE_TESTING_PROVE(refines(X(10u, pr), actual_jacobian[0][0]));
        ARIADNE_TESTING_PROVE(refines(X(1u, pr), actual_jacobian[0][1]));
        ARIADNE_TESTING_PROVE(refines(X(-0.5_x, pr), actual_jacobian[1][0]));
        ARIADNE_TESTING_PROVE(refines(X(5u, pr), actual_jacobian[1][1]));
        ARIADNE_TESTING_PROVE(refines(X(0u, pr), actual_jacobian[2][0]));
        ARIADNE_TESTING_PROVE(refines(X(1u, pr), actual_jacobian[2][1]));
        const auto checked = vector_model.checked_jacobian(argument);
        for (SizeType i = 0u; i != checked.row_size(); ++i) {
            for (SizeType j = 0u; j != checked.column_size(); ++j) {
                ARIADNE_TESTING_EXPECT_SAME(checked[i][j], actual_jacobian[i][j]);
            }
        }
        S scalar = sqr(coordinate_x) + coordinate_y;
        const auto scalar_gradient = scalar.checked_gradient(argument);
        ARIADNE_TESTING_PROVE(refines(X(10u, pr), scalar_gradient[0u]));
        ARIADNE_TESTING_PROVE(refines(X(1u, pr), scalar_gradient[1u]));
        using Raw = typename S::ModelType::RawFloatType;
        scalar.set_error(typename S::ErrorType(Raw(0.125_x, pr)));
        const V uncertain = join(scalar, coordinate_y);
        ARIADNE_TESTING_EXPECT_EXCEPTION(scalar.checked_gradient(argument));
        ARIADNE_TESTING_EXPECT_EXCEPTION(uncertain.checked_jacobian(argument));
        const auto weak = uncertain.polynomial_jacobian(argument);
        ARIADNE_TESTING_PROVE(refines(X(10u, pr), weak[0][0]));
        ARIADNE_TESTING_PROVE(refines(X(1u, pr), weak[0][1]));
        const Vector<X> outside{X(7u, pr), X(0u, pr)};
        ARIADNE_TESTING_EXPECT_EXCEPTION(scalar.polynomial_gradient(outside));
        ARIADNE_TESTING_EXPECT_EXCEPTION(vector_model.checked_jacobian(outside));
    }

    //! \brief Preserve values through generic functions, model handles and factory conversion.
    void test_function_conversion() {
        using P = typename S::Paradigm;
        using PRE = typename S::ErrorPrecisionType;
        using SF = ScalarMultivariateFunction<P>;
        using VF = VectorMultivariateFunction<P>;
        using SM = ScalarMultivariateFunctionModel<P, PR, PRE>;
        using VM = VectorMultivariateFunctionModel<P, PR, PRE>;
        static_assert(PolynomialFunctionModelConversion<S, V, SF, VF, SM, VM>);
        const auto pr = _precision;
        const BoxDomainType domain{
            { 2, 6},
            {-1, 1}
        };
        const auto coordinate_x = S::coordinate(domain, 0u, _properties);
        const auto coordinate_y = S::coordinate(domain, 1u, _properties);
        const S scalar_model = coordinate_x * coordinate_y + X(2u, pr);
        const V vector_model = join(scalar_model, coordinate_x);
        const SF generic_scalar = scalar_model;
        const VF generic_vector = vector_model;
        const SM erased_scalar = scalar_model;
        const VM erased_vector = vector_model;
        ARIADNE_TESTING_EXPECT_EQUAL(erased_scalar.domain(), domain);
        ARIADNE_TESTING_EXPECT_EQUAL(erased_vector.domain(), domain);
        ARIADNE_TESTING_EXPECT_EQUAL(erased_vector.result_size(), 2u);
        const S rebuilt_scalar = factory(scalar_model).create(generic_scalar);
        const V rebuilt_vector = factory(vector_model).create(generic_vector);
        ARIADNE_TESTING_EXPECT_EQUAL(rebuilt_scalar.domain(), domain);
        ARIADNE_TESTING_EXPECT_EQUAL(rebuilt_vector.domain(), domain);
        for (const auto& argument: {
                 Vector<X>{X(5u, pr), X(-0.5_x, pr)},
                 Vector<X>{X(3u, pr),  X(0.5_x, pr)}
        }) {
            const X expected = X(2u, pr) + argument[0] * argument[1];
            ARIADNE_TESTING_PROVE(refines(expected, generic_scalar(argument)));
            ARIADNE_TESTING_PROVE(refines(expected, evaluate(erased_scalar, argument)));
            const auto generic_values = generic_vector(argument);
            const auto erased_values = evaluate(erased_vector, argument);
            ARIADNE_TESTING_EXPECT_EQUAL(generic_values.size(), 2u);
            ARIADNE_TESTING_EXPECT_EQUAL(erased_values.size(), 2u);
            ARIADNE_TESTING_PROVE(refines(expected, generic_values[0]));
            ARIADNE_TESTING_PROVE(refines(argument[0], generic_values[1]));
            ARIADNE_TESTING_PROVE(refines(expected, erased_values[0]));
            ARIADNE_TESTING_PROVE(refines(argument[0], erased_values[1]));
            check_scalar(rebuilt_scalar, argument, expected);
            check_vector(rebuilt_vector, argument, Vector<X>{expected, argument[0]});
        }
    }

    //! \brief Verify independent vector constants and explicit factory domains.
    void test_factory_domains() {
        static_assert(PolynomialFunctionModelFactoryDomains<S, V>);
        using GN = typename S::GenericNumericType;
        const auto pr = _precision;
        const BoxDomainType domain{
            { 2, 6},
            {-1, 1}
        };
        const BoxDomainType other_domain{
            {-4, -2},
            { 8, 12}
        };
        const auto prototype = S::coordinate(domain, 0u, _properties);
        auto creator = factory(prototype);
        const V identity = creator.create_identity();
        auto vector_creator = factory(identity);
        const Vector<GN> values{GN(3), GN(-2), GN(5)};
        const Vector<X> expected{X(3u, pr), X(-2, pr), X(5u, pr)};
        const Vector<X> original_argument{X(5u, pr), X(-0.5_x, pr)};
        const Vector<X> other_argument{X(-3, pr), X(10u, pr)};
        const V original_constants = creator.create_constants(values);
        const V new_constants = vector_creator.create_constants(other_domain, values);
        const S new_zero = creator.create_zero(other_domain);
        const S new_constant = creator.create_constant(other_domain, GN(-2));
        const V new_zeros = vector_creator.create_zeros(other_domain, 3u);
        const V new_identity = creator.create_identity(other_domain);
        ARIADNE_TESTING_EXPECT_EQUAL(original_constants.domain(), domain);
        ARIADNE_TESTING_EXPECT_EQUAL(new_constants.domain(), other_domain);
        ARIADNE_TESTING_EXPECT_EQUAL(new_zero.domain(), other_domain);
        ARIADNE_TESTING_EXPECT_EQUAL(new_constant.domain(), other_domain);
        ARIADNE_TESTING_EXPECT_EQUAL(new_zeros.domain(), other_domain);
        ARIADNE_TESTING_EXPECT_EQUAL(new_identity.domain(), other_domain);
        ARIADNE_TESTING_EXPECT_EQUAL(new_constant.precision(), pr);
        check_vector(original_constants, original_argument, expected);
        check_vector(new_constants, other_argument, expected);
        check_scalar(new_zero, other_argument, X(0u, pr));
        check_scalar(new_constant, other_argument, X(-2, pr));
        check_vector(new_zeros, other_argument, Vector<X>(3u, X(0u, pr)));
        check_vector(new_identity, other_argument, other_argument);
        ARIADNE_TESTING_EXPECT_EQUAL(prototype.domain(), domain);
        check_scalar(prototype, original_argument, X(5u, pr));
    }

    //! \brief Verify physical-domain preservation by generic function patches.
    void test_patch_conversion() {
        using P = typename S::Paradigm;
        using SP = ScalarMultivariateFunctionPatch<P>;
        using VP = VectorMultivariateFunctionPatch<P>;
        static_assert(PolynomialFunctionModelPatchConversion<S, V, SP, VP>);
        const auto pr = _precision;
        const BoxDomainType domain{
            { 2, 6},
            {-1, 1}
        };
        const auto coordinate_x = S::coordinate(domain, 0u, _properties);
        const auto coordinate_y = S::coordinate(domain, 1u, _properties);
        const S scalar_model = coordinate_x * coordinate_y + X(2u, pr);
        const V vector_model = join(scalar_model, coordinate_y);
        const SP scalar_patch = scalar_model;
        const VP vector_patch = vector_model;
        ARIADNE_TESTING_EXPECT_EQUAL(scalar_patch.domain(), domain);
        ARIADNE_TESTING_EXPECT_EQUAL(vector_patch.domain(), domain);
        ARIADNE_TESTING_EXPECT_EQUAL(vector_patch.result_size(), 2u);
        const ScalarMultivariateFunction<P> generic_scalar = scalar_patch;
        const VectorMultivariateFunction<P> generic_vector = vector_patch;
        const BoxDomainType subdomain{
            {     3,     5},
            {-0.5_x, 0.5_x}
        };
        const S rebuilt_scalar = factory(scalar_model).create(subdomain, generic_scalar);
        const V rebuilt_vector = factory(vector_model).create(subdomain, generic_vector);
        ARIADNE_TESTING_EXPECT_EQUAL(rebuilt_scalar.domain(), subdomain);
        ARIADNE_TESTING_EXPECT_EQUAL(rebuilt_vector.domain(), subdomain);
        for (const auto& argument: {
                 Vector<X>{X(5u, pr), X(-0.5_x, pr)},
                 Vector<X>{X(3u, pr),  X(0.5_x, pr)}
        }) {
            const X expected = X(2u, pr) + argument[0u] * argument[1u];
            ARIADNE_TESTING_PROVE(refines(expected, evaluate(scalar_patch, argument)));
            const auto actual = evaluate(vector_patch, argument);
            ARIADNE_TESTING_EXPECT_EQUAL(actual.size(), 2u);
            ARIADNE_TESTING_PROVE(refines(expected, actual[0u]));
            ARIADNE_TESTING_PROVE(refines(argument[1u], actual[1u]));
            check_scalar(rebuilt_scalar, argument, expected);
            check_vector(rebuilt_vector, argument, Vector<X>{expected, argument[1u]});
        }
    }

    //! \brief Check direct factory coordinates, half-open projections and numeric precision.
    void test_direct_factory() {
        const auto pr = _precision;
        const BoxDomainType domain{
            { 2,  6},
            {-1,  1},
            { 8, 12}
        };
        using F = typename decltype(factory(S::zero(domain, _properties)))::FactoryType;
        static_assert(PolynomialFunctionModelDirectFactory<F, S, V>);
        using GN = typename S::GenericNumericType;
        const F direct_factory(_properties);
        const Range indices(1u, 3u);
        const Vector<X> argument{X(5u, pr), X(-0.5_x, pr), X(9u, pr)};
        const Vector<X> projected_argument{argument[1u], argument[2u]};
        const S coordinate_model = direct_factory.create_coordinate(domain, 2u);
        const V projection_model = direct_factory.create_projection(domain, indices);
        ARIADNE_TESTING_EXPECT_EQUAL(coordinate_model.domain(), domain);
        ARIADNE_TESTING_EXPECT_EQUAL(projection_model.domain(), domain);
        ARIADNE_TESTING_EXPECT_EQUAL(projection_model.argument_size(), 3u);
        ARIADNE_TESTING_EXPECT_EQUAL(projection_model.result_size(), 2u);
        check_scalar(coordinate_model, argument, X(9u, pr));
        check_scalar(S::projection(domain, 2u, _properties), argument, X(9u, pr));
        check_vector(projection_model, argument, projected_argument);
        check_vector(S::projection(domain, indices, _properties), argument, projected_argument);
        check_vector(V::projection(domain, indices, _properties), argument, projected_argument);
        const IntervalDomainType interval(8, 12);
        const S identity_model = direct_factory.create_identity(interval);
        const BoxDomainType identity_domain{
            {8, 12}
        };
        ARIADNE_TESTING_EXPECT_EQUAL(identity_model.domain(), identity_domain);
        check_scalar(identity_model, Vector<X>{X(9u, pr)}, X(9u, pr));
        const auto number = direct_factory.create_number(GN(3));
        ARIADNE_TESTING_EXPECT_EQUAL(number.precision(), pr);
        ARIADNE_TESTING_PROVE(refines(X(3u, pr), number));
        ARIADNE_TESTING_PROVE(refines(number, X(3u, pr)));
    }

    //! \brief Check the normalized model bridge including a nonzero uniform remainder.
    void test_normalized_representation() {
        using M = typename S::ModelType;
        using F = typename M::RawFloatType;
        using E = typename M::ErrorType;
        static_assert(PolynomialFunctionModelNormalizedRepresentation<S, V, M>);
        const auto pr = _precision;
        const BoxDomainType domain{
            { 2, 6},
            {-1, 1}
        };
        const auto normalized_x = M::coordinate(2u, 0u, _properties);
        const auto normalized_y = M::coordinate(2u, 1u, _properties);
        M normalized = normalized_x * normalized_y + X(2u, pr);
        normalized.set_error(E(F(0.125_x, pr)));
        S scalar_patch(domain, normalized);
        const V vector_patch(domain, Vector<M>{normalized, normalized_y});
        ARIADNE_TESTING_EXPECT_EQUAL(scalar_patch.domain(), domain);
        ARIADNE_TESTING_EXPECT_EQUAL(vector_patch.domain(), domain);
        ARIADNE_TESTING_EXPECT_EQUAL(vector_patch.models().size(), 2u);
        const Vector<X> argument{X(5u, pr), X(-0.5_x, pr)};
        const Vector<X> normalized_argument{X(0.5_x, pr), X(-0.5_x, pr)};
        const X expected(1.625_x, 1.875_x, pr);
        check_scalar(scalar_patch, argument, expected);
        check_vector(vector_patch, argument, Vector<X>{expected, X(-0.5_x, pr)});
        ARIADNE_TESTING_PROVE(refines(expected, evaluate(scalar_patch.model(), normalized_argument)));
        ARIADNE_TESTING_PROVE(refines(expected, evaluate(vector_patch.model(0u), normalized_argument)));
        ARIADNE_TESTING_PROVE(refines(X(-0.5_x, pr), evaluate(vector_patch.model(1u), normalized_argument)));
        check_scalar(scalar_patch, Vector<X>{X(5u, pr), X(0.5_x, pr)},
                     X(2.125_x, 2.375_x, pr));
        // Mutating the patch's native model changes its enclosure, not the source or vector copy.
        scalar_patch.model().set_error(E(F(0.25_x, pr)));
        check_scalar(scalar_patch, argument, X(1.5_x, 2u, pr));
        ARIADNE_TESTING_PROVE(refines(evaluate(normalized, normalized_argument), expected));
        ARIADNE_TESTING_PROVE(refines(evaluate(vector_patch.model(0u), normalized_argument), expected));
        ARIADNE_TESTING_PROVE(refines(evaluate(scalar_patch, argument), X(1.5_x, 2u, pr)));
    }

    //! \brief Check physical-coordinate polynomial exports with distinct component remainders.
    void test_polynomial_export() {
        static_assert(PolynomialFunctionModelPolynomialExport<S, V>);
        using M = typename S::ModelType;
        using F = typename M::RawFloatType;
        using E = typename M::ErrorType;
        const auto pr = _precision;
        const BoxDomainType domain{
            { 2, 6},
            {-1, 1}
        };
        const auto coordinate_x = S::coordinate(domain, 0u, _properties);
        const auto coordinate_y = S::coordinate(domain, 1u, _properties);
        S scalar_model = coordinate_x * coordinate_y + X(2u, pr);
        S second_model = coordinate_x - coordinate_y;
        scalar_model.set_error(E(F(0.125_x, pr)));
        second_model.set_error(E(F(0.25_x, pr)));
        const V vector_model = join(scalar_model, second_model);
        const auto scalar_polynomial = scalar_model.polynomial();
        const auto vector_polynomials = vector_model.polynomials();
        ARIADNE_TESTING_EXPECT_EQUAL(vector_polynomials.size(), 2u);
        ARIADNE_TESTING_EXPECT_EQUAL(scalar_polynomial.argument_size(), 2u);
        for (const auto& argument: {
                 Vector<X>{X(5u, pr), X(-0.5_x, pr)},
                 Vector<X>{X(3u, pr),  X(0.5_x, pr)},
                 Vector<X>{X(6u, pr),     X(1u, pr)}
        }) {
            const X first_value = X(2u, pr) + argument[0u] * argument[1u];
            const X second_value = argument[0u] - argument[1u];
            const X first_expected = first_value + X(-0.125_x, 0.125_x, pr);
            const X second_expected = second_value + X(-0.25_x, 0.25_x, pr);
            const auto first_export = evaluate(scalar_polynomial, argument);
            const auto vector_first = evaluate(vector_polynomials[0u], argument);
            const auto vector_second = evaluate(vector_polynomials[1u], argument);
            ARIADNE_TESTING_PROVE(refines(first_expected, first_export));
            ARIADNE_TESTING_PROVE(refines(first_expected, vector_first));
            ARIADNE_TESTING_PROVE(refines(second_expected, vector_second));
            // Reject vacuous enclosures without prescribing an identical rounding path.
            ARIADNE_TESTING_PROVE(refines(first_export, first_value + X(-0.5_x, 0.5_x, pr)));
            ARIADNE_TESTING_PROVE(refines(vector_first, first_value + X(-0.5_x, 0.5_x, pr)));
            ARIADNE_TESTING_PROVE(refines(vector_second, second_value + X(-0.5_x, 0.5_x, pr)));
        }
    }

    //! \brief Named generic exports preserve component errors and are independent of later edits.
    void test_named_generic_export() {
        using P = typename S::Paradigm;
        using SF = ScalarMultivariateFunction<P>;
        using VF = VectorMultivariateFunction<P>;
        using M = typename S::ModelType;
        using F = typename M::RawFloatType;
        using E = typename M::ErrorType;
        static_assert(PolynomialFunctionModelGenericExport<S, V, SF, VF>);
        const auto pr = _precision;
        const BoxDomainType domain{
            { 2, 6},
            {-1, 1}
        };
        S first = S::coordinate(domain, 0u, _properties);
        S second = S::coordinate(domain, 1u, _properties);
        first.set_error(E(F(0.125_x, pr)));
        second.set_error(E(F(0.25_x, pr)));
        V vector_model = join(first, second);
        const SF scalar_function = first.function();
        const SF scalar_generic = first.generic();
        const VF vector_function = vector_model.function();
        const VF vector_generic = vector_model.generic();
        first = S::zero(domain, _properties);
        vector_model.set(1u, first);
        for (const auto& argument: {
                 Vector<X>{X(5u, pr), X(-0.5_x, pr)},
                 Vector<X>{X(3u, pr),  X(0.5_x, pr)}
        }) {
            const X first_expected = argument[0u] + X(-0.125_x, 0.125_x, pr);
            const X second_expected = argument[1u] + X(-0.25_x, 0.25_x, pr);
            for (const auto& exported: {scalar_function, scalar_generic}) {
                const auto actual = exported(argument);
                ARIADNE_TESTING_PROVE(refines(first_expected, actual));
                ARIADNE_TESTING_PROVE(refines(actual, first_expected));
            }
            for (const auto& exported: {vector_function, vector_generic}) {
                const auto actual = exported(argument);
                ARIADNE_TESTING_EXPECT_EQUAL(actual.size(), 2u);
                ARIADNE_TESTING_PROVE(refines(first_expected, actual[0u]));
                ARIADNE_TESTING_PROVE(refines(actual[0u], first_expected));
                ARIADNE_TESTING_PROVE(refines(second_expected, actual[1u]));
                ARIADNE_TESTING_PROVE(refines(actual[1u], second_expected));
            }
        }
    }

    //! \brief Preserve coefficient uncertainty and independent component remainders on a physical box.
    void test_physical_coefficient_uncertainty() {
        static_assert(PolynomialScalarFunctionModel<S>);
        static_assert(PolynomialVectorFunctionModel<V, S>);
        using M = typename S::ModelType;
        using F = typename M::RawFloatType;
        using E = typename M::ErrorType;
        using R = typename S::RangeType;
        const auto pr = _precision;
        const BoxDomainType domain{
            { 2, 6},
            {-1, 1}
        };
        const S coordinate_x = S::coordinate(domain, 0u, _properties);
        S second = S::coordinate(domain, 1u, _properties);
        const S uncertain_constant = S::constant(domain, X(2u, 3u, pr), _properties);
        S first = uncertain_constant * (coordinate_x - X(4u, pr)) + X(1u, pr);
        const Vector<X> positive{X(5u, pr), X(-0.5_x, pr)};
        const Vector<X> negative{X(3u, pr), X(0.5_x, pr)};
        const Vector<X> argument_box{X(3u, 5u, pr), X(-0.5_x, 0.5_x, pr)};
        check_scalar(first, positive, X(3u, 4u, pr));
        check_scalar(first, negative, X(-2, -1, pr));
        first.set_error(first.error() + E(F(0.125_x, pr)));
        second.set_error(second.error() + E(F(0.25_x, pr)));
        const V vector_model = join(first, second);
        ARIADNE_TESTING_EXPECT_EQUAL(first.domain(), domain);
        ARIADNE_TESTING_EXPECT_EQUAL(vector_model.domain(), domain);
        ARIADNE_TESTING_EXPECT_EQUAL(first.precision(), pr);
        ARIADNE_TESTING_EXPECT_EQUAL(vector_model.precision(), pr);
        ARIADNE_TESTING_EXPECT_EQUAL(vector_model.result_size(), 2u);
        const Vector<X> positive_expected{X(2.875_x, 4.125_x, pr), X(-0.75_x, -0.25_x, pr)};
        const Vector<X> negative_expected{X(-2.125_x, -0.875_x, pr), X(0.25_x, 0.75_x, pr)};
        const Vector<X> box_expected{X(-2.125_x, 4.125_x, pr), X(-0.75_x, 0.75_x, pr)};
        check_scalar(first, positive, positive_expected[0u]);
        check_scalar(first, negative, negative_expected[0u]);
        check_vector(vector_model, positive, positive_expected);
        check_vector(vector_model, negative, negative_expected);
        check_vector(vector_model, argument_box, box_expected);
        const auto scalar_box_result = first(argument_box);
        ARIADNE_TESTING_PROVE(refines(box_expected[0u], scalar_box_result));
        const auto vector_box_result = vector_model(argument_box);
        ARIADNE_TESTING_EXPECT_EQUAL(vector_box_result.size(), 2u);
        ARIADNE_TESTING_PROVE(refines(box_expected[0u], vector_box_result[0u]));
        ARIADNE_TESTING_PROVE(refines(box_expected[1u], vector_box_result[1u]));
        // Compare enclosures with their own range type, not the evaluation type.
        const R first_range(-5.125_x, 7.125_x, pr);
        const R second_range(-1.25_x, 1.25_x, pr);
        ARIADNE_TESTING_PROVE(refines(first_range, first.range()));
        const auto vector_range = vector_model.range();
        ARIADNE_TESTING_EXPECT_EQUAL(vector_range.size(), 2u);
        ARIADNE_TESTING_PROVE(refines(first_range, vector_range[0u]));
        ARIADNE_TESTING_PROVE(refines(second_range, vector_range[1u]));
        // Reject uninformative point enclosures while allowing basis-dependent rounding.
        const auto actual_positive = evaluate(vector_model, positive);
        const auto actual_negative = evaluate(vector_model, negative);
        if constexpr (quality == AffineUncertaintyQuality::IndependentBernsteinControls) {
            // On [2,6], [2,3]*(x-4)+1 has the degree-one controls
            // [-5,-3] and [5,7]. Independent controls cannot retain
            // their shared uncertain multiplier. At x=5 and x=3 the
            // exact nonnegative weights are (1/4,3/4) and (3/4,1/4).
            // Include the prescribed uniform remainder exactly once.
            const X left_control(-5, -3, pr);
            const X right_control(5, 7, pr);
            const X quarter(0.25_x, pr);
            const X three_quarters(0.75_x, pr);
            const X remainder(-0.125_x, 0.125_x, pr);
            const X positive_limit = quarter * left_control + three_quarters * right_control + remainder;
            const X negative_limit = three_quarters * left_control + quarter * right_control + remainder;
            ARIADNE_TESTING_PROVE(refines(actual_positive[0u], positive_limit));
            ARIADNE_TESTING_PROVE(refines(actual_negative[0u], negative_limit));
        } else {
            // Preserve the existing single-mode quality requirements.
            ARIADNE_TESTING_PROVE(refines(actual_positive[0u], X(2.5_x, 4.5_x, pr)));
            ARIADNE_TESTING_PROVE(refines(actual_negative[0u], X(-2.5_x, -0.5_x, pr)));
        }
        ARIADNE_TESTING_PROVE(refines(actual_positive[1u], X(-1, 0u, pr)));
        ARIADNE_TESTING_PROVE(refines(actual_negative[1u], X(0u, 1u, pr)));
        const auto errors = vector_model.errors();
        ARIADNE_TESTING_EXPECT_EQUAL(errors.size(), 2u);
        ARIADNE_TESTING_PROVE(errors[0u].raw() >= F(0.125_x, pr));
        ARIADNE_TESTING_PROVE(errors[1u].raw() >= F(0.25_x, pr));
        ARIADNE_TESTING_PROVE(vector_model.error().raw() >= errors[0u].raw());
        ARIADNE_TESTING_PROVE(vector_model.error().raw() >= errors[1u].raw());
        const Vector<X> outside{X(7u, pr), X(0u, pr)};
        ARIADNE_TESTING_EXPECT_EXCEPTION(evaluate(first, outside));
        ARIADNE_TESTING_EXPECT_EXCEPTION(evaluate(vector_model, outside));
    }

    //! \brief Retain coefficient uncertainty and component errors through generic interfaces.
    void test_uncertain_generic_conversion() {
        using P = typename S::Paradigm;
        using PRE = typename S::ErrorPrecisionType;
        using GN = typename S::GenericNumericType;
        using SF = ScalarMultivariateFunction<P>;
        using VF = VectorMultivariateFunction<P>;
        using SM = ScalarMultivariateFunctionModel<P, PR, PRE>;
        using VM = VectorMultivariateFunctionModel<P, PR, PRE>;
        using SP = ScalarMultivariateFunctionPatch<P>;
        using VP = VectorMultivariateFunctionPatch<P>;
        using M = typename S::ModelType;
        using F = typename M::RawFloatType;
        using E = typename M::ErrorType;
        static_assert(PolynomialFunctionModelConversion<S, V, SF, VF, SM, VM>);
        static_assert(PolynomialFunctionModelPatchConversion<S, V, SP, VP>);
        static_assert(PolynomialFunctionModelGenericExport<S, V, SF, VF>);
        const auto pr = _precision;
        const BoxDomainType domain{
            { 2, 6},
            {-1, 1}
        };
        const S coordinate_x = S::coordinate(domain, 0u, _properties);
        S second = S::coordinate(domain, 1u, _properties);
        const S uncertain_constant = S::constant(domain, X(2u, 3u, pr), _properties);
        S first = uncertain_constant * (coordinate_x - X(4u, pr)) + X(1u, pr);
        first.set_error(first.error() + E(F(0.125_x, pr)));
        second.set_error(second.error() + E(F(0.25_x, pr)));
        const V vector_model = join(first, second);
        const SF scalar_function = first.function();
        const VF vector_function = vector_model.function();
        const SM scalar_model = first;
        const VM erased_vector = vector_model;
        const SP scalar_patch = first;
        const VP vector_patch = vector_model;
        ARIADNE_TESTING_EXPECT_EQUAL(scalar_model.domain(), domain);
        ARIADNE_TESTING_EXPECT_EQUAL(erased_vector.domain(), domain);
        ARIADNE_TESTING_EXPECT_EQUAL(scalar_patch.domain(), domain);
        ARIADNE_TESTING_EXPECT_EQUAL(vector_patch.domain(), domain);
        ARIADNE_TESTING_EXPECT_EQUAL(erased_vector.result_size(), 2u);
        ARIADNE_TESTING_EXPECT_EQUAL(vector_patch.result_size(), 2u);
        for (const auto& generic_argument: {
                 Vector<GN>{GN(5), GN(-0.5_x)},
                 Vector<GN>{GN(3),  GN(0.5_x)}
        }) {
            const Vector<X> argument(generic_argument, pr);
            const X first_expected = X(2u, 3u, pr) * (argument[0u] - X(4u, pr)) + X(1u, pr) + X(-0.125_x, 0.125_x, pr);
            const X second_expected = argument[1u] + X(-0.25_x, 0.25_x, pr);
            const auto check_first = [&](const X& actual) {
                ARIADNE_TESTING_PROVE(refines(first_expected, actual));
                ARIADNE_TESTING_PROVE(refines(actual, first_expected + X(-0.5_x, 0.5_x, pr)));
            };
            const auto check_components = [&](const Vector<X>& actual) {
                ARIADNE_TESTING_EXPECT_EQUAL(actual.size(), 2u);
                check_first(actual[0u]);
                ARIADNE_TESTING_PROVE(refines(second_expected, actual[1u]));
                ARIADNE_TESTING_PROVE(refines(actual[1u], second_expected + X(-0.5_x, 0.5_x, pr)));
            };
            // Native numeric arguments through the type-erased handles.
            check_first(scalar_function(argument));
            check_first(evaluate(scalar_model, argument));
            check_first(evaluate(scalar_patch, argument));
            check_components(vector_function(argument));
            check_components(evaluate(erased_vector, argument));
            check_components(evaluate(vector_patch, argument));
            // Exercise the generic Number overloads separately from numeric arguments.
            check_first(X(first(generic_argument), pr));
            check_first(X(scalar_function(generic_argument), pr));
            check_first(X(evaluate(scalar_model, generic_argument), pr));
            check_first(X(evaluate(scalar_patch, generic_argument), pr));
            check_components(Vector<X>(vector_model(generic_argument), pr));
            check_components(Vector<X>(vector_function(generic_argument), pr));
            check_components(Vector<X>(evaluate(erased_vector, generic_argument), pr));
            check_components(Vector<X>(evaluate(vector_patch, generic_argument), pr));
        }
    }

    //! \brief Exercise polymorphic factory dispatch through scalar and vector model interfaces.
    void test_erased_factory() {
        using P = typename S::Paradigm;
        using PRE = typename S::ErrorPrecisionType;
        using GN = typename S::GenericNumericType;
        using SM = ScalarMultivariateFunctionModel<P, PR, PRE>;
        using VM = VectorMultivariateFunctionModel<P, PR, PRE>;
        using SF = ScalarMultivariateFunction<P>;
        using VF = VectorMultivariateFunction<P>;
        using Factory = FunctionModelFactory<P, PR, PRE>;
        const auto pr = _precision;
        const BoxDomainType original_domain{
            { 2, 6},
            {-1, 1}
        };
        const BoxDomainType domain{
            {-4, -2},
            { 8, 12},
            { 1,  3}
        };
        const S scalar_source = S::coordinate(original_domain, 0u, _properties);
        const V vector_source = V::identity(original_domain, _properties);
        const SM erased_scalar = scalar_source;
        const VM erased_vector = vector_source;
        const Factory scalar_factory(static_cast<const typename SM::Interface&>(scalar_source)._factory());
        const Factory vector_factory(static_cast<const typename VM::Interface&>(vector_source)._factory());
        const Vector<X> argument{X(-3, pr), X(10u, pr), X(2u, pr)};
        const auto check_created_scalar = [&](const SM& created, const X& expected) {
            ARIADNE_TESTING_EXPECT_EQUAL(created.domain(), domain);
            ARIADNE_TESTING_EXPECT_EQUAL(created.precision(), pr);
            const auto actual = evaluate(created, argument);
            ARIADNE_TESTING_PROVE(refines(expected, actual));
            ARIADNE_TESTING_PROVE(refines(actual, expected));
        };
        const auto check_created_vector = [&](const VM& created, const Vector<X>& expected) {
            ARIADNE_TESTING_EXPECT_EQUAL(created.domain(), domain);
            ARIADNE_TESTING_EXPECT_EQUAL(created.precision(), pr);
            ARIADNE_TESTING_EXPECT_EQUAL(created.result_size(), expected.size());
            const auto actual = evaluate(created, argument);
            ARIADNE_TESTING_EXPECT_EQUAL(actual.size(), expected.size());
            for (SizeType i = 0u; i != expected.size(); ++i) {
                ARIADNE_TESTING_PROVE(refines(expected[i], actual[i]));
                ARIADNE_TESTING_PROVE(refines(actual[i], expected[i]));
            }
        };
        const Vector<GN> constants{GN(3), GN(-2), GN(5)};
        const Vector<X> expected_constants{X(3u, pr), X(-2, pr), X(5u, pr)};
        const Vector<X> zeros(3u, X(0u, pr));
        const Range indices(1u, 3u);
        check_created_scalar(scalar_factory.create_zero(domain), X(0u, pr));
        check_created_scalar(scalar_factory.create_constant(domain, GN(-2)), X(-2, pr));
        check_created_scalar(vector_factory.create_constant(domain, X(3u, pr)), X(3u, pr));
        check_created_scalar(vector_factory.create_coordinate(domain, 1u), X(10u, pr));
        check_created_vector(scalar_factory.create_zeros(3u, domain), zeros);
        check_created_vector(vector_factory.create_constants(domain, constants), expected_constants);
        check_created_vector(scalar_factory.create_projection(domain, indices),
                             Vector<X>{argument[1u], argument[2u]});
        check_created_vector(vector_factory.create_identity(domain), argument);
        const auto number = scalar_factory.create_number(GN(3));
        ARIADNE_TESTING_EXPECT_EQUAL(number.precision(), pr);
        ARIADNE_TESTING_PROVE(refines(number, X(3u, pr)));
        ARIADNE_TESTING_PROVE(refines(X(3u, pr), number));
        const auto other_number = vector_factory.create(GN(-2));
        ARIADNE_TESTING_EXPECT_EQUAL(other_number.precision(), pr);
        ARIADNE_TESTING_PROVE(refines(other_number, X(-2, pr)));
        ARIADNE_TESTING_PROVE(refines(X(-2, pr), other_number));
        const SF generic_scalar = S::coordinate(domain, 1u, _properties);
        const VF generic_vector = V::identity(domain, _properties);
        check_created_scalar(scalar_factory.create(domain, generic_scalar), X(10u, pr));
        check_created_vector(vector_factory.create(domain, generic_vector), argument);
        // Bound creators obtained from erased handles preserve the original domain.
        const auto scalar_zero = factory(erased_scalar).create_zero();
        const auto vector_zero = factory(erased_vector).create_zeros(3u);
        const Vector<X> original_argument{X(5u, pr), X(0.5_x, pr)};
        ARIADNE_TESTING_EXPECT_EQUAL(scalar_zero.domain(), original_domain);
        ARIADNE_TESTING_EXPECT_EQUAL(vector_zero.domain(), original_domain);
        ARIADNE_TESTING_EXPECT_EQUAL(vector_zero.result_size(), 3u);
        ARIADNE_TESTING_PROVE(refines(evaluate(scalar_zero, original_argument), X(0u, pr)));
        const auto original_zeros = evaluate(vector_zero, original_argument);
        ARIADNE_TESTING_EXPECT_EQUAL(original_zeros.size(), 3u);
        for (SizeType i = 0u; i != original_zeros.size(); ++i) {
            ARIADNE_TESTING_PROVE(refines(original_zeros[i], X(0u, pr)));
        }
        check_created_scalar(factory(erased_scalar).create(domain, generic_scalar), X(10u, pr));
        check_created_vector(factory(erased_vector).create(domain, generic_vector), argument);
        ARIADNE_TESTING_EXPECT_EQUAL(erased_scalar.domain(), original_domain);
        ARIADNE_TESTING_EXPECT_EQUAL(erased_vector.domain(), original_domain);
        ARIADNE_TESTING_EXPECT_EQUAL(erased_vector.result_size(), 2u);
        ARIADNE_TESTING_PROVE(refines(evaluate(erased_scalar, original_argument), X(5u, pr)));
    }
};

} // namespace Ariadne

#endif
