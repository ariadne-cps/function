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

#include "function/polynomial_model_concepts.hpp"
#include "ariadne-testing.hpp"

namespace Ariadne {

//! \brief Common physical-domain tests for scalar and vector function models.
//! \details Neither the normalized coefficients nor the underlying concrete
//! polynomial representation are inspected. The scalar and vector types
//! are provided separately to avoid imposing a specific class hierarchy.
template<class S, class V>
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
        const BoxDomainType domain{{2, 6}, {-2, 2}};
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
        ARIADNE_TESTING_EXPECT_EXCEPTION(evaluate(coordinate_x, (Vector<X>{X(7u, pr), X(0u, pr)})));
    }

    //! \brief Restriction, split and substitution use physical, not normalized, coordinates.
    void test_physical_restriction() {
        static_assert(PolynomialScalarFunctionModel<S>);
        const auto pr = _precision;
        const BoxDomainType domain{{2, 6}, {-2, 2}};
        const BoxDomainType subdomain{{3, 5}, {-1, 1}};
        const auto coordinate_x = S::coordinate(domain, 0u, _properties);
        const auto coordinate_y = S::coordinate(domain, 1u, _properties);
        const S model = coordinate_x * coordinate_y + X(2u, pr);
        const S restricted = restriction(model, subdomain);
        ARIADNE_TESTING_EXPECT_EQUAL(restricted.domain(), subdomain);
        check_scalar(restricted, Vector<X>{X(4u, pr), X(-0.5_x, pr)}, X(0u, pr));
        const auto children = split(model, 0u);
        const BoxDomainType lower_domain{{2, 4}, {-2, 2}};
        const BoxDomainType upper_domain{{4, 6}, {-2, 2}};
        ARIADNE_TESTING_EXPECT_EQUAL(children.first.domain(), lower_domain);
        ARIADNE_TESTING_EXPECT_EQUAL(children.second.domain(), upper_domain);
        check_scalar(children.first, Vector<X>{X(3u, pr), X(-0.5_x, pr)}, X(0.5_x, pr));
        check_scalar(children.second, Vector<X>{X(5u, pr), X(-0.5_x, pr)}, X(-0.5_x, pr));
        const S substituted = partial_evaluate(model, 1u, X(-0.5_x, pr));
        ARIADNE_TESTING_EXPECT_EQUAL(substituted.argument_size(), 1u);
        check_scalar(substituted, Vector<X>{X(5u, pr)}, X(-0.5_x, pr));
        const BoxDomainType outside{{1, 5}, {-1, 1}};
        ARIADNE_TESTING_EXPECT_EXCEPTION(restriction(model, outside));
    }

    //! \brief Check vector construction, component replacement, join and Cartesian product.
    void test_vector_structure() {
        static_assert(PolynomialVectorFunctionModel<V, S>);
        const auto pr = _precision;
        const BoxDomainType domain{{2, 6}, {-2, 2}};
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
        const BoxDomainType subdomain{{3, 5}, {-1, 1}};
        const V restricted = restriction(joined, subdomain);
        ARIADNE_TESTING_EXPECT_EQUAL(restricted.domain(), subdomain);
        check_vector(restricted, argument, Vector<X>{X(-2.5_x, pr), X(5u, pr)});
        const BoxDomainType first_domain{{2, 6}};
        const BoxDomainType second_domain{{-2, 2}};
        const V product_model = combine(S::coordinate(first_domain, 0u, _properties),
                                        S::coordinate(second_domain, 0u, _properties));
        ARIADNE_TESTING_EXPECT_EQUAL(product_model.domain(), domain);
        check_vector(product_model, argument, argument);
    }

    //! \brief Test checked composition and calculus with exact polynomial inputs.
    void test_composition_and_calculus() {
        static_assert(PolynomialFunctionModelCalculus<S, V>);
        const auto pr = _precision;
        const BoxDomainType domain{{2, 6}, {-2, 2}};
        const BoxDomainType outer_domain{{0, 8}, {-4, 4}};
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
        const S primitive = antiderivative(coordinate_x, 0u, X(4u, pr));
        check_scalar(primitive, argument, X(4.5_x, pr));
        check_scalar(primitive, Vector<X>{X(4u, pr), X(-0.5_x, pr)}, X(0u, pr));
    }

    //! \brief Test compatible factory creation without choosing a concrete factory type.
    void test_factory_creation() {
        static_assert(PolynomialFunctionModelCreation<S, V>);
        const auto pr = _precision;
        const BoxDomainType domain{{2, 6}, {-2, 2}};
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
};

} // namespace Ariadne

#endif
