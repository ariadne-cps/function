/***************************************************************************
 *            test_bernstein_model.cpp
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

/** @file test_bernstein_model.cpp
 *  @brief Native Bernstein model storage, chart and uniform remainder.
 */

#include <iostream>
#include <stdexcept>

#include "algebra/algebra.hpp"
#include "function/bernstein_model.hpp"
#include "function/chebyshev_model.hpp"
#include "function/function.hpp"
#include "function/polynomial_model_conversion.hpp"
#include "function/scaled_function_patch.hpp"

#include "ariadne-testing.hpp"

using namespace Ariadne;

class TestBernsteinModel : public Testing::ContextFixture {
  public:
    using ContextFixture::ContextFixture;

    //! \brief Verify the chart, native coefficients and separate remainder in all validated backends.
    void test_native_representation() {
        const auto check = [this]<class M>(typename M::PrecisionType pr) {
            using F = typename M::RawFloatType;
            using C = typename M::CoefficientType;
            using B = Bounds<F>;
            using Poly = typename M::PolynomialType;
            using E = typename M::ErrorType;
            const Sweeper<F> policy = TrivialSweeper<F>(pr);
            const M x = M::coordinate(2u, 0u, policy);
            const M y = M::coordinate(2u, 1u, policy);
            const Vector<B> point{B(0.5_x, pr), B(-0.25_x, pr)};
            static_assert(Same<typename Poly::NumericType, C>);
            static_assert(Same<decltype(evaluate(x, point)), B>);
            ARIADNE_TESTING_EXPECT_SAME((x[MultiIndex{0u, 0u}]), C(-1, pr));
            ARIADNE_TESTING_EXPECT_SAME((x[MultiIndex{1u, 0u}]), C(1u, pr));
            ARIADNE_TESTING_EXPECT_SAME(evaluate(x, point), B(0.5_x, pr));
            ARIADNE_TESTING_EXPECT_SAME(evaluate(y, point), B(-0.25_x, pr));
            ARIADNE_TESTING_EXPECT_SAME(cast_singleton(x.range()), B(-1, 1, pr));
            ARIADNE_TESTING_EXPECT_EQUAL(x.domain().dimension(), 2u);
            ARIADNE_TESTING_EXPECT_EQUAL(x.number_of_terms(), 2u);
            ARIADNE_TESTING_PROVE(x.precision() == pr);
            const M product(x.polynomial() * y.polynomial(), E(0.125_x, pr), policy);
            ARIADNE_TESTING_EXPECT_SAME(evaluate(product, point), B(-0.25_x, 0.0_x, pr));
            ARIADNE_TESTING_EXPECT_SAME(cast_singleton(product.range()), B(-1.125_x, 1.125_x, pr));
            const auto product_norm = product.norm();
            ARIADNE_TESTING_EXPECT_EQUAL(product_norm.raw(), F(1.125_x, pr));
            const M square(x.polynomial() * x.polynomial(), E(0u, pr), policy);
            ARIADNE_TESTING_EXPECT_SAME((square[MultiIndex{1u, 0u}]), C(-1, pr));
            ARIADNE_TESTING_EXPECT_SAME(evaluate(square, point), B(0.25_x, pr));
            const M uncertain = x.create_constant(B(2, 3, pr));
            ARIADNE_TESTING_EXPECT_SAME(evaluate(uncertain, point), B(2, 3, pr));
            ARIADNE_TESTING_EXPECT_SAME((uncertain[MultiIndex{0u, 0u}]), C(2, 3, pr));
            ARIADNE_TESTING_EXPECT_EQUAL(uncertain.error().raw(), F(0u, pr));
            const M scaled = M::scaling(2u, 0u, IntervalDomainType(2, 6), policy);
            ARIADNE_TESTING_EXPECT_SAME(evaluate(scaled, point), B(5u, pr));
            ARIADNE_TESTING_EXPECT_SAME(cast_singleton(scaled.range()), B(2, 6, pr));
            // Adjacent DP endpoints need not have a representable DP midpoint.
            const FloatDP lo(1u, dp);
            const FloatDP hi(0x1.0000000000001p0_x, dp);
            const M narrow = M::scaling(1u, 0u, IntervalDomainType(lo, hi), policy);
            ARIADNE_TESTING_EXPECT_SAME((narrow[MultiIndex{0u}]), C(1u, pr));
            ARIADNE_TESTING_EXPECT_SAME((narrow[MultiIndex{1u}]), C(0x1.0000000000001p0_x, pr));
            ARIADNE_TESTING_EXPECT_SAME(cast_singleton(narrow.range()), B(1.0_x, 0x1.0000000000001p0_x, pr));
            ARIADNE_TESTING_EXPECT_SAME(evaluate(narrow, Vector<B>{B(-1, pr)}), B(1u, pr));
            ARIADNE_TESTING_EXPECT_SAME(evaluate(narrow, Vector<B>{B(1u, pr)}), B(0x1.0000000000001p0_x, pr));
            const M singleton = M::scaling(2u, 0u, IntervalDomainType(3, 3), policy);
            ARIADNE_TESTING_EXPECT_SAME(evaluate(singleton, point), B(3u, pr));
            const M nullary = M::constant(0u, B(2u, pr), policy).create_ball(E(0.25_x, pr));
            const Vector<B> empty_point(0u, B(0u, pr));
            ARIADNE_TESTING_EXPECT_SAME(evaluate(nullary, empty_point), B(-0.25_x, 0.25_x, pr));
            ARIADNE_TESTING_EXPECT_SAME(cast_singleton(nullary.range()), B(-0.25_x, 0.25_x, pr));
            ARIADNE_TESTING_EXPECT_EXCEPTION(M::coordinate(2u, 2u, policy));
            ARIADNE_TESTING_EXPECT_EXCEPTION(evaluate(x, Vector<B>{B(0u, pr)}));
            ARIADNE_TESTING_EXPECT_EXCEPTION(evaluate(x, Vector<B>{B(-2, pr), B(0u, pr)}));
            ARIADNE_TESTING_EXPECT_EXCEPTION(M::constant(1u, B(2, 1, pr), policy));
            M edited = x;
            edited.set_coefficient(MultiIndex{1u, 0u}, C(3u, pr));
            ARIADNE_TESTING_EXPECT_SAME((x[MultiIndex{1u, 0u}]), C(1u, pr));
            ARIADNE_TESTING_EXPECT_SAME(evaluate(edited, point), B(2u, pr));
            if constexpr (Same<F, FloatMP>) {
                const auto other_precision = MultiplePrecision(256u);
                const Sweeper<F> other_policy = TrivialSweeper<F>(other_precision);
                ARIADNE_TESTING_EXPECT_EXCEPTION(M(Poly(2u, pr), E(0u, pr), other_policy));
                ARIADNE_TESTING_EXPECT_EXCEPTION(M(Poly(2u, pr), E(0u, other_precision), policy));
                ARIADNE_TESTING_EXPECT_EXCEPTION(x.create_constant(B(1u, other_precision)));
                ARIADNE_TESTING_EXPECT_EXCEPTION(evaluate(x, Vector<B>{B(0u, other_precision), B(0u, other_precision)}));
                ARIADNE_TESTING_EXPECT_EXCEPTION(evaluate(nullary, Vector<B>(0u, B(0u, other_precision))));
            }
        };
        check.template operator()<ValidatedBoundsBernsteinModelDP>(dp);
        check.template operator()<ValidatedIntervalBernsteinModelDP>(dp);
        check.template operator()<ValidatedBoundsBernsteinModelMP>(MultiplePrecision(128u));
        check.template operator()<ValidatedIntervalBernsteinModelMP>(MultiplePrecision(128u));
    }
    void test_invalid_native_coefficient_and_error() {
        using Model = ValidatedIntervalBernsteinModelMP;
        using Coefficient = Model::CoefficientType;
        using ErrorType = Model::ErrorType;
        const MultiplePrecision precision(128u), other_precision(256u);
        const Sweeper<FloatMP> sweeper = TrivialSweeper<FloatMP>(precision);
        const FloatMP zero(0u, precision);
        const FloatMP infinite_endpoint = FloatMP::inf(precision);
        ARIADNE_TESTING_EXPECT_THROWS_MESSAGE(std::invalid_argument,
                                              Model::constant(1u, FloatMPBounds(-infinite_endpoint, zero), sweeper),
                                              "finite ordered bounds");
        ARIADNE_TESTING_EXPECT_THROWS_MESSAGE(std::invalid_argument,
                                              Model::constant(1u, FloatMPBounds(zero, infinite_endpoint), sweeper),
                                              "finite ordered bounds");

        const auto original = Model::coordinate(1u, 0u, sweeper);
        auto model = original;
        const MultiIndex index{0u};
        const Coefficient wrong_upper_precision{FloatMPLowerBound(zero), FloatMPUpperBound(FloatMP(1u, other_precision))};
        ARIADNE_TESTING_EXPECT_THROWS_MESSAGE(std::invalid_argument, model.set_coefficient(index, wrong_upper_precision),
                                              "coefficient endpoints require matching precision");
        ARIADNE_TESTING_EXPECT_THROWS_MESSAGE(std::invalid_argument, model.set_error(ErrorType(infinite_endpoint)),
                                              "finite nonnegative error");
        // The raw error accessor is mutable, so the model must check its own input contract.
        ErrorType negative_error(0u, precision);
        negative_error.raw() = FloatMP(-1, precision);
        ARIADNE_TESTING_EXPECT_THROWS_MESSAGE(std::invalid_argument, model.set_error(negative_error),
                                              "finite nonnegative error");
        ARIADNE_TESTING_PROVE(same(model, original));
    }

    //! \brief Check native arithmetic and independently known uniform remainder bounds.
    void test_certified_arithmetic() {
        const auto check = [this]<class M>(typename M::PrecisionType pr) {
            using F = typename M::RawFloatType;
            using C = typename M::CoefficientType;
            using B = Bounds<F>;
            using E = typename M::ErrorType;
            const Sweeper<F> policy = TrivialSweeper<F>(pr);
            const M x = M::coordinate(2u, 0u, policy);
            const M y = M::coordinate(2u, 1u, policy);
            const Vector<B> point{B(0.5_x, pr), B(-0.25_x, pr)};
            const M square = sqr(x);
            ARIADNE_TESTING_EXPECT_SAME((square[MultiIndex{1u, 0u}]), C(-1, pr));
            ARIADNE_TESTING_EXPECT_SAME(evaluate(square, point), B(0.25_x, pr));
            ARIADNE_TESTING_EXPECT_SAME(evaluate(x * y, point), B(-0.125_x, pr));
            ARIADNE_TESTING_EXPECT_SAME(evaluate(x + y, point), B(0.25_x, pr));
            ARIADNE_TESTING_EXPECT_SAME(evaluate(x - y, point), B(0.75_x, pr));
            // The degree-three product uses non-dyadic Bernstein weights
            // (1/3 and 2/3). Outward rounding need not give a singleton.
            const M cubic = pow(x, Nat(3u));
            const B cubic_value = evaluate(cubic, point);
            const B exact_cubic(0.125_x, pr);
            const F rounding_budget(Ariadne::exp2(Same<F, FloatDP> ? -40 : -110), pr);
            ARIADNE_TESTING_PROVE(refines(exact_cubic, cubic_value));
            ARIADNE_TESTING_PROVE(refines(cubic_value, exact_cubic + B(-rounding_budget, rounding_budget)));
            ARIADNE_TESTING_EXPECT_EQUAL(cubic.degree(), 3u);
            ARIADNE_TESTING_EXPECT_EQUAL(cubic.error().raw(), F(0u, pr));
            ARIADNE_TESTING_EXPECT_SAME(evaluate(pow(x, Nat(0u)), point), B(1u, pr));
            M left = x;
            M right = y;
            left.set_error(E(0.125_x, pr));
            right.set_error(E(0.25_x, pr));
            const M sum = left + right;
            const M difference = left - right;
            const M product = left * right;
            ARIADNE_TESTING_EXPECT_EQUAL(sum.error().raw(), F(0.375_x, pr));
            ARIADNE_TESTING_EXPECT_EQUAL(difference.error().raw(), F(0.375_x, pr));
            ARIADNE_TESTING_EXPECT_EQUAL(product.error().raw(), F(0.40625_x, pr));
            ARIADNE_TESTING_EXPECT_SAME(evaluate(sum, point), B(-0.125_x, 0.625_x, pr));
            ARIADNE_TESTING_EXPECT_SAME(evaluate(difference, point), B(0.375_x, 1.125_x, pr));
            ARIADNE_TESTING_EXPECT_SAME(evaluate(product, point), B(-0.53125_x, 0.28125_x, pr));
            ARIADNE_TESTING_PROVE(product.precision() == pr);
            const M negated = -left;
            ARIADNE_TESTING_EXPECT_SAME(evaluate(negated, point), B(-0.625_x, -0.375_x, pr));
            const M shifted = left + B(2u, pr);
            ARIADNE_TESTING_EXPECT_SAME(evaluate(shifted, point), B(2.375_x, 2.625_x, pr));
            ARIADNE_TESTING_EXPECT_EQUAL(shifted.error().raw(), F(0.125_x, pr));
            ARIADNE_TESTING_EXPECT_SAME(evaluate(B(2u, pr) - left, point), B(1.375_x, 1.625_x, pr));
            const M uncertain = left * B(2, 3, pr);
            ARIADNE_TESTING_EXPECT_EQUAL(uncertain.error().raw(), F(0.375_x, pr));
            ARIADNE_TESTING_PROVE(refines(B(0.75_x, 1.875_x, pr), evaluate(uncertain, point)));
            const M divided = left / B(-2, pr);
            ARIADNE_TESTING_EXPECT_EQUAL(divided.error().raw(), F(0.0625_x, pr));
            ARIADNE_TESTING_EXPECT_SAME(evaluate(divided, point), B(-0.3125_x, -0.1875_x, pr));
            ARIADNE_TESTING_EXPECT_SAME(evaluate(hlf(left), point), B(0.1875_x, 0.3125_x, pr));
            const B third(Rational(1, 3), pr);
            ARIADNE_TESTING_PROVE(refines(point[0u] * third, evaluate(x * third, point)));
            M changed = left;
            changed *= changed;
            ARIADNE_TESTING_EXPECT_EQUAL(changed.error().raw(), F(0.265625_x, pr));
            ARIADNE_TESTING_EXPECT_EQUAL(left.error().raw(), F(0.125_x, pr));
            ARIADNE_TESTING_EXPECT_SAME(evaluate(left, point), B(0.375_x, 0.625_x, pr));
            ARIADNE_TESTING_EXPECT_EXCEPTION(left / B(-1, 1, pr));
            ARIADNE_TESTING_EXPECT_EXCEPTION(left + M::zero(1u, policy));
            ARIADNE_TESTING_EXPECT_EXCEPTION(left * M::zero(1u, policy));
            const M nullary = M::constant(0u, B(2u, pr), policy);
            ARIADNE_TESTING_EXPECT_SAME(evaluate(sqr(nullary), Vector<B>(0u, B(0u, pr))), B(4u, pr));
            if constexpr (Same<F, FloatMP>) {
                const auto other_precision = MultiplePrecision(256u);
                const Sweeper<F> other_policy = TrivialSweeper<F>(other_precision);
                ARIADNE_TESTING_EXPECT_EXCEPTION(left + M::zero(2u, other_policy));
                ARIADNE_TESTING_EXPECT_EXCEPTION(left * M::zero(2u, other_policy));
                ARIADNE_TESTING_EXPECT_EXCEPTION(left * B(2u, other_precision));
            }
        };
        check.template operator()<ValidatedBoundsBernsteinModelDP>(dp);
        check.template operator()<ValidatedIntervalBernsteinModelDP>(dp);
        check.template operator()<ValidatedBoundsBernsteinModelMP>(MultiplePrecision(128u));
        check.template operator()<ValidatedIntervalBernsteinModelMP>(MultiplePrecision(128u));
    }

    //! \brief Check native degree changes and the uniform charge of discarded controls.
    void test_certified_simplification() {
        const auto check = [this]<class M>(typename M::PrecisionType pr) {
            using F = typename M::RawFloatType;
            using C = typename M::CoefficientType;
            using B = Bounds<F>;
            using E = typename M::ErrorType;
            using Poly = typename M::PolynomialType;
            const Sweeper<F> policy = TrivialSweeper<F>(pr);
            const M x = M::coordinate(2u, 0u, policy);
            const Vector<B> point{B(0.5_x, pr), B(-0.25_x, pr)};
            M elevated = x;
            elevated.set_error(E(0.125_x, pr));
            elevated.elevate_degree(MultiIndex{2u, 0u});
            ARIADNE_TESTING_EXPECT_EQUAL(elevated.degree(), 2u);
            ARIADNE_TESTING_EXPECT_SAME((elevated[MultiIndex{1u, 0u}]), C(0u, pr));
            ARIADNE_TESTING_EXPECT_EQUAL(elevated.error().raw(), F(0.125_x, pr));
            ARIADNE_TESTING_EXPECT_SAME(evaluate(elevated, point), B(0.375_x, 0.625_x, pr));
            elevated.reduce_degree(0u, 1u);
            ARIADNE_TESTING_EXPECT_EQUAL(elevated.degree(), 1u);
            ARIADNE_TESTING_EXPECT_EQUAL(elevated.error().raw(), F(0.125_x, pr));

            M square = sqr(x);
            square.set_error(E(0.125_x, pr));
            const M original = square;
            square.reduce_degree(MultiIndex{1u, 0u});
            ARIADNE_TESTING_EXPECT_EQUAL(square.degree(), 1u);
            ARIADNE_TESTING_EXPECT_EQUAL(square.error().raw(), F(2.125_x, pr));
            ARIADNE_TESTING_EXPECT_SAME((square[MultiIndex{0u, 0u}]), C(1u, pr));
            ARIADNE_TESTING_EXPECT_SAME((square[MultiIndex{1u, 0u}]), C(1u, pr));
            ARIADNE_TESTING_PROVE(refines(evaluate(original, point), evaluate(square, point)));
            square.reduce_degree(MultiIndex{1u, 0u});
            ARIADNE_TESTING_EXPECT_EQUAL(square.error().raw(), F(2.125_x, pr));
            ARIADNE_TESTING_EXPECT_EQUAL(original.degree(), 2u);

            const M y = M::coordinate(2u, 1u, policy);
            M capped = x * y;
            const M uncapped = capped;
            capped.truncate(1u);
            ARIADNE_TESTING_EXPECT_EQUAL(capped.degree(), 1u);
            ARIADNE_TESTING_PROVE(capped.polynomial().degrees() == (MultiIndex{0u, 1u}));
            ARIADNE_TESTING_PROVE(refines(evaluate(uncapped, point), evaluate(capped, point)));
            ARIADNE_TESTING_PROVE(capped.precision() == pr);

            Poly controls(MultiIndex{1u, 1u}, pr);
            controls.set_coefficient(MultiIndex{0u, 0u}, C(-0.25_x, 0.125_x, pr));
            controls.set_coefficient(MultiIndex{1u, 0u}, C(-2, 2, pr));
            controls.set_coefficient(MultiIndex{0u, 1u}, C(0.125_x, 0.25_x, pr));
            M swept(controls, E(0.125_x, pr), policy);
            const M unswept = swept;
            swept.sweep(F(0.25_x, pr));
            ARIADNE_TESTING_EXPECT_EQUAL(swept.degree(), 2u);
            ARIADNE_TESTING_EXPECT_EQUAL(swept.number_of_terms(), 4u);
            ARIADNE_TESTING_EXPECT_EQUAL(swept.error().raw(), F(0.375_x, pr));
            ARIADNE_TESTING_EXPECT_SAME((swept[MultiIndex{0u, 0u}]), C(0u, pr));
            ARIADNE_TESTING_EXPECT_SAME((swept[MultiIndex{0u, 1u}]), C(0u, pr));
            ARIADNE_TESTING_EXPECT_SAME((swept[MultiIndex{1u, 0u}]), C(-2, 2, pr));
            ARIADNE_TESTING_PROVE(refines(evaluate(unswept, point), evaluate(swept, point)));
            swept.sweep(F(0.25_x, pr));
            ARIADNE_TESTING_EXPECT_EQUAL(swept.error().raw(), F(0.375_x, pr));

            M nullary = M::constant(0u, B(0.125_x, pr), policy);
            nullary.truncate(0u).sweep(F(0.25_x, pr));
            ARIADNE_TESTING_EXPECT_EQUAL(nullary.error().raw(), F(0.125_x, pr));
            ARIADNE_TESTING_EXPECT_SAME(evaluate(nullary, Vector<B>(0u, B(0u, pr))), B(-0.125_x, 0.125_x, pr));
            ARIADNE_TESTING_EXPECT_EXCEPTION(swept.sweep(F(-1, pr)));
            ARIADNE_TESTING_EXPECT_EXCEPTION(swept.reduce_degree(MultiIndex{2u, 1u}));
            ARIADNE_TESTING_EXPECT_EXCEPTION(swept.reduce_degree(MultiIndex{1u}));
            ARIADNE_TESTING_EXPECT_EXCEPTION(swept.reduce_degree(2u, 0u));
            ARIADNE_TESTING_EXPECT_EXCEPTION(swept.elevate_degree(MultiIndex{0u, 1u}));
            ARIADNE_TESTING_EXPECT_EQUAL(swept.error().raw(), F(0.375_x, pr));
            if constexpr (Same<F, FloatMP>) {
                const auto other_precision = MultiplePrecision(256u);
                const Sweeper<F> other_policy = TrivialSweeper<F>(other_precision);
                ARIADNE_TESTING_EXPECT_EXCEPTION(swept.sweep(F(0.25_x, other_precision)));
                ARIADNE_TESTING_EXPECT_EXCEPTION(swept.set_properties(other_policy));
            }
        };
        check.template operator()<ValidatedBoundsBernsteinModelDP>(dp);
        check.template operator()<ValidatedIntervalBernsteinModelDP>(dp);
        check.template operator()<ValidatedBoundsBernsteinModelMP>(MultiplePrecision(128u));
        check.template operator()<ValidatedIntervalBernsteinModelMP>(MultiplePrecision(128u));
    }

    //! \brief Check native policy semantics, automatic arithmetic and per-sweep charges.
    void test_native_sweeping_policy() {
        const auto check = [this]<class M>(typename M::PrecisionType pr) {
            using F = typename M::RawFloatType;
            using C = typename M::CoefficientType;
            using B = Bounds<F>;
            using E = typename M::ErrorType;
            using Poly = typename M::PolynomialType;
            const Sweeper<F> trivial = TrivialSweeper<F>(pr);
            const Sweeper<F> graded = GradedSweeper<F>(pr, 1u);
            const M x = M::coordinate(1u, 0u, graded);
            const Vector<B> point{B(0.5_x, pr)};
            const M limited = sqr(x);
            ARIADNE_TESTING_EXPECT_EQUAL(limited.degree(), 1u);
            ARIADNE_TESTING_EXPECT_EQUAL(limited.error().raw(), F(2u, pr));
            ARIADNE_TESTING_PROVE(refines(B(0.25_x, pr), evaluate(limited, point)));
            M elevated = x;
            elevated.elevate_degree(MultiIndex{2u});
            ARIADNE_TESTING_EXPECT_EQUAL(elevated.degree(), 2u);
            elevated.simplify();
            ARIADNE_TESTING_EXPECT_EQUAL(elevated.degree(), 1u);
            ARIADNE_TESTING_EXPECT_EQUAL(elevated.error().raw(), F(0u, pr));

            Poly controls(MultiIndex{2u}, pr);
            controls.set_coefficient(MultiIndex{0u}, C(0.125_x, pr));
            controls.set_coefficient(MultiIndex{1u}, C(-0.25_x, 0.125_x, pr));
            controls.set_coefficient(MultiIndex{2u}, C(1u, pr));
            const M original(controls, E(0.125_x, pr), trivial);
            const Sweeper<F> threshold = ThresholdSweeper<F>(pr, F(0.25_x, pr));
            M swept = original;
            swept.sweep(threshold);
            ARIADNE_TESTING_EXPECT_SAME((swept[MultiIndex{0u}]), C(0u, pr));
            ARIADNE_TESTING_EXPECT_SAME((swept[MultiIndex{1u}]), C(-0.25_x, 0.125_x, pr));
            ARIADNE_TESTING_EXPECT_EQUAL(swept.error().raw(), F(0.25_x, pr));
            ARIADNE_TESTING_PROVE(refines(evaluate(original, point), evaluate(swept, point)));
            // Explicit policy does not replace the stored trivial policy.
            const M shifted = swept + B(0.125_x, pr);
            ARIADNE_TESTING_EXPECT_SAME((shifted[MultiIndex{0u}]), C(0.125_x, pr));
            M automatic = original;
            automatic.set_properties(threshold);
            const M automatic_result = automatic * B(1u, pr);
            ARIADNE_TESTING_EXPECT_SAME((automatic_result[MultiIndex{0u}]), C(0u, pr));
            ARIADNE_TESTING_EXPECT_EQUAL(automatic_result.error().raw(), F(0.25_x, pr));

            const Sweeper<F> budget = ErrorBudgetSweeper<F>(pr, 2u, F(0.25_x, pr));
            M budgeted = original;
            budgeted.simplify(budget);
            ARIADNE_TESTING_EXPECT_SAME((budgeted[MultiIndex{0u}]), C(0u, pr));
            ARIADNE_TESTING_EXPECT_SAME((budgeted[MultiIndex{1u}]), C(0u, pr));
            ARIADNE_TESTING_EXPECT_SAME((budgeted[MultiIndex{2u}]), C(1u, pr));
            ARIADNE_TESTING_EXPECT_EQUAL(budgeted.error().raw(), F(0.375_x, pr));
            ARIADNE_TESTING_PROVE(refines(evaluate(original, point), evaluate(budgeted, point)));
            const Sweeper<F> small_budget = ErrorBudgetSweeper<F>(pr, 1u, F(0.125_x, pr));
            M mandatory = sqr(M::coordinate(1u, 0u, trivial));
            mandatory.sweep(small_budget);
            ARIADNE_TESTING_EXPECT_EQUAL(mandatory.degree(), 1u);
            ARIADNE_TESTING_EXPECT_EQUAL(mandatory.error().raw(), F(2u, pr));
            ARIADNE_TESTING_EXPECT_SAME((mandatory[MultiIndex{0u}]), C(1u, pr));

            const Sweeper<F> relative = RelativeThresholdSweeper<F>(pr, F(0.25_x, pr));
            M relative_result = original;
            relative_result.sweep(relative);
            ARIADNE_TESTING_EXPECT_SAME((relative_result[MultiIndex{0u}]), C(0u, pr));
            ARIADNE_TESTING_EXPECT_SAME((relative_result[MultiIndex{1u}]), C(-0.25_x, 0.125_x, pr));
            ARIADNE_TESTING_EXPECT_EQUAL(relative_result.error().raw(), F(0.25_x, pr));

            const Sweeper<F> combined = GradedThresholdSweeper<F>(pr, 1u, F(0.25_x, pr));
            M combined_result = sqr(M::coordinate(1u, 0u, trivial)) * B(0.125_x, pr);
            combined_result.sweep(combined);
            ARIADNE_TESTING_EXPECT_EQUAL(combined_result.degree(), 1u);
            ARIADNE_TESTING_EXPECT_EQUAL(combined_result.error().raw(), F(0.375_x, pr));
            ARIADNE_TESTING_EXPECT_SAME((combined_result[MultiIndex{0u}]), C(0u, pr));

            const Sweeper<F> unsupported = DegreeThresholdSweeper<F>(pr, 1u, F(0.125_x, pr), F(0.25_x, pr));
            M unchanged = original;
            ARIADNE_TESTING_EXPECT_EXCEPTION(unchanged.sweep(unsupported));
            ARIADNE_TESTING_EXPECT_SAME((unchanged[MultiIndex{0u}]), C(0.125_x, pr));
            ARIADNE_TESTING_EXPECT_EQUAL(unchanged.error().raw(), F(0.125_x, pr));
            if constexpr (Same<F, FloatMP>) {
                const auto other_precision = MultiplePrecision(256u);
                const Sweeper<F> wrong = ThresholdSweeper<F>(other_precision, F(0.25_x, other_precision));
                ARIADNE_TESTING_EXPECT_EXCEPTION(unchanged.sweep(wrong));
            }
        };
        check.template operator()<ValidatedBoundsBernsteinModelDP>(dp);
        check.template operator()<ValidatedIntervalBernsteinModelDP>(dp);
        check.template operator()<ValidatedBoundsBernsteinModelMP>(MultiplePrecision(128u));
        check.template operator()<ValidatedIntervalBernsteinModelMP>(MultiplePrecision(128u));
    }

    //! \brief Check native substitution, chart scaling and independent uniform errors.
    void test_certified_composition() {
        const auto check = [this]<class M>(typename M::PrecisionType pr) {
            using F = typename M::RawFloatType;
            using C = typename M::CoefficientType;
            using B = Bounds<F>;
            using E = typename M::ErrorType;
            const Sweeper<F> policy = TrivialSweeper<F>(pr);
            const M x = M::coordinate(1u, 0u, policy);
            const M y = M::coordinate(2u, 0u, policy);
            const M z = M::coordinate(2u, 1u, policy);
            const Vector<B> point{B(0.5_x, pr), B(-0.25_x, pr)};
            const M inner = hlf(y);
            const Vector<M> input{inner};
            const M exact = compose(sqr(x), input);
            ARIADNE_TESTING_EXPECT_EQUAL(exact.argument_size(), 2u);
            ARIADNE_TESTING_EXPECT_EQUAL(exact.degree(), 2u);
            ARIADNE_TESTING_EXPECT_SAME(evaluate(exact, point), B(0.0625_x, pr));
            ARIADNE_TESTING_EXPECT_EQUAL(exact.error().raw(), F(0u, pr));
            ARIADNE_TESTING_PROVE(exact.precision() == pr);
            // The outer unit-chart derivative is 4*s. The inner normalized
            // error is 1/8, so the charge is 4*(1/8)/2 = 1/4.
            M outer = sqr(x);
            outer.set_error(E(0.0625_x, pr));
            M uncertain = inner;
            uncertain.set_error(E(0.125_x, pr));
            const Vector<M> uncertain_input{uncertain};
            const M composed = compose(outer, uncertain_input);
            ARIADNE_TESTING_EXPECT_EQUAL(composed.error().raw(), F(0.3125_x, pr));
            ARIADNE_TESTING_EXPECT_SAME(evaluate(composed, point), B(-0.25_x, 0.375_x, pr));
            const M identity = compose(x, uncertain_input);
            ARIADNE_TESTING_EXPECT_EQUAL(identity.error().raw(), F(0.125_x, pr));
            ARIADNE_TESTING_EXPECT_SAME(evaluate(identity, point), B(0.125_x, 0.375_x, pr));
            ARIADNE_TESTING_EXPECT_EQUAL(outer.error().raw(), F(0.0625_x, pr));

            M other = hlf(z);
            other.set_error(E(0.0625_x, pr));
            const Vector<M> pair{uncertain, other};
            const M mixed = compose(y * z, pair);
            ARIADNE_TESTING_EXPECT_EQUAL(mixed.error().raw(), F(0.1875_x, pr));
            ARIADNE_TESTING_EXPECT_SAME(evaluate(mixed, point), B(-0.21875_x, 0.15625_x, pr));
            const Vector<M> outputs{x, outer};
            const auto vector = compose(outputs, uncertain_input);
            ARIADNE_TESTING_EXPECT_EQUAL(vector.size(), 2u);
            ARIADNE_TESTING_EXPECT_SAME(evaluate(vector.get(0u), point), evaluate(identity, point));
            ARIADNE_TESTING_EXPECT_SAME(evaluate(vector.get(1u), point), evaluate(composed, point));
            const auto empty = compose(Vector<M>(0u, x), uncertain_input);
            ARIADNE_TESTING_EXPECT_EQUAL(empty.size(), 0u);
            ARIADNE_TESTING_EXPECT_EQUAL(empty.zero_element().argument_size(), 2u);
            ARIADNE_TESTING_PROVE(empty.zero_element().precision() == pr);

            M nullary = M::constant(0u, B(3u, pr), policy);
            nullary.set_error(E(0.125_x, pr));
            const auto lifted = compose(nullary, Vector<M>(0u, y));
            ARIADNE_TESTING_EXPECT_EQUAL(lifted.argument_size(), 2u);
            ARIADNE_TESTING_EXPECT_EQUAL(lifted.error().raw(), F(0.125_x, pr));
            ARIADNE_TESTING_EXPECT_SAME((lifted[MultiIndex{0u, 0u}]), C(3u, pr));
            ARIADNE_TESTING_EXPECT_SAME(evaluate(lifted, point), B(2.875_x, 3.125_x, pr));

            M outside = y;
            outside.set_error(E(0.125_x, pr));
            const Vector<M> invalid{outside};
            ARIADNE_TESTING_EXPECT_EXCEPTION(compose(x, invalid));
            ARIADNE_TESTING_EXPECT_EXCEPTION(compose(outputs, invalid));
            ARIADNE_TESTING_EXPECT_EXCEPTION(compose(Vector<M>(0u, x), invalid));
            ARIADNE_TESTING_EXPECT_EXCEPTION(compose(x, Vector<M>(0u, y)));
            const Sweeper<F> graded = GradedSweeper<F>(pr, 1u);
            M capped = outer;
            capped.set_properties(graded);
            const M simplified = compose(capped, input);
            ARIADNE_TESTING_EXPECT_EQUAL(simplified.degree(), 1u);
            ARIADNE_TESTING_PROVE(refines(evaluate(compose(outer, input), point), evaluate(simplified, point)));
            if constexpr (Same<F, FloatMP>) {
                const auto other_precision = MultiplePrecision(256u);
                const Sweeper<F> wrong = TrivialSweeper<F>(other_precision);
                ARIADNE_TESTING_EXPECT_EXCEPTION(compose(x, Vector<M>{M::zero(2u, wrong)}));
                ARIADNE_TESTING_EXPECT_EXCEPTION(compose(nullary, Vector<M>(0u, M::zero(2u, wrong))));
            }
        };
        check.template operator()<ValidatedBoundsBernsteinModelDP>(dp);
        check.template operator()<ValidatedIntervalBernsteinModelDP>(dp);
        check.template operator()<ValidatedBoundsBernsteinModelMP>(MultiplePrecision(128u));
        check.template operator()<ValidatedIntervalBernsteinModelMP>(MultiplePrecision(128u));
    }

    //! \brief Check the chart Jacobian, centered primitive and derivative preconditions.
    void test_native_calculus() {
        const auto check = [this]<class M>(typename M::PrecisionType pr) {
            using F = typename M::RawFloatType;
            using B = Bounds<F>;
            using E = typename M::ErrorType;
            const Sweeper<F> policy = TrivialSweeper<F>(pr);
            const M x = M::coordinate(2u, 0u, policy);
            const M y = M::coordinate(2u, 1u, policy);
            const Vector<B> point{B(0.5_x, pr), B(-0.25_x, pr)};
            ARIADNE_TESTING_EXPECT_SAME(evaluate(x.checked_derivative(0u), point), B(1u, pr));
            ARIADNE_TESTING_EXPECT_SAME(evaluate(x.checked_derivative(1u), point), B(0u, pr));
            ARIADNE_TESTING_EXPECT_SAME(evaluate(derivative(sqr(x), 0u), point), B(1u, pr));
            ARIADNE_TESTING_EXPECT_SAME(evaluate(derivative(x * y, 0u), point), B(-0.25_x, pr));
            const M integral = antiderivative(x, 0u);
            ARIADNE_TESTING_EXPECT_SAME(evaluate(integral, point), B(0.125_x, pr));
            ARIADNE_TESTING_EXPECT_SAME(evaluate(integral, Vector<B>{B(-0.5_x, pr), B(-0.25_x, pr)}), B(0.125_x, pr));
            ARIADNE_TESTING_EXPECT_SAME(evaluate(integral, Vector<B>{B(0u, pr), B(-0.25_x, pr)}), B(0u, pr));
            M uncertain = x;
            uncertain.set_error(E(0.125_x, pr));
            ARIADNE_TESTING_EXPECT_EXCEPTION(uncertain.checked_derivative(0u));
            ARIADNE_TESTING_EXPECT_SAME(evaluate(derivative(uncertain, 0u), point), B(1u, pr));
            const M enclosed = antiderivative(uncertain, 0u);
            ARIADNE_TESTING_EXPECT_EQUAL(enclosed.error().raw(), F(0.125_x, pr));
            ARIADNE_TESTING_EXPECT_SAME(evaluate(enclosed, point), B(0u, 0.25_x, pr));
            const M constant = x.create_constant(B(1, 2, pr));
            ARIADNE_TESTING_EXPECT_EXCEPTION(constant.checked_derivative(0u));
            ARIADNE_TESTING_EXPECT_EXCEPTION(x.checked_derivative(2u));
            ARIADNE_TESTING_EXPECT_EXCEPTION(antiderivative(x, 2u));
            ARIADNE_TESTING_PROVE(enclosed.precision() == pr);
        };
        check.template operator()<ValidatedBoundsBernsteinModelDP>(dp);
        check.template operator()<ValidatedIntervalBernsteinModelDP>(dp);
        check.template operator()<ValidatedBoundsBernsteinModelMP>(MultiplePrecision(128u));
        check.template operator()<ValidatedIntervalBernsteinModelMP>(MultiplePrecision(128u));
    }

    //! \brief Check unswept native gradients and all independent bounding methods.
    void test_gradient_and_bounding() {
        const auto check = [this]<class M>(typename M::PrecisionType pr) {
            using F = typename M::RawFloatType;
            using B = Bounds<F>;
            using R = typename M::RangeType;
            using E = typename M::ErrorType;
            using Axis = Interval<F>;
            using Subbox = Box<Axis>;
            const Sweeper<F> policy = TrivialSweeper<F>(pr);
            const M x = M::coordinate(2u, 0u, policy);
            const M y = M::coordinate(2u, 1u, policy);
            const Vector<B> point{B(0.5_x, pr), B(-0.25_x, pr)};
            M polynomial = sqr(x) + x * y;
            const auto grad = polynomial.checked_gradient(point);
            ARIADNE_TESTING_EXPECT_SAME(grad[0u], B(0.75_x, pr));
            ARIADNE_TESTING_EXPECT_SAME(grad[1u], B(0.5_x, pr));
            const Sweeper<F> limited = GradedSweeper<F>(pr, 0u);
            polynomial.set_properties(limited);
            const auto unswept = polynomial.checked_gradient(point);
            ARIADNE_TESTING_EXPECT_SAME(unswept[0u], B(0.75_x, pr));
            ARIADNE_TESTING_EXPECT_SAME(unswept[1u], B(0.5_x, pr));
            polynomial.set_error(E(0.125_x, pr));
            ARIADNE_TESTING_EXPECT_EXCEPTION(polynomial.checked_gradient(point));
            const auto part = gradient(polynomial, point);
            ARIADNE_TESTING_EXPECT_SAME(part[0u], B(0.75_x, pr));
            const Vector<B> outside{B(2u, pr), B(0u, pr)};
            ARIADNE_TESTING_EXPECT_EXCEPTION(polynomial.polynomial_gradient(outside));
            const auto external = polynomial.unchecked_polynomial_gradient(outside);
            ARIADNE_TESTING_EXPECT_SAME(external[0u], B(4u, pr));
            ARIADNE_TESTING_EXPECT_EXCEPTION(polynomial.unchecked_polynomial_gradient(Vector<B>{B(0u, pr)}));
            const M uncertain = x.create_constant(B(1, 2, pr));
            ARIADNE_TESTING_EXPECT_EXCEPTION(uncertain.checked_gradient(point));

            const M a = M::coordinate(1u, 0u, policy);
            M quadratic = sqr(a);
            quadratic.set_error(E(0.125_x, pr));
            const Subbox centred(1u, Axis(-0.5_x, 0.5_x, pr));
            const Subbox singleton(1u, Axis(0.5_x, 0.5_x, pr));
            ARIADNE_TESTING_EXPECT_SAME(quadratic.range(BoundingMethod::Bernstein), quadratic.range());
            ARIADNE_TESTING_EXPECT_SAME(quadratic.range(BoundingMethod::Bernstein, 1u), R(-0.125_x, 1.125_x, pr));
            ARIADNE_TESTING_EXPECT_SAME(quadratic.range(BoundingMethod::Taylor), R(-0.125_x, 1.125_x, pr));
            ARIADNE_TESTING_EXPECT_SAME(quadratic.range(BoundingMethod::Chebyshev), R(-0.125_x, 1.125_x, pr));
            const BoundingPolicy intersection({BoundingMethod::Bernstein, BoundingMethod::Taylor, BoundingMethod::Chebyshev});
            ARIADNE_TESTING_EXPECT_SAME(quadratic.range(centred, intersection, 1u), R(-0.125_x, 0.375_x, pr));
            ARIADNE_TESTING_EXPECT_SAME(quadratic.range(singleton, intersection, 2u), R(0.125_x, 0.375_x, pr));
            ARIADNE_TESTING_EXPECT_EQUAL(quadratic.error().raw(), F(0.125_x, pr));
            ARIADNE_TESTING_EXPECT_EQUAL(quadratic.degree(), 2u);
            ARIADNE_TESTING_EXPECT_EXCEPTION(quadratic.range(BoundingMethod::Taylor, 1u));
            ARIADNE_TESTING_EXPECT_EXCEPTION(quadratic.range(static_cast<BoundingMethod>(99)));
            ARIADNE_TESTING_EXPECT_EXCEPTION(quadratic.range(Subbox(2u, Axis(-1, 1, pr)), BoundingMethod::Bernstein));
            const Subbox below_unit_domain{Axis(-2, 0, pr)};
            ARIADNE_TESTING_EXPECT_THROWS(std::runtime_error, quadratic.range(below_unit_domain, BoundingMethod::Bernstein));

            const M inner = sqr(a) - B(0.5_x, pr);
            const Vector<M> input{inner};
            ARIADNE_TESTING_EXPECT_EXCEPTION(compose(a, input));
            const M composed = a.checked_compose(input, BoundingSelection(BoundingMethod::Bernstein), 1u);
            ARIADNE_TESTING_EXPECT_SAME(evaluate(composed, Vector<B>{B(0.5_x, pr)}), B(-0.25_x, pr));
            const M nullary = M::constant(0u, B(2, 3, pr), policy);
            ARIADNE_TESTING_EXPECT_SAME(nullary.range(intersection, 2u), R(2, 3, pr));
            const M exact_nullary = M::constant(0u, B(2u, pr), policy);
            const auto empty = exact_nullary.checked_gradient(Vector<B>(0u, B(0u, pr)));
            ARIADNE_TESTING_EXPECT_EQUAL(empty.size(), 0u);
            if constexpr (Same<F, FloatMP>) {
                const auto fine = MultiplePrecision(256u);
                const F sample = div(near, F(1u, fine), F(3u, fine));
                const auto enclosure = cast_singleton(a.range(Subbox(1u, Axis(sample, sample)), intersection, 1u));
                ARIADNE_TESTING_PROVE(enclosure.precision() == pr);
                ARIADNE_TESTING_PROVE(refines(B(B(sample), pr), enclosure));
                ARIADNE_TESTING_EXPECT_EXCEPTION(polynomial.polynomial_gradient(Vector<B>(2u, B(0u, fine))));
            }
        };
        check.template operator()<ValidatedBoundsBernsteinModelDP>(dp);
        check.template operator()<ValidatedIntervalBernsteinModelDP>(dp);
        check.template operator()<ValidatedBoundsBernsteinModelMP>(MultiplePrecision(128u));
        check.template operator()<ValidatedIntervalBernsteinModelMP>(MultiplePrecision(128u));
    }

    //! \brief Verify native pullbacks, structural embedding and constant substitution.
    void test_native_domain_operations() {
        const auto check = [this]<class M>(typename M::PrecisionType pr) {
            using F = typename M::RawFloatType;
            using B = Bounds<F>;
            using E = typename M::ErrorType;
            using Axis = Interval<F>;
            using Subbox = Box<Axis>;
            const Sweeper<F> policy = TrivialSweeper<F>(pr);
            const M x = M::coordinate(2u, 0u, policy);
            const M y = M::coordinate(2u, 1u, policy);
            M model = x * y;
            model.set_error(E(0.125_x, pr));
            model.set_properties(GradedSweeper<F>(pr, 1u));
            const Vector<B> point{B(0.5_x, pr), B(-0.5_x, pr)};
            const Subbox proper{Axis(-0.5_x, 1, pr), Axis(-0.25_x, 0.25_x, pr)};
            const M restricted = restriction(model, proper);
            const Vector<B> mapped{B(0.625_x, pr), B(-0.125_x, pr)};
            ARIADNE_TESTING_EXPECT_SAME(evaluate(restricted, point), evaluate(model, mapped));
            ARIADNE_TESTING_EXPECT_EQUAL(restricted.degree(), 2u);
            ARIADNE_TESTING_EXPECT_EQUAL(restricted.error().raw(), F(0.125_x, pr));
            ARIADNE_TESTING_PROVE(restricted.properties().hard_degree_cap().has_value());
            ARIADNE_TESTING_EXPECT_SAME(restricted.range(), model.range(proper, BoundingMethod::Bernstein));
            const M fixed = model.restriction(Subbox{Axis(0.5_x, 0.5_x, pr), Axis(-1, 1, pr)});
            ARIADNE_TESTING_EXPECT_SAME(evaluate(fixed, point), evaluate(model, point));
            ARIADNE_TESTING_EXPECT_EQUAL(fixed.error().raw(), F(0.125_x, pr));

            const auto halves = split(model, 0u);
            const M middle = split(model, 0u, SplitPart::MIDDLE);
            ARIADNE_TESTING_EXPECT_SAME(evaluate(halves.first, point), evaluate(model, Vector<B>{B(-0.25_x, pr), point[1u]}));
            ARIADNE_TESTING_EXPECT_SAME(evaluate(halves.second, point), evaluate(model, Vector<B>{B(0.75_x, pr), point[1u]}));
            ARIADNE_TESTING_EXPECT_SAME(evaluate(middle, point), evaluate(model, Vector<B>{B(0.25_x, pr), point[1u]}));
            ARIADNE_TESTING_EXPECT_EQUAL(halves.first.error().raw(), F(0.125_x, pr));
            ARIADNE_TESTING_EXPECT_EQUAL(halves.second.degree(), 2u);
            const M lifted = embed(1u, model, 2u);
            ARIADNE_TESTING_EXPECT_EQUAL(lifted.argument_size(), 5u);
            ARIADNE_TESTING_EXPECT_EQUAL(lifted.degree(), 2u);
            ARIADNE_TESTING_EXPECT_EQUAL(lifted.number_of_terms(), model.number_of_terms());
            ARIADNE_TESTING_EXPECT_SAME((lifted[MultiIndex{0u, 1u, 0u, 0u, 0u}]), (model[MultiIndex{1u, 0u}]));
            ARIADNE_TESTING_EXPECT_SAME(evaluate(lifted, Vector<B>{B(-1, pr), point[0u], point[1u], B(1u, pr), B(0u, pr)}), evaluate(model, point));
            ARIADNE_TESTING_EXPECT_SAME(lifted.range(), model.range());
            ARIADNE_TESTING_EXPECT_EQUAL(lifted.error().raw(), F(0.125_x, pr));

            const M substituted = partial_evaluate(model, 0u, B(0.5_x, pr));
            ARIADNE_TESTING_EXPECT_EQUAL(substituted.argument_size(), 1u);
            ARIADNE_TESTING_EXPECT_SAME(evaluate(substituted, Vector<B>{point[1u]}), evaluate(model, point));
            ARIADNE_TESTING_EXPECT_EQUAL(substituted.error().raw(), F(0.125_x, pr));
            const M uncertain = partial_evaluate(x * y, 0u, B(0.25_x, 0.5_x, pr));
            ARIADNE_TESTING_PROVE(refines(B(-0.25_x, -0.125_x, pr), evaluate(uncertain, Vector<B>{point[1u]})));

            const Vector<M> models{model, model};
            const auto values = evaluate(models, point);
            ARIADNE_TESTING_EXPECT_SAME(values[0u], evaluate(model, point));
            const auto empty = Vector<M>(0u, model);
            ARIADNE_TESTING_EXPECT_EQUAL(evaluate(empty, point).size(), 0u);
            ARIADNE_TESTING_EXPECT_EQUAL(embed(1u, empty, 2u).zero_element().argument_size(), 5u);
            ARIADNE_TESTING_EXPECT_EQUAL(split(empty, 0u, SplitPart::LOWER).zero_element().argument_size(), 2u);
            ARIADNE_TESTING_EXPECT_EQUAL(partial_evaluate(empty, 0u, B(0u, pr)).zero_element().argument_size(), 1u);
            const auto combined = combine(Vector<M>{x}, Vector<M>{y});
            const auto combined_values = evaluate(combined, Vector<B>{point[0u], point[1u], B(0u, pr), B(0.25_x, pr)});
            ARIADNE_TESTING_EXPECT_SAME(combined_values[0u], point[0u]);
            ARIADNE_TESTING_EXPECT_SAME(combined_values[1u], B(0.25_x, pr));
            ARIADNE_TESTING_EXPECT_EQUAL(combine(empty, empty).zero_element().argument_size(), 4u);
            const M nullary = M::constant(0u, B(2u, pr), policy);
            ARIADNE_TESTING_EXPECT_SAME(evaluate(embed(1u, nullary, 1u), point), B(2u, pr));
            const M a = M::coordinate(1u, 0u, policy);
            ARIADNE_TESTING_EXPECT_SAME(evaluate(partial_evaluate(a, 0u, B(0.5_x, pr)), Vector<B>(0u, B(0u, pr))), B(0.5_x, pr));
            const Vector<B> outside{B(2u, pr), B(0u, pr)};
            ARIADNE_TESTING_EXPECT_EXCEPTION(evaluate(x, outside));
            ARIADNE_TESTING_EXPECT_SAME(unchecked_evaluate(x, outside), B(2u, pr));
            ARIADNE_TESTING_EXPECT_EXCEPTION(unchecked_evaluate(x, Vector<B>{B(0u, pr)}));
            ARIADNE_TESTING_EXPECT_EXCEPTION(split(model, 2u));
            ARIADNE_TESTING_EXPECT_EXCEPTION(split(model, 0u, static_cast<SplitPart>(99)));
            ARIADNE_TESTING_EXPECT_EXCEPTION(model.restriction(Subbox(1u, Axis(-1, 1, pr))));
            ARIADNE_TESTING_EXPECT_EXCEPTION(partial_evaluate(model, 0u, B(2u, pr)));
            ARIADNE_TESTING_EXPECT_EXCEPTION(partial_evaluate(model, 2u, B(0u, pr)));
            ARIADNE_TESTING_EXPECT_EQUAL(model.degree(), 2u);
            ARIADNE_TESTING_EXPECT_EQUAL(model.error().raw(), F(0.125_x, pr));
            if constexpr (Same<F, FloatMP>) {
                const auto fine = MultiplePrecision(256u);
                const F sample = div(near, F(1u, fine), F(3u, fine));
                const M sampled = a.restriction(Subbox(1u, Axis(sample, sample)));
                ARIADNE_TESTING_PROVE(sampled.precision() == pr);
                ARIADNE_TESTING_PROVE(refines(B(B(sample), pr), evaluate(sampled, Vector<B>{B(0u, pr)})));
                ARIADNE_TESTING_EXPECT_EXCEPTION(partial_evaluate(model, 0u, B(0u, fine)));
            }
        };
        check.template operator()<ValidatedBoundsBernsteinModelDP>(dp);
        check.template operator()<ValidatedIntervalBernsteinModelDP>(dp);
        check.template operator()<ValidatedBoundsBernsteinModelMP>(MultiplePrecision(128u));
        check.template operator()<ValidatedIntervalBernsteinModelMP>(MultiplePrecision(128u));
    }

    //! \brief Verify native reconditioning without sweeping or false error correlation.
    void test_native_reconditioning() {
        const auto check = [this]<class M>(typename M::PrecisionType pr) {
            using F = typename M::RawFloatType;
            using C = typename M::CoefficientType;
            using B = Bounds<F>;
            using E = typename M::ErrorType;
            const Sweeper<F> policy = TrivialSweeper<F>(pr);
            const M x = M::coordinate(2u, 0u, policy);
            const M y = M::coordinate(2u, 1u, policy);
            M model = x * y;
            model.set_error(E(0.125_x, pr));
            model.set_properties(GradedSweeper<F>(pr, 0u));
            const Vector<B> point{B(0.5_x, pr), B(-0.25_x, pr)};
            const M lifted = embed_error(model);
            ARIADNE_TESTING_EXPECT_EQUAL(lifted.argument_size(), 3u);
            ARIADNE_TESTING_EXPECT_EQUAL(lifted.degree(), 3u);
            ARIADNE_TESTING_EXPECT_EQUAL(lifted.error().raw(), F(0u, pr));
            ARIADNE_TESTING_EXPECT_SAME((lifted[MultiIndex{0u, 0u, 0u}]), C(0.875_x, pr));
            ARIADNE_TESTING_EXPECT_SAME((lifted[MultiIndex{0u, 0u, 1u}]), C(1.125_x, pr));
            ARIADNE_TESTING_PROVE(lifted.properties().hard_degree_cap().has_value());
            ARIADNE_TESTING_EXPECT_SAME(evaluate(lifted, Vector<B>{point[0u], point[1u], B(-1, pr)}), B(-0.25_x, pr));
            ARIADNE_TESTING_EXPECT_SAME(evaluate(lifted, Vector<B>{point[0u], point[1u], B(1u, pr)}), B(0u, pr));
            const M recovered = discard_variables(lifted, {2u});
            ARIADNE_TESTING_EXPECT_EQUAL(recovered.argument_size(), 2u);
            ARIADNE_TESTING_EXPECT_EQUAL(recovered.error().raw(), F(0.125_x, pr));
            ARIADNE_TESTING_EXPECT_SAME(evaluate(recovered, point), evaluate(model, point));
            ARIADNE_TESTING_EXPECT_EQUAL(recovered.degree(), 2u);

            const M abstracted = discard_variables(model, {0u});
            ARIADNE_TESTING_EXPECT_EQUAL(abstracted.argument_size(), 1u);
            ARIADNE_TESTING_EXPECT_EQUAL(abstracted.error().raw(), F(1.125_x, pr));
            ARIADNE_TESTING_PROVE(refines(evaluate(model, point), evaluate(abstracted, Vector<B>{point[1u]})));
            const M all = discard_variables(model, {0u, 1u});
            ARIADNE_TESTING_EXPECT_EQUAL(all.argument_size(), 0u);
            ARIADNE_TESTING_EXPECT_EQUAL(all.error().raw(), F(1.125_x, pr));
            ARIADNE_TESTING_EXPECT_SAME(evaluate(all, Vector<B>(0u, B(0u, pr))), B(-1.125_x, 1.125_x, pr));

            const M independent = discard_variables(x, {1u});
            ARIADNE_TESTING_EXPECT_EQUAL(independent.error().raw(), F(0u, pr));
            ARIADNE_TESTING_EXPECT_SAME(evaluate(independent, Vector<B>{point[0u]}), point[0u]);
            const M zero_error = embed_error(x);
            ARIADNE_TESTING_EXPECT_EQUAL(zero_error.argument_size(), 3u);
            ARIADNE_TESTING_EXPECT_EQUAL(zero_error.degree(), 1u);
            const M uncertain = x * B(-3, 2, pr);
            const M enclosed = discard_variables(uncertain, {0u, 1u});
            ARIADNE_TESTING_PROVE(refines(evaluate(uncertain, point), evaluate(enclosed, Vector<B>(0u, B(0u, pr)))));

            M constant = M::constant(0u, B(2u, pr), policy);
            constant.set_error(E(0.25_x, pr));
            const M restored = discard_variables(embed_error(constant), {0u});
            ARIADNE_TESTING_EXPECT_SAME(evaluate(restored, Vector<B>(0u, B(0u, pr))), B(1.75_x, 2.25_x, pr));
            ARIADNE_TESTING_EXPECT_EQUAL(restored.error().raw(), F(0.25_x, pr));
            const M ball = x.create_ball(E(0.125_x, pr));
            const auto vector = embed_error(Vector<M>{ball, ball});
            const auto values = evaluate(vector, Vector<B>{B(0u, pr), B(0u, pr), B(-1, pr), B(1u, pr)});
            ARIADNE_TESTING_EXPECT_SAME(values[0u], B(-0.125_x, pr));
            ARIADNE_TESTING_EXPECT_SAME(values[1u], B(0.125_x, pr));
            const auto empty = Vector<M>(0u, x);
            ARIADNE_TESTING_EXPECT_EQUAL(embed_error(empty).zero_element().argument_size(), 2u);
            ARIADNE_TESTING_EXPECT_EQUAL(discard_variables(empty, {1u}).zero_element().argument_size(), 1u);
            ARIADNE_TESTING_EXPECT_EXCEPTION(discard_variables(empty, {2u}));
            ARIADNE_TESTING_EXPECT_EXCEPTION(discard_variables(model, {1u, 0u}));
            ARIADNE_TESTING_EXPECT_EXCEPTION(discard_variables(model, {0u, 0u}));
            ARIADNE_TESTING_EXPECT_EXCEPTION(discard_variables(model, {2u}));
            ARIADNE_TESTING_EXPECT_EQUAL(model.error().raw(), F(0.125_x, pr));
            ARIADNE_TESTING_EXPECT_EQUAL(model.degree(), 2u);
            ARIADNE_TESTING_PROVE(abstracted.precision() == pr);
        };
        check.template operator()<ValidatedBoundsBernsteinModelDP>(dp);
        check.template operator()<ValidatedIntervalBernsteinModelDP>(dp);
        check.template operator()<ValidatedBoundsBernsteinModelMP>(MultiplePrecision(128u));
        check.template operator()<ValidatedIntervalBernsteinModelMP>(MultiplePrecision(128u));
    }

    //! \brief Exercise native relations and order operations without changing basis.
    void test_validated_relations_and_order() {
        const auto check = [this]<class M>(typename M::PrecisionType pr) {
            using F = typename M::RawFloatType;
            using B = Bounds<F>;
            using E = typename M::ErrorType;
            const Sweeper<F> policy = TrivialSweeper<F>(pr);
            const M x = M::coordinate(1u, 0u, policy);
            M narrow = x;
            M wide = x;
            narrow.set_error(E(0.125_x, pr));
            wide.set_error(E(0.25_x, pr));
            ARIADNE_TESTING_PROVE(refines(narrow, wide));
            ARIADNE_TESTING_PROVE(!refines(wide, narrow));
            ARIADNE_TESTING_PROVE(consistent(narrow, wide));
            ARIADNE_TESTING_PROVE(!inconsistent(narrow, wide));
            ARIADNE_TESTING_PROVE(same(refinement(narrow, narrow), narrow));
            ARIADNE_TESTING_PROVE(same(refinement(narrow, wide), narrow));
            ARIADNE_TESTING_PROVE(same(refinement(wide, narrow), narrow));

            // Both balls contain the zero function, but neither contains the other.
            M forward = x;
            M backward = -x;
            forward.set_error(E(1u, pr));
            backward.set_error(E(1u, pr));
            ARIADNE_TESTING_PROVE(consistent(forward, backward));
            ARIADNE_TESTING_PROVE(!refines(forward, backward));
            ARIADNE_TESTING_PROVE(!refines(backward, forward));
            ARIADNE_TESTING_PROVE(same(refinement(forward, backward), forward));

            M first = x;
            M second = x + B(1.5_x, pr);
            first.set_error(E(1u, pr));
            second.set_error(E(1u, pr));
            ARIADNE_TESTING_PROVE(consistent(first, second));
            const M common = refinement(first, second);
            for (ExactDouble sample: {-1.0_x, 0.0_x, 1.0_x}) {
                const Vector<B> point{B(sample, pr)};
                ARIADNE_TESTING_PROVE(refines(B(sample, pr) + B(0.5_x, 1.0_x, pr), evaluate(common, point)));
            }
            ARIADNE_TESTING_PROVE(common.precision() == pr);
            const M apart = x + B(4u, pr);
            ARIADNE_TESTING_PROVE(inconsistent(x, apart));
            ARIADNE_TESTING_PROVE(!consistent(x, apart));
            ARIADNE_TESTING_EXPECT_THROWS(IntersectionException, refinement(x, apart));

            const M c1 = x.create_constant(B(1, 3, pr));
            const M c2 = x.create_constant(B(2, 4, pr));
            ARIADNE_TESTING_PROVE(consistent(c1, c2));
            const Vector<B> origin{B(0u, pr)};
            ARIADNE_TESTING_EXPECT_SAME(evaluate(refinement(c1, c2), origin), B(2, 3, pr));
            // The first control of x is -1, but x(0)=0.
            ARIADNE_TESTING_PROVE(!inconsistent(x, x.create_constant(B(0u, pr))));
            ARIADNE_TESTING_PROVE(inconsistent(x, x.create_constant(B(-1, pr))));
            const M nullary = M::constant(0u, B(1, 2, pr), policy);
            ARIADNE_TESTING_PROVE(consistent(nullary, nullary));
            ARIADNE_TESTING_PROVE(!inconsistent(nullary, nullary));
            ARIADNE_TESTING_EXPECT_EXCEPTION(refines(x, nullary));
            ARIADNE_TESTING_EXPECT_EXCEPTION(consistent(x, nullary));
            ARIADNE_TESTING_EXPECT_EXCEPTION(inconsistent(x, nullary));
            ARIADNE_TESTING_EXPECT_EXCEPTION(refinement(x, nullary));

            const M positive = x + B(2u, pr);
            const M negative = x - B(2u, pr);
            ARIADNE_TESTING_PROVE(same(abs(positive), positive));
            ARIADNE_TESTING_PROVE(same(abs(negative), -negative));
            ARIADNE_TESTING_PROVE(same(min(positive, negative), negative));
            ARIADNE_TESTING_PROVE(same(max(negative, positive), positive));
            const M magnitude = abs(narrow);
            const M low = min(narrow, -narrow);
            const M high = max(narrow, -narrow);
            const M scalar_min = min(narrow, B(0u, pr));
            const M scalar_max = max(B(0u, pr), narrow);
            for (ExactDouble sample: {-1.0_x, -0.5_x, 0.0_x, 0.5_x, 1.0_x}) {
                const Vector<B> point{B(sample, pr)};
                const B input = evaluate(narrow, point);
                ARIADNE_TESTING_PROVE(refines(abs(input), evaluate(magnitude, point)));
                ARIADNE_TESTING_PROVE(refines(min(input, -input), evaluate(low, point)));
                ARIADNE_TESTING_PROVE(refines(max(input, -input), evaluate(high, point)));
                ARIADNE_TESTING_PROVE(refines(min(input, B(0u, pr)), evaluate(scalar_min, point)));
                ARIADNE_TESTING_PROVE(refines(max(B(0u, pr), input), evaluate(scalar_max, point)));
            }
            ARIADNE_TESTING_PROVE(magnitude.precision() == pr);
            ARIADNE_TESTING_EXPECT_EXCEPTION(min(x, nullary));
            ARIADNE_TESTING_EXPECT_EXCEPTION(max(x, nullary));
            if constexpr (Same<F, FloatMP>) {
                const M wrong = M::zero(1u, TrivialSweeper<F>(MultiplePrecision(256u)));
                ARIADNE_TESTING_EXPECT_EXCEPTION(refines(x, wrong));
                ARIADNE_TESTING_EXPECT_EXCEPTION(consistent(x, wrong));
                ARIADNE_TESTING_EXPECT_EXCEPTION(inconsistent(x, wrong));
                ARIADNE_TESTING_EXPECT_EXCEPTION(refinement(x, wrong));
                ARIADNE_TESTING_EXPECT_EXCEPTION(min(x, wrong));
                ARIADNE_TESTING_EXPECT_EXCEPTION(max(x, wrong));
            }
        };
        check.template operator()<ValidatedBoundsBernsteinModelDP>(dp);
        check.template operator()<ValidatedIntervalBernsteinModelDP>(dp);
        check.template operator()<ValidatedBoundsBernsteinModelMP>(MultiplePrecision(128u));
        check.template operator()<ValidatedIntervalBernsteinModelMP>(MultiplePrecision(128u));
    }
    void test_absolute_reciprocal_overflow() {
        using Model = ValidatedBoundsBernsteinModelDP;
        const Sweeper<FloatDP> sweeper = TrivialSweeper<FloatDP>(dp);
        const FloatDP scale(Ariadne::exp2(-1024), dp);
        const Model input = Model::coordinate(1u, 0u, sweeper) * FloatDPBounds(scale);
        const auto magnitude = abs(input);
        const FloatDPBounds absolute_image(FloatDP(0u, dp), scale);
        ARIADNE_TESTING_EXPECT_SAME(cast_singleton(magnitude.range()), absolute_image);
        const Vector<FloatDPBounds> left{FloatDPBounds(-1, dp)}, right{FloatDPBounds(1u, dp)};
        ARIADNE_TESTING_PROVE(refines(FloatDPBounds(scale), evaluate(magnitude, left)));
        ARIADNE_TESTING_PROVE(refines(FloatDPBounds(scale), evaluate(magnitude, right)));
    }

    //! \brief Check the common normed kernel with native Bernstein arithmetic.
    void test_elementary_algebra() {
        const auto check = [this]<class M>(typename M::PrecisionType pr) {
            using F = typename M::RawFloatType;
            using B = Bounds<F>;
            using E = typename M::ErrorType;
            const Sweeper<F> policy = TrivialSweeper<F>(pr);
            const M x = M::coordinate(1u, 0u, policy);
            ARIADNE_TESTING_EXPECT_EQUAL(x.average(), F(0u, pr));
            ARIADNE_TESTING_EXPECT_EQUAL(x.radius().raw(), F(1u, pr));
            const M c = x.create_constant(B(2, 3, pr));
            ARIADNE_TESTING_EXPECT_EQUAL(c.average(), F(2.5_x, pr));
            ARIADNE_TESTING_EXPECT_EQUAL(c.radius().raw(), F(0.5_x, pr));
            M small = x * B(0.0625_x, pr);
            small.set_error(E(0.015625_x, pr));
            const M positive = small + B(1u, pr);
            ARIADNE_TESTING_EXPECT_EQUAL(positive.average(), F(1u, pr));
            ARIADNE_TESTING_EXPECT_EQUAL(positive.radius().raw(), F(0.078125_x, pr));
            const auto verify = [&](const char* operation, const M& result, const M& argument, const auto& scalar_op) {
                for (ExactDouble sample: {-1.0_x, 0.0_x, 1.0_x}) {
                    const Vector<B> point{B(sample, pr)};
                    const B input = evaluate(argument, point);
                    const B expected = scalar_op(input, sample);
                    const B actual = evaluate(result, point);
                    const auto contained = refines(expected, actual);
                    if (!definitely(contained)) {
                        std::cerr << "Bernstein elementary enclosure failure: operation=" << operation
                                  << ", coefficients=" << (Same<typename M::CoefficientType, B> ? "Bounds" : "Interval")
                                  << ", precision=" << pr << ", point=" << point[0u]
                                  << ", input=" << input << ", reference=" << expected
                                  << ", enclosure=" << actual << ", error=" << result.error()
                                  << ", lower endpoint contained=" << (actual.lower_raw() <= expected.lower_raw())
                                  << ", upper endpoint contained=" << (expected.upper_raw() <= actual.upper_raw())
                                  << '\n';
                    }
                    ARIADNE_TESTING_PROVE(contained);
                }
                ARIADNE_TESTING_PROVE(result.precision() == pr);
            };
            // Use exact polynomial arguments for the independent scalar images:
            // an interval evaluation of a model need not be tight enough to
            // prove inclusion of a dependency-widened image of uncertain inputs.
            const M a = x * B(0.0625_x, pr);
            const M p = a + B(1u, pr);
            verify("rec-positive", rec(p), p, [](const B& b, ExactDouble) { return rec(b); });
            verify("rec-negative", rec(-p), -p, [](const B& b, ExactDouble) { return rec(b); });
            verify("sqrt", sqrt(p), p, [](const B& b, ExactDouble) { return sqrt(b); });
            verify("log", log(p), p, [](const B& b, ExactDouble) { return log(b); });
            verify("exp", exp(a), a, [](const B& b, ExactDouble) { return exp(b); });
            verify("sin", sin(a), a, [](const B& b, ExactDouble) { return sin(b); });
            verify("cos", cos(a), a, [](const B& b, ExactDouble) { return cos(b); });
            verify("tan", tan(a), a, [](const B& b, ExactDouble) { return tan(b); });
            verify("tanh", tanh(a), a, [](const B& b, ExactDouble) { return tanh(b); });
            verify("asin", asin(a), a, [](const B& b, ExactDouble) { return asin(b); });
            verify("acos", acos(a), a, [](const B& b, ExactDouble) { return acos(b); });
            verify("atan", atan(a), a, [](const B& b, ExactDouble) { return atan(b); });
            verify("sigmoid", sigmoid(a), a, [](const B& b, ExactDouble) { return sigmoid(b); });
            verify("softplus", softplus(a), a, [](const B& b, ExactDouble) { return softplus(b); });
            verify("scalar-division", B(2u, pr) / p, p, [&](const B& b, ExactDouble) { return B(2u, pr) / b; });
            // The samples are exact dyadics: p(-1)=15/16, p(0)=1,
            // p(1)=17/16. Squaring an already rounded reciprocal interval
            // can exceed the tight outward enclosure of the exact rational
            // by several ulps. Compare with the exact reference rounded once,
            // rather than requiring the model to include that artificial excess.
            verify("negative-power", pow(p, Int(-2)), p, [&](const B& b, ExactDouble sample) {
                const F coordinate(sample, pr);
                const int denominator = coordinate < 0 ? 225 : (coordinate > 0 ? 289 : 256);
                ARIADNE_TESTING_EXPECT_SAME(b, B(1u, pr) + B(sample, pr) * B(0.0625_x, pr));
                return B(Rational(256, denominator), pr);
            });
            const M quotient = p / p;
            ARIADNE_TESTING_PROVE(refines(B(1u, pr), evaluate(quotient, Vector<B>{B(0.5_x, pr)})));
            ARIADNE_TESTING_EXPECT_EXCEPTION(rec(x));
            ARIADNE_TESTING_EXPECT_EXCEPTION(log(x));
            ARIADNE_TESTING_EXPECT_EXCEPTION(sqrt(x));
            ARIADNE_TESTING_EXPECT_EXCEPTION(asin(x + B(1u, pr)));
            ARIADNE_TESTING_EXPECT_EXCEPTION(acos(x + B(1u, pr)));
            ARIADNE_TESTING_EXPECT_EXCEPTION(pow(x, Int(-1)));
            ARIADNE_TESTING_EXPECT_EXCEPTION(p / M::zero(2u, policy));
            if constexpr (Same<F, FloatMP>) {
                const M wrong = M::constant(1u, B(1u, MultiplePrecision(256u)),
                                            TrivialSweeper<F>(MultiplePrecision(256u)));
                ARIADNE_TESTING_EXPECT_EXCEPTION(p / wrong);
            }
        };
        check.template operator()<ValidatedBoundsBernsteinModelDP>(dp);
        check.template operator()<ValidatedIntervalBernsteinModelDP>(dp);
        check.template operator()<ValidatedBoundsBernsteinModelMP>(MultiplePrecision(128u));
        check.template operator()<ValidatedIntervalBernsteinModelMP>(MultiplePrecision(128u));
    }
    //! \brief Exercise generic number dispatch and the existing elementary algebra handle.
    void test_elementary_algebra_bridge() {
        const auto check = [this]<class M>(typename M::RawFloatType raw_zero) {
            using F = typename M::RawFloatType;
            using B = Bounds<F>;
            using G = typename M::GenericNumericType;
            using A = ElementaryAlgebra<G>;
            const auto pr = raw_zero.precision();
            const Sweeper<F> policy = TrivialSweeper<F>(pr);
            static_assert(AnElementaryAlgebraOver<M, G>);
            static_assert(AnElementaryAlgebraOver<M, typename M::NumericType>);
            const M x = M::coordinate(1u, 0u, policy);
            const Vector<B> point{B(0.5_x, pr)};
            const A wrapped(x);
            const auto check_model = [&](const A& result, const B& expected) {
                const M native = result.template extract<M>();
                ARIADNE_TESTING_EXPECT_SAME(evaluate(native, point), expected);
                ARIADNE_TESTING_PROVE(native.precision() == pr);
            };
            check_model(sqr(wrapped) + G(2), B(2.25_x, pr));
            check_model(G(2) - wrapped, B(1.5_x, pr));
            check_model(wrapped * G(2), B(1u, pr));
            check_model(wrapped / G(2), B(0.25_x, pr));
            check_model(min(wrapped, G(2)), B(0.5_x, pr));
            check_model(max(G(2), wrapped), B(2u, pr));
            check_model(wrapped.create_constant(G(3)), B(3u, pr));
            check_model(wrapped.create_zero(), B(0u, pr));
            using O = AlgebraOperations<M>;
            ARIADNE_TESTING_PROVE(same(O::apply(Abs{}, x + B(2u, pr)), x + B(2u, pr)));
            ARIADNE_TESTING_PROVE(same(O::apply(Max{}, B(2u, pr), x), x.create_constant(B(2u, pr))));
            if constexpr (Same<F, FloatMP>) {
                const G exact{Rational(1, 3)};
                check_model(wrapped.create_constant(exact), B(Rational(1, 3), pr));
            }
            const auto t = ValidatedScalarUnivariateFunction::coordinate();
            const auto function = sqr(t) + t;
            check_model(function.evaluate(wrapped), B(0.75_x, pr));
            ARIADNE_TESTING_PROVE(same(wrapped.template extract<M>(), x));
        };
        check.template operator()<ValidatedBoundsBernsteinModelDP>(FloatDP(0, dp));
        check.template operator()<ValidatedBoundsBernsteinModelMP>(FloatMP(0, MultiplePrecision(128u)));
        check.template operator()<ValidatedIntervalBernsteinModelDP>(FloatDP(0, dp));
        check.template operator()<ValidatedIntervalBernsteinModelMP>(FloatMP(0, MultiplePrecision(128u)));
    }

    //! \brief Dense control tensors must not acquire sparse expansion semantics.
    void test_native_storage_capabilities() {
        using namespace ScaledFunctionPatchDetail;
        using Taylor = ValidatedBoundsTaylorModelDP;
        using Chebyshev = ValidatedBoundsChebyshevModelDP;
        static_assert(HasReadableExpansion<Taylor> && HasWritableExpansion<Taylor>);
        static_assert(HasReadableExpansion<Chebyshev> && !HasWritableExpansion<Chebyshev>);
        static_assert(Same<typename ScaledFunctionPatch<Taylor>::ExpansionType, typename Taylor::ExpansionType>);
        static_assert(Same<typename VectorScaledFunctionPatch<Chebyshev>::ExpansionType, typename Chebyshev::ExpansionType>);
        const auto check = [this]<class M>(typename M::PrecisionType pr) {
            using F = typename M::RawFloatType;
            using C = typename M::CoefficientType;
            using B = typename M::NumericType;
            using E = typename M::ErrorType;
            static_assert(!HasReadableExpansion<M> && !HasWritableExpansion<M>);
            static_assert(!CanImportExpansion<M, C, E>);
            const Sweeper<F> policy = TrivialSweeper<F>(pr);
            M x = M::coordinate(1u, 0u, policy);
            // The zero-index control is a face value, not a constant mode.
            ARIADNE_TESTING_EXPECT_SAME((x.polynomial()[MultiIndex{0u}]), C(-1, pr));
            ARIADNE_TESTING_EXPECT_SAME((x.polynomial()[MultiIndex{1u}]), C(1u, pr));
            ARIADNE_TESTING_EXPECT_EQUAL(x.value(), F(0u, pr));
            ARIADNE_TESTING_EXPECT_EQUAL(x.polynomial().number_of_terms(), 2u);
            x.set_coefficient(MultiIndex{1u}, C(3u, pr));
            ARIADNE_TESTING_EXPECT_SAME(evaluate(x, Vector<B>{B(1u, pr)}), B(3u, pr));
            ARIADNE_TESTING_EXPECT_EQUAL(x.value(), F(1u, pr));
        };
        check.template operator()<ValidatedBoundsBernsteinModelDP>(dp);
        check.template operator()<ValidatedIntervalBernsteinModelDP>(dp);
        check.template operator()<ValidatedBoundsBernsteinModelMP>(MultiplePrecision(128u));
        check.template operator()<ValidatedIntervalBernsteinModelMP>(MultiplePrecision(128u));
    }
    //! \brief Exercise the approximate ABI without changing certified evaluation.
    void test_native_approximate_evaluation() {
        const auto check = [this]<class M>(typename M::PrecisionType pr) {
            using F = typename M::RawFloatType;
            using C = typename M::CoefficientType;
            using A = typename M::ApproximateNumericType;
            using B = typename M::NumericType;
            using R = ArithmeticType<C, A>;
            using E = typename M::ErrorType;
            const Sweeper<F> policy = TrivialSweeper<F>(pr);
            const auto check_value = [&](const R& actual, const F& expected) {
                if constexpr (AnInterval<R>) {
                    ARIADNE_TESTING_EXPECT_EQUAL(actual.lower_bound().raw(), expected);
                    ARIADNE_TESTING_EXPECT_EQUAL(actual.upper_bound().raw(), expected);
                } else {
                    ARIADNE_TESTING_EXPECT_EQUAL(actual.raw(), expected);
                }
                ARIADNE_TESTING_PROVE(actual.precision() == pr);
            };
            const M x = M::coordinate(1u, 0u, policy);
            M model = sqr(x);
            model.set_error(E(F(0.125_x, pr)));
            const M saved = model;
            const Vector<A> point{A(0.5_x, pr)};
            static_assert(Same<decltype(evaluate(model, point)), R>);
            check_value(evaluate(model, point), F(0.25_x, pr));
            ARIADNE_TESTING_EXPECT_SAME(evaluate(model, Vector<B>{B(0.5_x, pr)}),
                                        B(0.125_x, 0.375_x, pr));
            const Vector<M> components{model, x};
            const auto normalized_values = evaluate(components, point);
            static_assert(Same<std::remove_cvref_t<decltype(normalized_values)>, Vector<R>>);
            ARIADNE_TESTING_EXPECT_EQUAL(normalized_values.size(), 2u);
            check_value(normalized_values[0u], F(0.25_x, pr));
            check_value(normalized_values[1u], F(0.5_x, pr));

            // Physical 5 on [2,6] maps to normalized 1/2, then to unit-chart 3/4.
            const BoxDomainType domain{IntervalDomainType(2, 6)};
            const Vector<A> physical{A(5u, pr)};
            check_value(ScaledFunctionPatchDetail::evaluate_physical_unchecked(model, domain, physical),
                        F(0.25_x, pr));
            const auto values = ScaledFunctionPatchDetail::evaluate_physical_unchecked(components, domain, physical);
            ARIADNE_TESTING_EXPECT_EQUAL(values.size(), 2u);
            check_value(values[0u], F(0.25_x, pr));
            check_value(values[1u], F(0.5_x, pr));
            const auto empty_models = M::zeros(0u, 1u, policy);
            const auto empty = evaluate(empty_models, point);
            ARIADNE_TESTING_EXPECT_EQUAL(empty.size(), 0u);
            ARIADNE_TESTING_PROVE(empty.zero_element().precision() == pr);
            const auto empty_physical = ScaledFunctionPatchDetail::evaluate_physical_unchecked(empty_models, domain, physical);
            ARIADNE_TESTING_EXPECT_EQUAL(empty_physical.size(), 0u);
            ARIADNE_TESTING_PROVE(empty_physical.zero_element().precision() == pr);
            const M constant = M::constant(0u, B(2u, pr), policy);
            check_value(evaluate(constant, Vector<A>(0u, pr)), F(2u, pr));
            ARIADNE_TESTING_EXPECT_EXCEPTION(evaluate(model, Vector<A>(0u, pr)));
            ARIADNE_TESTING_EXPECT_EXCEPTION(evaluate(empty_models, Vector<A>(0u, pr)));
            if constexpr (Same<F, FloatMP>) {
                const Vector<A> incompatible{A(0.5_x, MultiplePrecision(256u))};
                ARIADNE_TESTING_EXPECT_EXCEPTION(evaluate(model, incompatible));
                ARIADNE_TESTING_EXPECT_EXCEPTION(evaluate(empty_models, incompatible));
            }
            ARIADNE_TESTING_PROVE(same(model, saved));
        };
        check.template operator()<ValidatedBoundsBernsteinModelDP>(dp);
        check.template operator()<ValidatedIntervalBernsteinModelDP>(dp);
        check.template operator()<ValidatedBoundsBernsteinModelMP>(MultiplePrecision(128u));
        check.template operator()<ValidatedIntervalBernsteinModelMP>(MultiplePrecision(128u));
    }
    //! \brief Check all four normalized Bernstein conversion directions.
    void test_certified_basis_conversion() {
        const auto check = [this]<class M>(typename M::PrecisionType pr) {
            using F = typename M::RawFloatType;
            using C = typename M::CoefficientType;
            using B = Bounds<F>;
            using E = typename M::ErrorType;
            const Sweeper<F> trivial = TrivialSweeper<F>(pr);
            const M x = M::coordinate(2u, 0u, trivial);
            const M y = M::coordinate(2u, 1u, trivial);
            M original = sqr(x) + x * y + B(2u, pr);
            original.set_error(E(0.125_x, pr));
            // Do not sweep even if the existing policy caps future arithmetic.
            original.set_properties(GradedSweeper<F>(pr, 1u));
            const auto taylor = to_taylor_model(original);
            const auto chebyshev = to_chebyshev_model(original);
            const auto bernstein_from_taylor = to_bernstein_model(taylor);
            const auto bernstein_from_chebyshev = to_bernstein_model(chebyshev);
            static_assert(Same<std::remove_cvref_t<decltype(bernstein_from_taylor)>, M>);
            static_assert(Same<std::remove_cvref_t<decltype(bernstein_from_chebyshev)>, M>);
            static_assert(Same<typename std::remove_cvref_t<decltype(taylor)>::CoefficientType, C>);
            static_assert(Same<typename std::remove_cvref_t<decltype(chebyshev)>::CoefficientType, C>);
            // Taylor Interval evaluation returns a directed interval; the
            // other native backends return Bounds. Normalize only the
            // test enclosure, at its original precision.
            const auto as_bounds = [](const auto& value) -> B {
                if constexpr (Same<std::remove_cvref_t<decltype(value)>, B>) {
                    return value;
                } else {
                    return B(cast_singleton(value));
                }
            };
            const auto verify = [&](const auto& converted) {
                ARIADNE_TESTING_EXPECT_EQUAL(converted.argument_size(), 2u);
                ARIADNE_TESTING_PROVE(converted.precision() == pr);
                ARIADNE_TESTING_EXPECT_EQUAL(converted.error().raw(), F(0.125_x, pr));
                ARIADNE_TESTING_PROVE(converted.properties().hard_degree_cap().has_value());
                ARIADNE_TESTING_EXPECT_EQUAL(converted.properties().hard_degree_cap().value(), 1u);
                // Independent analytic references at asymmetric coordinates
                // and endpoints detect a missed or reversed affine map.
                const Vector<B> point{B(0.5_x, pr), B(-0.25_x, pr)};
                ARIADNE_TESTING_PROVE(refines(B(2.0_x, 2.25_x, pr), as_bounds(evaluate(converted, point))));
                ARIADNE_TESTING_PROVE(refines(B(1.875_x, 2.125_x, pr),
                                              as_bounds(evaluate(converted, Vector<B>{B(-1, pr), B(1u, pr)}))));
                ARIADNE_TESTING_PROVE(refines(B(3.875_x, 4.125_x, pr),
                                              as_bounds(evaluate(converted, Vector<B>{B(1u, pr), B(1u, pr)}))));
            };
            verify(taylor);
            verify(chebyshev);
            verify(bernstein_from_taylor);
            verify(bernstein_from_chebyshev);
            verify(original);
            // Nullary conversion also retains native precision and uncertainty.
            M constant = M::constant(0u, B(2u, 3u, pr), trivial);
            constant.set_error(E(0.125_x, pr));
            const auto nullary_taylor = to_taylor_model(constant);
            const auto nullary_chebyshev = to_chebyshev_model(constant);
            const auto verify_constant = [&](const auto& converted) {
                ARIADNE_TESTING_EXPECT_EQUAL(converted.argument_size(), 0u);
                ARIADNE_TESTING_PROVE(converted.precision() == pr);
                ARIADNE_TESTING_EXPECT_EQUAL(converted.error().raw(), F(0.125_x, pr));
                ARIADNE_TESTING_PROVE(refines(B(1.875_x, 3.125_x, pr),
                                              as_bounds(evaluate(converted, Vector<B>(0u, B(0u, pr))))));
            };
            verify_constant(nullary_taylor);
            verify_constant(nullary_chebyshev);
            verify_constant(to_bernstein_model(nullary_taylor));
            verify_constant(to_bernstein_model(nullary_chebyshev));
        };
        check.template operator()<ValidatedBoundsBernsteinModelDP>(dp);
        check.template operator()<ValidatedIntervalBernsteinModelDP>(dp);
        check.template operator()<ValidatedBoundsBernsteinModelMP>(MultiplePrecision(128u));
        check.template operator()<ValidatedIntervalBernsteinModelMP>(MultiplePrecision(128u));
    }

    //! \brief Qualify vector and physical Bernstein conversions in every native backend.
    void test_physical_basis_conversion() {
        const auto check = [this]<class M>(typename M::PrecisionType pr) {
            using F = typename M::RawFloatType;
            using B = Bounds<F>;
            using E = typename M::ErrorType;
            const Sweeper<F> full = TrivialSweeper<F>(pr);
            const BoxDomainType domain{
                { 2, 6},
                {-3, 1}
            };
            const auto as_bounds = [](const auto& value) -> B {
                if constexpr (Same<std::remove_cvref_t<decltype(value)>, B>) {
                    return value;
                } else {
                    return B(cast_singleton(value));
                }
            };
            const M x = M::coordinate(2u, 0u, full);
            const M y = M::coordinate(2u, 1u, full);
            M model = sqr(x) + x * y * B(2u, pr);
            model.set_error(E(0.125_x, pr));
            const Vector<B> point{B(5u, pr), B(0u, pr)};
            const B expected(0.625_x, 0.875_x, pr);
            const ScaledFunctionPatch<M> source(domain, model);
            const auto taylor = to_taylor_patch(source);
            const auto chebyshev = to_chebyshev_patch(source);
            const auto verify_scalar = [&](const auto& patch) {
                ARIADNE_TESTING_PROVE(patch.domain() == domain);
                ARIADNE_TESTING_PROVE(patch.precision() == pr);
                ARIADNE_TESTING_EXPECT_EQUAL(patch.model().error().raw(), F(0.125_x, pr));
                ARIADNE_TESTING_EXPECT_SAME(as_bounds(evaluate(patch, point)), expected);
                ARIADNE_TESTING_EXPECT_EXCEPTION(evaluate(patch, Vector<B>{B(7u, pr), B(0u, pr)}));
            };
            verify_scalar(taylor);
            verify_scalar(chebyshev);
            verify_scalar(to_bernstein_patch(taylor));
            verify_scalar(to_bernstein_patch(chebyshev));

            const Vector<M> components{model, y};
            const Vector<B> normalized_point{B(0.5_x, pr), B(0.5_x, pr)};
            const auto verify_components = [&](const auto& converted) {
                ARIADNE_TESTING_EXPECT_EQUAL(converted.size(), 2u);
                ARIADNE_TESTING_PROVE(converted.zero_element().precision() == pr);
                ARIADNE_TESTING_EXPECT_EQUAL(converted.zero_element().argument_size(), 2u);
                ARIADNE_TESTING_EXPECT_EQUAL(converted.get(0u).error().raw(), F(0.125_x, pr));
                ARIADNE_TESTING_EXPECT_EQUAL(converted.get(1u).error().raw(), F(0u, pr));
                ARIADNE_TESTING_EXPECT_SAME(as_bounds(evaluate(converted.get(0u), normalized_point)), expected);
                ARIADNE_TESTING_EXPECT_SAME(as_bounds(evaluate(converted.get(1u), normalized_point)), B(0.5_x, pr));
            };
            const auto taylor_models = to_taylor_model(components);
            const auto chebyshev_models = to_chebyshev_model(components);
            verify_components(taylor_models);
            verify_components(chebyshev_models);
            verify_components(to_bernstein_model(taylor_models));
            verify_components(to_bernstein_model(chebyshev_models));

            const VectorScaledFunctionPatch<M> vector_source(domain, components);
            const auto vector_taylor = to_taylor_patch(vector_source);
            const auto vector_chebyshev = to_chebyshev_patch(vector_source);
            const auto verify_vector = [&](const auto& patch) {
                ARIADNE_TESTING_PROVE(patch.domain() == domain);
                ARIADNE_TESTING_PROVE(patch.precision() == pr);
                ARIADNE_TESTING_EXPECT_EQUAL(patch.result_size(), 2u);
                verify_components(patch.models());
                const auto values = evaluate(patch, point);
                ARIADNE_TESTING_EXPECT_SAME(as_bounds(values.get(0u)), expected);
                ARIADNE_TESTING_EXPECT_SAME(as_bounds(values.get(1u)), B(0.5_x, pr));
            };
            verify_vector(vector_taylor);
            verify_vector(vector_chebyshev);
            verify_vector(to_bernstein_patch(vector_taylor));
            verify_vector(to_bernstein_patch(vector_chebyshev));

            const Sweeper<F> limited = GradedSweeper<F>(pr, 1u);
            const VectorScaledFunctionPatch<M> empty(0u, domain, limited);
            const auto empty_taylor = to_taylor_patch(empty);
            const auto empty_chebyshev = to_chebyshev_patch(empty);
            const auto verify_empty = [&](const auto& patch) {
                ARIADNE_TESTING_EXPECT_EQUAL(patch.result_size(), 0u);
                ARIADNE_TESTING_PROVE(patch.domain() == domain);
                ARIADNE_TESTING_PROVE(patch.precision() == pr);
                const auto prototype = patch.models().zero_element();
                ARIADNE_TESTING_EXPECT_EQUAL(prototype.argument_size(), 2u);
                ARIADNE_TESTING_PROVE(prototype.properties().hard_degree_cap().has_value());
                ARIADNE_TESTING_EXPECT_EQUAL(prototype.properties().hard_degree_cap().value(), 1u);
            };
            verify_empty(empty_taylor);
            verify_empty(empty_chebyshev);
            verify_empty(to_bernstein_patch(empty_taylor));
            verify_empty(to_bernstein_patch(empty_chebyshev));
        };
        check.template operator()<ValidatedBoundsBernsteinModelDP>(dp);
        check.template operator()<ValidatedIntervalBernsteinModelDP>(dp);
        check.template operator()<ValidatedBoundsBernsteinModelMP>(MultiplePrecision(128u));
        check.template operator()<ValidatedIntervalBernsteinModelMP>(MultiplePrecision(128u));
    }
};

int main(int argc, char** argv) {
    ARIADNE_TESTING_SUITE("test_bernstein_model");
    ARIADNE_TESTING_ADD_TEST(TestBernsteinModel, test_native_representation);
    ARIADNE_TESTING_ADD_TEST(TestBernsteinModel, test_invalid_native_coefficient_and_error);
    ARIADNE_TESTING_ADD_TEST(TestBernsteinModel, test_certified_arithmetic);
    ARIADNE_TESTING_ADD_TEST(TestBernsteinModel, test_certified_simplification);
    ARIADNE_TESTING_ADD_TEST(TestBernsteinModel, test_native_sweeping_policy);
    ARIADNE_TESTING_ADD_TEST(TestBernsteinModel, test_certified_composition);
    ARIADNE_TESTING_ADD_TEST(TestBernsteinModel, test_native_calculus);
    ARIADNE_TESTING_ADD_TEST(TestBernsteinModel, test_gradient_and_bounding);
    ARIADNE_TESTING_ADD_TEST(TestBernsteinModel, test_native_domain_operations);
    ARIADNE_TESTING_ADD_TEST(TestBernsteinModel, test_native_reconditioning);
    ARIADNE_TESTING_ADD_TEST(TestBernsteinModel, test_validated_relations_and_order);
    ARIADNE_TESTING_ADD_TEST(TestBernsteinModel, test_absolute_reciprocal_overflow);
    ARIADNE_TESTING_ADD_TEST(TestBernsteinModel, test_elementary_algebra);
    ARIADNE_TESTING_ADD_TEST(TestBernsteinModel, test_elementary_algebra_bridge);
    ARIADNE_TESTING_ADD_TEST(TestBernsteinModel, test_native_storage_capabilities);
    ARIADNE_TESTING_ADD_TEST(TestBernsteinModel, test_native_approximate_evaluation);
    ARIADNE_TESTING_ADD_TEST(TestBernsteinModel, test_certified_basis_conversion);
    ARIADNE_TESTING_ADD_TEST(TestBernsteinModel, test_physical_basis_conversion);
    return ARIADNE_TESTING_RUN_TESTS_WITH_ARGS(argc, argv);
}
