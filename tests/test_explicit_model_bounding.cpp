/***************************************************************************
 *            test_explicit_model_bounding.cpp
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

/** @file tests/test_explicit_model_bounding.cpp
 *  @brief Qualify named mathematical bounding methods independently of storage.
 */

#include "function/scaled_function_patch.hpp"

#include "ariadne-function.hpp"
#include "ariadne-testing.hpp"

using namespace Ariadne;

class TestExplicitModelBounding : public Testing::ContextFixture {
  public:
    using ContextFixture::ContextFixture;

    //! \brief Exercise both mathematical methods on either stored basis.
    template<class M, bool Chebyshev>
    void check(typename M::PrecisionType pr) {
        using F = typename M::RawFloatType;
        using B = Bounds<F>;
        using S = ScaledFunctionPatch<M>;
        const Sweeper<F> policy = TrivialSweeper<F>(pr);
        const M t = M::coordinate(1u, 0u, policy);
        M model = sqr(t);
        model.set_error(typename M::ErrorType(F(0.125_x, pr)));
        const M saved = model;
        const auto bounds = [](const auto& range) -> B {
            if constexpr (Same<decltype(range), const B&>) {
                return range;
            } else {
                return cast_singleton(range);
            }
        };
        const B expected_quadratic(-0.125_x, 1.125_x, pr);
        const B expected_sum(-0.125_x, 1.125_x, pr);
        const auto sum = bounds(model.range(BoundingMethod::Chebyshev));
        const auto quadratic = bounds(model.range(BoundingMethod::Taylor));
        ARIADNE_TESTING_EXPECT_SAME(sum, expected_sum);
        ARIADNE_TESTING_EXPECT_SAME(quadratic, expected_quadratic);
        ARIADNE_TESTING_EXPECT_SAME(bounds(model.range()), Chebyshev ? sum : quadratic);

        // x^4 distinguishes the mathematical algorithms: T0*3/8 +
        // T2*1/2 + T4*1/8, not the sum of monomial magnitudes.
        const M quartic = sqr(sqr(t));
        ARIADNE_TESTING_EXPECT_SAME(bounds(quartic.range(BoundingMethod::Chebyshev)), B(-0.25_x, 1u, pr));
        ARIADNE_TESTING_EXPECT_SAME(bounds(quartic.range(BoundingMethod::Taylor)), B(-1, 1, pr));
        using X = typename M::NumericType;
        M uncertain = M::constant(1u, X(2u, 3u, pr), policy) * sqr(t);
        uncertain.set_error(typename M::ErrorType(F(0.125_x, pr)));
        const M saved_uncertain = uncertain;
        const B uncertain_range = bounds(uncertain.range(BoundingMethod::Chebyshev));
        ARIADNE_TESTING_PROVE(refines(B(-0.125_x, 3.125_x, pr), uncertain_range));
        ARIADNE_TESTING_PROVE(refines(uncertain_range, B(-1, 4, pr)));
        ARIADNE_TESTING_PROVE(uncertain_range.precision() == pr);
        ARIADNE_TESTING_PROVE(same(uncertain, saved_uncertain));
        ARIADNE_TESTING_EXPECT_EXCEPTION(model.range(BoundingMethod::Chebyshev, 1u));
        ARIADNE_TESTING_EXPECT_EXCEPTION(model.range(BoundingMethod::Taylor, 1u));
        const BoxDomainType domain{
            {2, 6}
        };
        const BoxDomainType child{
            {3, 5}
        };
        const S scalar(domain, model);
        const VectorScaledFunctionPatch<M> vector(domain, Vector<M>{model, model});
        const B expected_child(-0.125_x, 0.375_x, pr);
        const auto child_quadratic = bounds(scalar.range(child, BoundingMethod::Taylor));
        ARIADNE_TESTING_PROVE(refines(expected_child, child_quadratic));
        ARIADNE_TESTING_PROVE(refines(child_quadratic, B(-0.25_x, 0.5_x, pr)));
        for (const auto method: {BoundingMethod::Chebyshev, BoundingMethod::Taylor}) {
            const B full = bounds(model.range(method));
            ARIADNE_TESTING_EXPECT_SAME(bounds(scalar.range(method)), full);
            const auto full_vector = vector.range(method);
            ARIADNE_TESTING_EXPECT_SAME(bounds(full_vector[0u]), full);
            ARIADNE_TESTING_EXPECT_SAME(bounds(full_vector[1u]), full);
            const auto child_vector = vector.range(child, method);
            const B child_scalar = bounds(scalar.range(child, method));
            ARIADNE_TESTING_EXPECT_SAME(bounds(child_vector[0u]), child_scalar);
            ARIADNE_TESTING_EXPECT_SAME(bounds(child_vector[1u]), child_scalar);
            ARIADNE_TESTING_PROVE(refines(expected_child, child_scalar));
            ARIADNE_TESTING_PROVE(child_scalar.precision() == pr);
            const auto exponential = approximate(Exp{}, t, ApproximationMethod::Taylor, 4u, 2u, method);
            const B value = bounds(evaluate(exponential, Vector<B>{B(0.5_x, pr)}));
            ARIADNE_TESTING_PROVE(refines(exp(B(0.5_x, pr)), value));
        }
        const BoundingPolicy intersection_policy({BoundingMethod::Taylor, BoundingMethod::Chebyshev, BoundingMethod::Bernstein});
        const BoundingPolicy pair({BoundingMethod::Chebyshev, BoundingMethod::Bernstein});
        const auto expected = refinement(refinement(model.range(BoundingMethod::Taylor),
                                                    model.range(BoundingMethod::Chebyshev)),
                                         model.range(BoundingMethod::Bernstein, 2u));
        ARIADNE_TESTING_EXPECT_SAME(bounds(model.range(intersection_policy, 2u)), bounds(expected));
        const auto expected_pair = refinement(model.range(BoundingMethod::Chebyshev),
                                              model.range(BoundingMethod::Bernstein, 2u));
        ARIADNE_TESTING_EXPECT_SAME(bounds(model.range(pair, 2u)), bounds(expected_pair));
        const BoundingPolicy singleton({BoundingMethod::Taylor});
        ARIADNE_TESTING_EXPECT_SAME(bounds(model.range(singleton)), bounds(model.range(BoundingMethod::Taylor)));
        const Box<Interval<F>> normalized_child{Interval<F>(-0.5_x, 0.5_x, pr)};
        const auto normalized_expected = refinement(refinement(model.range(normalized_child, BoundingMethod::Taylor),
                                                               model.range(normalized_child, BoundingMethod::Chebyshev)),
                                                    model.range(normalized_child, BoundingMethod::Bernstein, 2u));
        ARIADNE_TESTING_EXPECT_SAME(bounds(model.range(normalized_child, intersection_policy, 2u)), bounds(normalized_expected));
        const auto expected_physical = refinement(refinement(scalar.range(child, BoundingMethod::Taylor),
                                                             scalar.range(child, BoundingMethod::Chebyshev)),
                                                  scalar.range(child, BoundingMethod::Bernstein, 2u));
        const auto actual_physical = scalar.range(child, intersection_policy, 2u);
        ARIADNE_TESTING_EXPECT_SAME(bounds(actual_physical), bounds(expected_physical));
        const auto actual_vector = vector.range(child, intersection_policy, 2u);
        ARIADNE_TESTING_EXPECT_SAME(bounds(actual_vector[0u]), bounds(expected_physical));
        ARIADNE_TESTING_EXPECT_SAME(bounds(actual_vector[1u]), bounds(expected_physical));
        ARIADNE_TESTING_PROVE(bounds(actual_physical).precision() == pr);
        const BoundingPolicy no_bernstein({BoundingMethod::Taylor, BoundingMethod::Chebyshev});
        ARIADNE_TESTING_EXPECT_EXCEPTION(model.range(no_bernstein, 1u));
        ARIADNE_TESTING_EXPECT_EXCEPTION(BoundingPolicy(std::vector<BoundingMethod>{}));
        ARIADNE_TESTING_EXPECT_EXCEPTION((BoundingPolicy({BoundingMethod::Taylor, BoundingMethod::Taylor})));
        // Use an unassigned value, not the former ordinal of Combined.
        ARIADNE_TESTING_EXPECT_EXCEPTION(BoundingPolicy({static_cast<BoundingMethod>(99)}));
        const VectorScaledFunctionPatch<M> empty(0u, domain, model.properties());
        ARIADNE_TESTING_EXPECT_EQUAL(empty.range(child, pair, 2u).dimension(), 0u);
        ARIADNE_TESTING_EXPECT_EXCEPTION(empty.range(child, no_bernstein, 1u));
        ARIADNE_TESTING_PROVE(same(model, saved));
    }

    //! \brief Validate independent choices and explicit capability rejection.
    void test_configuration() {
        using C = PolynomialModelConfiguration;
        for (auto approximation: {ApproximationMethod::Taylor, ApproximationMethod::Chebyshev, ApproximationMethod::Bernstein}) {
            for (auto basis: {PolynomialBasis::Taylor, PolynomialBasis::Chebyshev, PolynomialBasis::Bernstein}) {
                for (auto method: {BoundingMethod::Taylor, BoundingMethod::Chebyshev, BoundingMethod::Bernstein}) {
                    const SizeType depth = method == BoundingMethod::Bernstein ? 2u : 0u;
                    const C config(approximation, basis, method, depth);
                    ARIADNE_TESTING_PROVE(config.approximation_method() == approximation);
                    ARIADNE_TESTING_PROVE(config.polynomial_basis() == basis);
                    ARIADNE_TESTING_PROVE(std::get<BoundingMethod>(config.bounding_selection()) == method);
                    ARIADNE_TESTING_EXPECT_EQUAL(config.subdivision_depth(), depth);
                }
                const BoundingPolicy all({BoundingMethod::Taylor, BoundingMethod::Chebyshev, BoundingMethod::Bernstein});
                const C intersection(approximation, basis, all, 3u);
                ARIADNE_TESTING_PROVE(std::get<BoundingPolicy>(intersection.bounding_selection()).methods() == all.methods());
                ARIADNE_TESTING_EXPECT_EQUAL(intersection.subdivision_depth(), 3u);
            }
        }
        const C t = C::taylor();
        const C c = C::chebyshev();
        ARIADNE_TESTING_PROVE(t.approximation_method() == ApproximationMethod::Taylor && t.polynomial_basis() == PolynomialBasis::Taylor);
        ARIADNE_TESTING_PROVE(std::get<BoundingMethod>(t.bounding_selection()) == BoundingMethod::Taylor);
        ARIADNE_TESTING_PROVE(c.approximation_method() == ApproximationMethod::Chebyshev && c.polynomial_basis() == PolynomialBasis::Chebyshev);
        ARIADNE_TESTING_PROVE(std::get<BoundingMethod>(c.bounding_selection()) == BoundingMethod::Chebyshev);
        ARIADNE_TESTING_EXPECT_EQUAL(t.subdivision_depth(), 0u);
        ARIADNE_TESTING_EXPECT_EQUAL(c.subdivision_depth(), 0u);
        const C b = C::bernstein();
        ARIADNE_TESTING_PROVE(b.approximation_method() == ApproximationMethod::Bernstein && b.polynomial_basis() == PolynomialBasis::Bernstein);
        ARIADNE_TESTING_PROVE(std::get<BoundingMethod>(b.bounding_selection()) == BoundingMethod::Bernstein);
        ARIADNE_TESTING_EXPECT_EXCEPTION(C(static_cast<ApproximationMethod>(99), PolynomialBasis::Taylor, BoundingMethod::Taylor));
        ARIADNE_TESTING_EXPECT_EXCEPTION(C(ApproximationMethod::Taylor, static_cast<PolynomialBasis>(99), BoundingMethod::Taylor));
        ARIADNE_TESTING_EXPECT_EXCEPTION(C(ApproximationMethod::Taylor, PolynomialBasis::Taylor, static_cast<BoundingMethod>(99)));
        ARIADNE_TESTING_EXPECT_EXCEPTION(C(ApproximationMethod::Chebyshev, PolynomialBasis::Taylor, BoundingMethod::Taylor, 1u));
        const BoundingPolicy no_bernstein({BoundingMethod::Taylor, BoundingMethod::Chebyshev});
        ARIADNE_TESTING_EXPECT_EXCEPTION(C(ApproximationMethod::Taylor, PolynomialBasis::Chebyshev, no_bernstein, 1u));
    }

    void test_taylor() {
        check<ValidatedBoundsTaylorModelDP, false>(dp);
        check<ValidatedIntervalTaylorModelDP, false>(dp);
        check<ValidatedBoundsTaylorModelMP, false>(MultiplePrecision(128u));
        check<ValidatedIntervalTaylorModelMP, false>(MultiplePrecision(128u));
    }
    void test_chebyshev() {
        check<ValidatedBoundsChebyshevModelDP, true>(dp);
        check<ValidatedIntervalChebyshevModelDP, true>(dp);
        check<ValidatedBoundsChebyshevModelMP, true>(MultiplePrecision(128u));
        check<ValidatedIntervalChebyshevModelMP, true>(MultiplePrecision(128u));
    }
};

int main(int argc, char** argv) {
    ARIADNE_TESTING_SUITE("test_explicit_model_bounding");
    ARIADNE_TESTING_ADD_TEST(TestExplicitModelBounding, test_configuration);
    ARIADNE_TESTING_ADD_TEST(TestExplicitModelBounding, test_taylor);
    ARIADNE_TESTING_ADD_TEST(TestExplicitModelBounding, test_chebyshev);
    return ARIADNE_TESTING_RUN_TESTS_WITH_ARGS(argc, argv);
}
