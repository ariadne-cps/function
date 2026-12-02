/***************************************************************************
 *            tests/test_taylor_remainder_policy.cpp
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

/** @file tests/test_taylor_remainder_policy.cpp
 *  @brief Analytic tests of vector Taylor functions with symbolic remainders.
 */

#include <type_traits>

#include "function/taylor_remainder_policy.hpp"
#include "ariadne-testing.hpp"

using namespace Ariadne;

namespace {

// The interval specializations must be the same types, not derived or
// wrapped equivalents of equal size. The legacy alias remains deducible.
static_assert(std::is_same_v<ValidatedVectorTaylorFunction<FloatDP>,
                             ValidatedVectorMultivariateTaylorFunctionModelDP>);
static_assert(std::is_same_v<ValidatedVectorTaylorFunction<FloatMP, IntervalRemainderPolicy>,
                             ValidatedVectorMultivariateTaylorFunctionModelMP>);
static_assert(!std::is_same_v<ValidatedVectorTaylorFunction<FloatDP, SymbolicRemainderPolicy>,
                              ValidatedVectorMultivariateTaylorFunctionModelDP>);
static_assert(sizeof(ValidatedVectorTaylorFunction<FloatDP>) ==
              sizeof(ValidatedVectorMultivariateTaylorFunctionModelDP));


//! \brief Exercise the vector wrapper in both supported precisions.
class TestTaylorRemainderPolicy : public Ariadne::Testing::ContextFixture {
  public:
    using ContextFixture::ContextFixture;

    //! \brief Transfer scalar errors exactly once, with physical coordinates.
    template<class PR>
    void check_conversion(PR precision) {
        using F = ValidatedVectorTaylorFunction<Float<PR>, SymbolicRemainderPolicy>;
        using P = typename F::Polynomial;
        using X = typename F::Bounds;
        using Raw = typename F::Raw;
        using E = typename P::ErrorType;
        const Raw zero(0u, precision);
        const X one(1u, precision);
        const X quarter = one / X(4u, precision);
        const X eighth = one / X(8u, precision);
        const Sweeper<Raw> sweeper = TrivialSweeper<Raw>(precision);
        const BoxDomainType domain{{2, 6}, {-3, 1}};
        P original = P::identity(domain, sweeper);
        original.model(0u).set_error(E(quarter.upper_raw()));
        original.model(1u).set_error(E(eighth.upper_raw()));

        const P conventional_policy = make_taylor_function_with_remainder(original, IntervalRemainderPolicy{});
        ARIADNE_TESTING_PROVE(same(conventional_policy, original));
        const F function = make_taylor_function_with_remainder(original, SymbolicRemainderPolicy(32u));
        ARIADNE_TESTING_EXPECT_EQUAL(function.remainder_policy().max_generators, 32u);
        ARIADNE_TESTING_EXPECT_EQUAL(function.argument_size(), 2u);
        ARIADNE_TESTING_EXPECT_EQUAL(function.result_size(), 2u);
        ARIADNE_TESTING_PROVE(function.domain() == domain);
        ARIADNE_TESTING_PROVE(function.polynomial_part().model(0u).error().raw() == zero);
        ARIADNE_TESTING_PROVE(function.polynomial_part().model(1u).error().raw() == zero);
        ARIADNE_TESTING_PROVE(original.model(0u).error().raw() == quarter.upper_raw());
        ARIADNE_TESTING_EXPECT_EQUAL(function.symbolic_remainder().number_of_generators(), 2u);
        const Vector<Raw> direction(2u, Raw(1u, precision));
        ARIADNE_TESTING_PROVE(function.symbolic_remainder().support(direction).raw() ==
                              (quarter + eighth).upper_raw());

        Vector<X> arguments(2u, X(-1, precision));
        arguments[0u] = X(3u, precision);
        const auto evaluated = function.evaluate(arguments);
        const auto conventional = original(arguments);
        for (SizeType i = 0u; i != 2u; ++i) {
            ARIADNE_TESTING_PROVE(evaluated[i].lower_raw() == conventional[i].lower_raw());
            ARIADNE_TESTING_PROVE(evaluated[i].upper_raw() == conventional[i].upper_raw());
        }
        const P materialized = function.materialize();
        const auto materialized_values = materialized(arguments);
        for (SizeType i = 0u; i != 2u; ++i) {
            ARIADNE_TESTING_PROVE(materialized_values[i].lower_raw() <= conventional[i].lower_raw());
            ARIADNE_TESTING_PROVE(materialized_values[i].upper_raw() >= conventional[i].upper_raw());
        }
        const F reconstructed = F::from_taylor_function(materialized, SymbolicRemainderPolicy(32u));
        ARIADNE_TESTING_PROVE(reconstructed.symbolic_remainder().support(direction).raw() ==
                              (quarter + eighth).upper_raw());
        const auto range = function.range();
        ARIADNE_TESTING_PROVE(range[0u].lower_bound().raw() == (X(2u, precision) - quarter).lower_raw());
        ARIADNE_TESTING_PROVE(range[0u].upper_bound().raw() == (X(6u, precision) + quarter).upper_raw());

        const BoxDomainType subdomain{{2, 4}, {-2, 0}};
        const F restricted = restriction(function, subdomain);
        ARIADNE_TESTING_PROVE(restricted.domain() == subdomain);
        const auto restricted_values = restricted.evaluate(arguments);
        ARIADNE_TESTING_PROVE(restricted_values[0u].lower_raw() <= conventional[0u].lower_raw());
        ARIADNE_TESTING_PROVE(restricted_values[0u].upper_raw() >= conventional[0u].upper_raw());
        ARIADNE_TESTING_EXPECT_EXCEPTION(function.restriction(BoxDomainType{{1, 4}, {-2, 0}}));
    }

    //! \brief Preserve a shared generator under a rectangular difference map.
    template<class PR>
    void check_correlations(PR precision) {
        using F = ValidatedVectorTaylorFunction<Float<PR>, SymbolicRemainderPolicy>;
        using P = typename F::Polynomial;
        using R = typename F::Remainder;
        using X = typename F::Bounds;
        using Raw = typename F::Raw;
        const Raw zero(0u, precision);
        const X quarter = X(1u, precision) / X(4u, precision);
        const Sweeper<Raw> sweeper = TrivialSweeper<Raw>(precision);
        const BoxDomainType domain{{2, 6}, {-3, 1}};
        const P polynomial = P::identity(domain, sweeper);
        const R remainder(Vector<Raw>(2u, zero), Matrix<Raw>(2u, 1u, quarter.upper_raw()),
                          Vector<Raw>(2u, zero));
        const F function(polynomial, remainder, SymbolicRemainderPolicy(32u));
        Vector<X> arguments(2u, X(-1, precision));
        arguments[0u] = X(3u, precision);
        Matrix<Raw> difference(1u, 2u, Raw(1u, precision));
        difference[0u][1u] = Raw(-1, precision);
        const F mapped = function.linear_image(difference);
        ARIADNE_TESTING_EXPECT_EQUAL(mapped.result_size(), 1u);
        const auto mapped_values = mapped.evaluate(arguments);
        ARIADNE_TESTING_PROVE(mapped_values[0u].lower_raw() == Raw(4u, precision));
        ARIADNE_TESTING_PROVE(mapped_values[0u].upper_raw() == Raw(4u, precision));

        const F ordinary = F::from_taylor_function(function.materialize(), SymbolicRemainderPolicy(32u));
        const auto boxed_values = ordinary.linear_image(difference).evaluate(arguments);
        ARIADNE_TESTING_PROVE(boxed_values[0u].lower_raw() == (X(4u, precision) - quarter - quarter).lower_raw());
        ARIADNE_TESTING_PROVE(boxed_values[0u].upper_raw() == (X(4u, precision) + quarter + quarter).upper_raw());
        F compressed(function);
        compressed.reduce_remainder(0u);
        ARIADNE_TESTING_EXPECT_EQUAL(compressed.symbolic_remainder().number_of_generators(), 0u);
        const auto compressed_values = compressed.linear_image(difference).evaluate(arguments);
        ARIADNE_TESTING_PROVE(compressed_values[0u].lower_raw() == boxed_values[0u].lower_raw());
        ARIADNE_TESTING_PROVE(compressed_values[0u].upper_raw() == boxed_values[0u].upper_raw());

        // The interval matrix overload must enclose all allowed point maps.
        const Matrix<X> uncertain(1u, 2u, X(-1, 1, precision));
        const auto uncertain_values = function.linear_image(uncertain).evaluate(arguments);
        ARIADNE_TESTING_PROVE(uncertain_values[0u].lower_raw() <= Raw(-4, precision));
        ARIADNE_TESTING_PROVE(uncertain_values[0u].upper_raw() >= Raw(4u, precision));
        ARIADNE_TESTING_EXPECT_EXCEPTION(F(polynomial, R(1u, precision), SymbolicRemainderPolicy(32u)));

        // Standard matrix multiplication and call syntax share the same
        // polynomial path, while the symbolic remainder cancels exactly.
        Matrix<X> difference_bounds(1u, 2u, X(1u, precision));
        difference_bounds[0u][1u] = X(-1, precision);
        const F common_mapped = difference_bounds * function;
        const auto common_values = common_mapped(arguments);
        ARIADNE_TESTING_PROVE(common_values[0u].lower_raw() == Raw(4u, precision));
        ARIADNE_TESTING_PROVE(common_values[0u].upper_raw() == Raw(4u, precision));
        const auto legacy_values = (difference_bounds * function.materialize())(arguments);
        ARIADNE_TESTING_PROVE(legacy_values[0u].lower_raw() < common_values[0u].lower_raw());
        ARIADNE_TESTING_PROVE(legacy_values[0u].upper_raw() > common_values[0u].upper_raw());
        ARIADNE_TESTING_EXPECT_EQUAL(compressed.remainder_policy().max_generators, 0u);
        ARIADNE_TESTING_EXPECT_EQUAL(compressed.linear_image(difference).symbolic_remainder().number_of_generators(), 0u);

        const F sum = function + function;
        const auto sum_values = sum(arguments);
        ARIADNE_TESTING_PROVE(sum_values[0u].lower_raw() == (X(6u, precision) - quarter - quarter).lower_raw());
        ARIADNE_TESTING_PROVE(sum_values[0u].upper_raw() == (X(6u, precision) + quarter + quarter).upper_raw());

        const F fixed = partial_evaluate(function, 0u, X(3u, precision));
        const auto fixed_values = fixed(Vector<X>(1u, X(-1, precision)));
        const auto initial_values = function(arguments);
        ARIADNE_TESTING_PROVE(fixed_values[0u].lower_raw() == initial_values[0u].lower_raw());
        ARIADNE_TESTING_PROVE(fixed_values[0u].upper_raw() == initial_values[0u].upper_raw());
        const auto parts = split(function, 0u);
        const auto lower_values = parts.first(arguments);
        ARIADNE_TESTING_PROVE(lower_values[0u].lower_raw() == initial_values[0u].lower_raw());
        ARIADNE_TESTING_PROVE(lower_values[0u].upper_raw() == initial_values[0u].upper_raw());

        const F zero_budget(polynomial, remainder, SymbolicRemainderPolicy(0u));
        ARIADNE_TESTING_EXPECT_EQUAL(zero_budget.symbolic_remainder().number_of_generators(), 0u);
        const auto zero_budget_values = (difference_bounds * zero_budget)(arguments);
        ARIADNE_TESTING_PROVE(zero_budget_values[0u].lower_raw() == legacy_values[0u].lower_raw());
        ARIADNE_TESTING_PROVE(zero_budget_values[0u].upper_raw() == legacy_values[0u].upper_raw());
    }

    void test_double_precision() {
        check_conversion(dp);
        check_correlations(dp);
    }

    void test_multiple_precision() {
        const MultiplePrecision precision(80u);
        check_conversion(precision);
        check_correlations(precision);
    }
};

} // namespace

int main(int argc, char** argv) {
    ARIADNE_TESTING_SUITE("test_taylor_remainder_policy");
    ARIADNE_TESTING_ADD_TEST(TestTaylorRemainderPolicy, test_double_precision);
    ARIADNE_TESTING_ADD_TEST(TestTaylorRemainderPolicy, test_multiple_precision);
    return ARIADNE_TESTING_RUN_TESTS_WITH_ARGS(argc, argv);
}
