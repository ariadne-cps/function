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

#include <limits>
#include <stdexcept>
#include <type_traits>

#include "function/taylor_parameter_change.hpp"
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
        const BoxDomainType domain{
            { 2, 6},
            {-3, 1}
        };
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

        const BoxDomainType subdomain{
            { 2, 4},
            {-2, 0}
        };
        const F restricted = restriction(function, subdomain);
        ARIADNE_TESTING_PROVE(restricted.domain() == subdomain);
        const auto restricted_values = restricted.evaluate(arguments);
        ARIADNE_TESTING_PROVE(restricted_values[0u].lower_raw() <= conventional[0u].lower_raw());
        ARIADNE_TESTING_PROVE(restricted_values[0u].upper_raw() >= conventional[0u].upper_raw());
        ARIADNE_TESTING_EXPECT_EXCEPTION(function.restriction(BoxDomainType{
            { 1, 4},
            {-2, 0}
        }));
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
        const BoxDomainType domain{
            { 2, 6},
            {-3, 1}
        };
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

    //! \brief Check physical-coordinate affine cancellation and nonlinear transport.
    template<class PR>
    void check_composition(PR precision) {
        using Raw = Float<PR>;
        using X = FloatBounds<PR>;
        using F = ValidatedVectorTaylorFunction<Raw, SymbolicRemainderPolicy>;
        using P = typename F::Polynomial;
        using R = typename F::Remainder;
        using E = typename P::ErrorType;
        const Raw zero(0u, precision);
        const X one(1u, precision);
        const X quarter = one / X(4u, precision);
        const X eighth = one / X(8u, precision);
        const Sweeper<Raw> sweeper = TrivialSweeper<Raw>(precision);
        const BoxDomainType inner_domain{
            { 3, 5},
            {-1, 1}
        };
        const BoxDomainType outer_domain{
            { 2, 6},
            {-4, 4}
        };
        const P identity = P::identity(inner_domain, sweeper);
        const R shared(Vector<Raw>(2u, zero), Matrix<Raw>(2u, 1u, quarter.upper_raw()),
                       Vector<Raw>(2u, zero));
        const F inner(identity, shared, SymbolicRemainderPolicy(32u));

        // Distinct physical scaling factors (2 and 4). The first output
        // is exactly x-y, so its shared remainder cancels. The second
        // is x+(x-4)^2 with an additional independent scalar error 1/8.
        const P coordinates = P::identity(outer_domain, sweeper);
        const auto x = coordinates[0u];
        const auto y = coordinates[1u];
        P outer({x - y, x + sqr(x - X(4u, precision))});
        outer.model(1u).set_error(E(eighth.upper_raw()));
        const F result = compose(outer, inner);
        TaylorCompositionDetail::Diagnostics<PR> diagnostics(precision);
        diagnostics.capture_symbolic = true;
        const F diagnosed = [&] {
            const TaylorCompositionDetail::Scope<PR> scope(&diagnostics);
            return compose(outer, inner);
        }();
        ARIADNE_TESTING_PROVE(diagnostics.scalar_samples == nullptr);
        ARIADNE_TESTING_EXPECT_EQUAL(diagnostics.symbolic_samples.size(), 1u);
        if (diagnostics.symbolic_samples.size() == 1u) {
            const auto& sample = diagnostics.symbolic_samples.front();
            ARIADNE_TESTING_EXPECT_EQUAL(sample.scalars.size(), 2u);
            ARIADNE_TESTING_EXPECT_EQUAL(sample.input_bounds.size(), 2u);
            ARIADNE_TESTING_EXPECT_EQUAL(sample.transported_bounds.size(), 2u);
            ARIADNE_TESTING_EXPECT_EQUAL(sample.result_bounds.size(), 2u);
            ARIADNE_TESTING_EXPECT_EQUAL(sample.terms.size(), 2u);
            if (sample.scalars.size() == 2u && sample.input_bounds.size() == 2u &&
                sample.transported_bounds.size() == 2u && sample.result_bounds.size() == 2u &&
                sample.terms.size() == 2u) {
                ARIADNE_TESTING_PROVE(sample.scalars[0u].outer_error.raw() == zero);
                ARIADNE_TESTING_PROVE(sample.scalars[1u].outer_error.raw() == eighth.upper_raw());
                ARIADNE_TESTING_PROVE(sample.input_bounds[0u].second == quarter.upper_raw());
                ARIADNE_TESTING_PROVE(sample.transported_bounds[0u].first == zero);
                ARIADNE_TESTING_PROVE(sample.transported_bounds[0u].second == zero);
                ARIADNE_TESTING_PROVE(sample.result_bounds[0u].first == zero);
                ARIADNE_TESTING_PROVE(sample.result_bounds[0u].second == zero);
                const auto diagnosed_box = diagnosed.symbolic_remainder().bounding_box();
                const auto original_box = result.symbolic_remainder().bounding_box();
                for (SizeType i = 0u; i != 2u; ++i) {
                    const X a = cast_singleton(diagnosed_box[i]);
                    const X b = cast_singleton(original_box[i]);
                    ARIADNE_TESTING_PROVE(sample.result_bounds[i].first == a.lower_raw());
                    ARIADNE_TESTING_PROVE(sample.result_bounds[i].second == a.upper_raw());
                    ARIADNE_TESTING_PROVE(a.lower_raw() == b.lower_raw());
                    ARIADNE_TESTING_PROVE(a.upper_raw() == b.upper_raw());
                    ARIADNE_TESTING_EXPECT_EQUAL(sample.terms[i], result.polynomial_part().model(i).number_of_terms());
                }
            }
        }
        ARIADNE_TESTING_EXPECT_EQUAL(result.remainder_policy().max_generators, 32u);
        ARIADNE_TESTING_PROVE(result.domain() == inner_domain);
        const Vector<Raw> first_axis({Raw(1u, precision), zero});
        const Vector<Raw> second_axis({zero, Raw(1u, precision)});
        ARIADNE_TESTING_PROVE(result.symbolic_remainder().support(first_axis).raw() == zero);
        ARIADNE_TESTING_PROVE(result.symbolic_remainder().support(second_axis).raw() <= Raw(1u, precision));
        ARIADNE_TESTING_PROVE(result.polynomial_part().model(1u).error().raw() == zero);
        ARIADNE_TESTING_PROVE(outer.model(1u).error().raw() == eighth.upper_raw());

        // Test the nonlinear enclosure at the endpoints and interior
        // of both the physical argument and the shared error coefficient.
        for (const int argument: {3, 4, 5}) {
            Vector<X> point(2u, X(0u, precision));
            point[0u] = X(argument, precision);
            const auto enclosure = result(point);
            ARIADNE_TESTING_PROVE(enclosure[0u].lower_raw() == Raw(argument, precision));
            ARIADNE_TESTING_PROVE(enclosure[0u].upper_raw() == Raw(argument, precision));
            for (const int coefficient: {-1, 0, 1}) {
                const X displaced = X(argument, precision) + X(coefficient, precision) * quarter;
                const X exact_value = displaced + sqr(displaced - X(4u, precision));
                ARIADNE_TESTING_PROVE(enclosure[1u].lower_raw() <= (exact_value - eighth).lower_raw());
                ARIADNE_TESTING_PROVE(enclosure[1u].upper_raw() >= (exact_value + eighth).upper_raw());
            }
        }

        // The conventional composition loses the shared-error cancellation.
        const auto boxed = compose(outer, inner.materialize());
        Vector<X> centre(2u, X(0u, precision));
        centre[0u] = X(4u, precision);
        const auto boxed_value = boxed(centre);
        ARIADNE_TESTING_PROVE(boxed_value[0u].lower_raw() < Raw(4u, precision));
        ARIADNE_TESTING_PROVE(boxed_value[0u].upper_raw() > Raw(4u, precision));

        // An affine outer patch with a scalar error must include that
        // error once, not once for composition and once for propagation.
        P affine({x - y});
        affine.model(0u).set_error(E(eighth.upper_raw()));
        const F affine_result = compose(affine, inner);
        const auto affine_value = affine_result(centre);
        ARIADNE_TESTING_PROVE(affine_value[0u].lower_raw() == (X(4u, precision) - eighth).lower_raw());
        ARIADNE_TESTING_PROVE(affine_value[0u].upper_raw() == (X(4u, precision) + eighth).upper_raw());
        const F symbolic_outer = F::from_taylor_function(affine, SymbolicRemainderPolicy(8u));
        const auto symbolic_value = compose(symbolic_outer, inner)(centre);
        ARIADNE_TESTING_PROVE(symbolic_value[0u].lower_raw() == affine_value[0u].lower_raw());
        ARIADNE_TESTING_PROVE(symbolic_value[0u].upper_raw() == affine_value[0u].upper_raw());

        // The ordinary polynomial composition is reused when R is zero.
        const F exact_inner = F::from_taylor_function(identity, SymbolicRemainderPolicy(32u));
        const auto exact_composition = compose(outer, exact_inner)(centre);
        const auto direct_composition = compose(outer, identity)(centre);
        ARIADNE_TESTING_PROVE(exact_composition[1u].lower_raw() == direct_composition[1u].lower_raw());
        ARIADNE_TESTING_PROVE(exact_composition[1u].upper_raw() == direct_composition[1u].upper_raw());

        // The full perturbed range must fit the outer domain, not only p.
        const P narrow = P::identity(inner_domain, sweeper);
        ARIADNE_TESTING_EXPECT_EXCEPTION(compose(narrow, inner));
    }

    //! \brief Cover non-dyadic physical derivatives and singleton coordinates.
    template<class PR>
    void check_composition_scaling(PR precision) {
        using Raw = Float<PR>;
        using X = FloatBounds<PR>;
        using F = ValidatedVectorTaylorFunction<Raw, SymbolicRemainderPolicy>;
        using P = typename F::Polynomial;
        using R = typename F::Remainder;
        const X one(1u, precision);
        const X quarter = one / X(4u, precision);
        const Raw zero(0u, precision);
        const Sweeper<Raw> sweeper = TrivialSweeper<Raw>(precision);
        const BoxDomainType outer_domain{
            {0, 6},
            {2, 2}
        };
        const BoxDomainType inner_domain{
            {-1, 1}
        };

        // q=(x-3)/3 in physical coordinates, with exact normalized
        // coefficient one. Its physical coefficient is not dyadic.
        P outer(1u, outer_domain, sweeper);
        outer.model(0u).set_gradient(0u, Raw(1u, precision));
        Vector<X> constants(2u, X(2u, precision));
        constants[0u] = X(3u, precision);
        const P polynomial = P::constant(inner_domain, constants, sweeper);
        Matrix<Raw> generators(2u, 1u, zero);
        generators[0u][0u] = quarter.upper_raw();
        const R remainder(Vector<Raw>(2u, zero), generators, Vector<Raw>(2u, zero));
        const F inner(polynomial, remainder, SymbolicRemainderPolicy(32u));
        const F composed = compose(outer, inner);
        const auto values = composed(Vector<X>(1u, X(0u, precision)));
        const X exact_radius = one / X(12u, precision);
        ARIADNE_TESTING_PROVE(values[0u].lower_raw() <= (-exact_radius).lower_raw());
        ARIADNE_TESTING_PROVE(values[0u].upper_raw() >= exact_radius.upper_raw());
        ARIADNE_TESTING_PROVE(values[0u].upper_raw() < (one / X(8u, precision)).lower_raw());

        // Reject uncertainty in a singleton coordinate.
        generators[1u][0u] = quarter.upper_raw();
        const R invalid(Vector<Raw>(2u, zero), generators, Vector<Raw>(2u, zero));
        const F outside(polynomial, invalid, SymbolicRemainderPolicy(32u));
        ARIADNE_TESTING_EXPECT_EXCEPTION(compose(outer, outside));
    }

    //! \brief Recondition with one common argument per generator, including
    //! an independent residual axis and an omitted zero column.
    template<class PR>
    void check_expose_remainder(PR precision) {
        using Raw = Float<PR>;
        using X = FloatBounds<PR>;
        using F = ValidatedVectorTaylorFunction<Raw, SymbolicRemainderPolicy>;
        using P = typename F::Polynomial;
        using R = typename F::Remainder;
        const Raw zero(0u, precision);
        const Raw quarter((X(1u, precision) / X(4u, precision)).upper_raw());
        const Raw eighth((X(1u, precision) / X(8u, precision)).upper_raw());
        const Sweeper<Raw> sweeper = TrivialSweeper<Raw>(precision);
        const BoxDomainType domain{
            {-1, 1},
            {-1, 1}
        };
        Matrix<Raw> generators(2u, 2u, zero);
        generators[0u][0u] = quarter;
        generators[1u][0u] = quarter;
        const R remainder(Vector<Raw>({eighth, zero}), generators,
                          Vector<Raw>({zero, eighth}));
        const F function(P::identity(domain, sweeper), remainder, SymbolicRemainderPolicy(32u));
        const P exposed = function.expose_remainder();
        ARIADNE_TESTING_EXPECT_EQUAL(exposed.argument_size(), 4u);
        ARIADNE_TESTING_EXPECT_EQUAL(exposed.result_size(), 2u);
        ARIADNE_TESTING_PROVE(exposed.domain() ==
                              product(domain, BoxDomainType(2u, IntervalDomainType(-1, 1))));
        Matrix<X> difference(1u, 2u, X(1u, precision));
        difference[0u][1u] = X(-1, precision);
        const P projected = difference * exposed;
        for (const int shared: {-1, 0, 1}) {
            for (const int independent: {-1, 0, 1}) {
                Vector<X> arguments({X(0u, precision), X(0u, precision),
                                     X(shared, precision), X(independent, precision)});
                const auto values = exposed(arguments);
                const X expected_x = X(eighth) + X(shared, precision) * X(quarter);
                const X expected_y = X(shared, precision) * X(quarter) +
                                     X(independent, precision) * X(eighth);
                ARIADNE_TESTING_PROVE(values[0u].lower_raw() == expected_x.lower_raw());
                ARIADNE_TESTING_PROVE(values[0u].upper_raw() == expected_x.upper_raw());
                ARIADNE_TESTING_PROVE(values[1u].lower_raw() == expected_y.lower_raw());
                ARIADNE_TESTING_PROVE(values[1u].upper_raw() == expected_y.upper_raw());
                const auto value = projected(arguments)[0u];
                const X expected = X(eighth) - X(independent, precision) * X(eighth);
                ARIADNE_TESTING_PROVE(value.lower_raw() == expected.lower_raw());
                ARIADNE_TESTING_PROVE(value.upper_raw() == expected.upper_raw());
            }
        }
        const F partial = expose_remainder(function, 1u);
        ARIADNE_TESTING_EXPECT_EQUAL(partial.argument_size(), 3u);
        ARIADNE_TESTING_EXPECT_EQUAL(partial.symbolic_remainder().number_of_generators(), 0u);
        ARIADNE_TESTING_PROVE(partial.symbolic_remainder().centre()[0u] == eighth);
        ARIADNE_TESTING_PROVE(partial.symbolic_remainder().error()[1u] == eighth);
        const auto partial_values = partial(Vector<X>({X(0u, precision), X(0u, precision), X(1u, precision)}));
        ARIADNE_TESTING_PROVE(partial_values[0u].lower_raw() == (X(quarter) + X(eighth)).lower_raw());
        ARIADNE_TESTING_PROVE(partial_values[1u].lower_raw() == (X(quarter) - X(eighth)).lower_raw());
        ARIADNE_TESTING_PROVE(partial_values[1u].upper_raw() == (X(quarter) + X(eighth)).upper_raw());

        Matrix<Raw> three_directions(2u, 3u, zero);
        three_directions[0u][0u] = quarter;
        three_directions[1u][1u] = quarter;
        three_directions[0u][2u] = eighth;
        three_directions[1u][2u] = eighth;
        const F hexagon(P::identity(domain, sweeper),
                        R(Vector<Raw>(2u, zero), three_directions, Vector<Raw>(2u, zero)),
                        SymbolicRemainderPolicy(32u));
        ARIADNE_TESTING_EXPECT_EQUAL(expose_remainder(hexagon).argument_size(), 5u);
        const F two_parameters = expose_remainder(hexagon, 2u);
        ARIADNE_TESTING_EXPECT_EQUAL(two_parameters.argument_size(), 4u);
        ARIADNE_TESTING_EXPECT_EQUAL(two_parameters.symbolic_remainder().number_of_generators(), 1u);
        ARIADNE_TESTING_PROVE(two_parameters.symbolic_remainder().generators()[0u][0u] == eighth);
        ARIADNE_TESTING_PROVE(two_parameters.symbolic_remainder().generators()[1u][0u] == eighth);

        P interval = P::identity(domain, sweeper);
        interval.model(0u).set_error(Error<Raw>(quarter));
        interval.model(1u).set_error(Error<Raw>(eighth));
        const P interval_partial = expose_remainder(interval, 1u);
        ARIADNE_TESTING_EXPECT_EQUAL(interval_partial.argument_size(), 3u);
        ARIADNE_TESTING_PROVE(interval_partial.model(0u).error().raw() == zero);
        ARIADNE_TESTING_PROVE(interval_partial.model(1u).error().raw() == eighth);
        const P interval_full = expose_remainder(interval);
        ARIADNE_TESTING_EXPECT_EQUAL(interval_full.argument_size(), 4u);
        ARIADNE_TESTING_PROVE(interval_full.model(1u).error().raw() == zero);
        const auto independent = interval_full(Vector<X>({X(0u, precision), X(0u, precision),
                                                          X(1u, precision), X(-1, precision)}));
        ARIADNE_TESTING_PROVE(independent[0u].lower_raw() == quarter);
        ARIADNE_TESTING_PROVE(independent[0u].upper_raw() == quarter);
        ARIADNE_TESTING_PROVE(independent[1u].lower_raw() == neg(eighth));
        ARIADNE_TESTING_PROVE(independent[1u].upper_raw() == neg(eighth));

        const auto exact = F::from_taylor_function(P::identity(domain, sweeper),
                                                   SymbolicRemainderPolicy(32u));
        ARIADNE_TESTING_PROVE(same(exact.expose_remainder(), exact.polynomial_part()));
        const F centred(P::identity(domain, sweeper),
                        R(Vector<Raw>({eighth, zero}), Matrix<Raw>(2u, 0u, zero),
                          Vector<Raw>(2u, zero)),
                        SymbolicRemainderPolicy(32u));
        const auto shifted = centred.expose_remainder();
        ARIADNE_TESTING_PROVE(shifted.domain() == domain);
        const auto values = shifted(Vector<X>(2u, X(0u, precision)));
        ARIADNE_TESTING_PROVE(values[0u].lower_raw() == eighth);
        ARIADNE_TESTING_PROVE(values[0u].upper_raw() == eighth);
    }

    template<class PR>
    void check_discard_terms(PR precision) {
        using Raw = Float<PR>;
        using X = FloatBounds<PR>;
        using F = ValidatedVectorTaylorFunction<Raw, SymbolicRemainderPolicy>;
        using P = typename F::Polynomial;
        const Raw zero(0u, precision);
        const X one(1u, precision);
        const Raw half((one / X(2u, precision)).lower_raw());
        const Sweeper<Raw> sweeper = TrivialSweeper<Raw>(precision);
        const BoxDomainType domain{
            {-1, 1}
        };
        const P identity = P::identity(domain, sweeper);
        const auto coordinate = identity.get(0u);
        const auto square = coordinate * coordinate;
        const P polynomial = join(square, -square);
        const P interval = discard_terms(polynomial, {MultiIndex{2u}});
        ARIADNE_TESTING_EXPECT_EQUAL(interval.model(0u).number_of_terms(), 0u);
        ARIADNE_TESTING_EXPECT_EQUAL(interval.model(1u).number_of_terms(), 0u);
        ARIADNE_TESTING_PROVE(interval.model(0u).error().raw() == one.upper_raw());
        ARIADNE_TESTING_PROVE(interval.model(1u).error().raw() == one.upper_raw());
        ARIADNE_TESTING_EXPECT_EQUAL(expose_remainder(interval).argument_size(), 3u);
        const F original = F::from_taylor_function(polynomial, SymbolicRemainderPolicy(32u));
        const F discarded = original.discard_terms({MultiIndex{2u}, MultiIndex{2u}, MultiIndex{3u}});
        ARIADNE_TESTING_PROVE(discarded.domain() == domain);
        ARIADNE_TESTING_EXPECT_EQUAL(discarded.polynomial_part().model(0u).number_of_terms(), 0u);
        ARIADNE_TESTING_EXPECT_EQUAL(discarded.polynomial_part().model(1u).number_of_terms(), 0u);
        ARIADNE_TESTING_EXPECT_EQUAL(discarded.symbolic_remainder().number_of_generators(), 1u);
        ARIADNE_TESTING_PROVE(discarded.symbolic_remainder().centre()[0u] == half);
        ARIADNE_TESTING_PROVE(discarded.symbolic_remainder().centre()[1u] == neg(half));
        ARIADNE_TESTING_PROVE(discarded.symbolic_remainder().generators()[0u][0u] == half);
        ARIADNE_TESTING_PROVE(discarded.symbolic_remainder().generators()[1u][0u] == neg(half));
        ARIADNE_TESTING_PROVE(discarded.symbolic_remainder().error()[0u] == zero);
        ARIADNE_TESTING_PROVE(discarded.symbolic_remainder().error()[1u] == zero);
        ARIADNE_TESTING_EXPECT_EXCEPTION(original.discard_terms({
            MultiIndex{2u, 0u}
        }));

        const Matrix<X> sum(1u, 2u, one);
        const auto unchanged = expose_remainder(discarded, 0u);
        ARIADNE_TESTING_EXPECT_EQUAL(unchanged.argument_size(), 1u);
        ARIADNE_TESTING_EXPECT_EQUAL(unchanged.symbolic_remainder().number_of_generators(), 1u);
        const auto projected = unchanged.linear_image(sum)(Vector<X>({one}))[0u];
        ARIADNE_TESTING_PROVE(projected.lower_raw() == zero);
        ARIADNE_TESTING_PROVE(projected.upper_raw() == zero);

        const auto exposed = expose_remainder(discarded, 1u);
        ARIADNE_TESTING_EXPECT_EQUAL(exposed.argument_size(), 2u);
        ARIADNE_TESTING_EXPECT_EQUAL(exposed.symbolic_remainder().number_of_generators(), 0u);
        for (const int error: {-1, 1}) {
            const X expected(error == -1 ? 0u : 1u, precision);
            const auto values = exposed(Vector<X>({one, X(error, precision)}));
            ARIADNE_TESTING_PROVE(values[0u].lower_raw() == expected.lower_raw());
            ARIADNE_TESTING_PROVE(values[0u].upper_raw() == expected.upper_raw());
            ARIADNE_TESTING_PROVE(values[1u].lower_raw() == neg(expected.upper_raw()));
            ARIADNE_TESTING_PROVE(values[1u].upper_raw() == neg(expected.lower_raw()));
        }
    }

    //! \brief Transform the certified local error to physical space before
    //! reduction; the shared antisymmetric generator cancels under sum.
    template<class PR>
    void check_composed_linear_output(PR precision) {
        using Raw = Float<PR>;
        using X = FloatBounds<PR>;
        using F = ValidatedVectorTaylorFunction<Raw, SymbolicRemainderPolicy>;
        using P = typename F::Polynomial;
        using E = typename P::ErrorType;
        const Raw zero(0u, precision);
        const Raw quarter((X(1u, precision) / X(4u, precision)).upper_raw());
        const Raw eighth((X(1u, precision) / X(8u, precision)).upper_raw());
        const Sweeper<Raw> sweeper = TrivialSweeper<Raw>(precision);
        const BoxDomainType domain{
            {-1, 1},
            {-1, 1}
        };
        P outer = P::constant(domain, Vector<X>(2u, X(0u, precision)), sweeper);
        outer.model(0u).set_error(E(eighth));
        outer.model(1u).set_error(E(quarter));
        const F inner = F::from_taylor_function(P::identity(domain, sweeper),
                                                SymbolicRemainderPolicy(1u));
        Matrix<X> physical(2u, 2u, X(0u, precision));
        physical[0u][0u] = X(1u, precision);
        physical[0u][1u] = X(-1, precision);
        physical[1u][1u] = X(1u, precision);
        const auto result = compose_linear_image(physical, outer, inner);
        ARIADNE_TESTING_EXPECT_EQUAL(result.remainder_policy().max_generators, 1u);
        ARIADNE_TESTING_EXPECT_EQUAL(result.symbolic_remainder().number_of_generators(), 1u);
        const Vector<Raw> sum(2u, Raw(1u, precision));
        ARIADNE_TESTING_PROVE(result.symbolic_remainder().support(sum).raw() == eighth);
        ARIADNE_TESTING_PROVE(result.symbolic_remainder().support(
                                                             Vector<Raw>({Raw(1u, precision), zero}))
                                  .raw() == (X(quarter) + X(eighth)).upper_raw());
        const F correlated_outer = F::from_taylor_function(outer, SymbolicRemainderPolicy(32u));
        const auto correlated = compose_linear_image(physical, correlated_outer, inner);
        ARIADNE_TESTING_PROVE(correlated.symbolic_remainder().support(sum).raw() == eighth);
        ARIADNE_TESTING_PROVE(outer.model(1u).error().raw() == quarter);
    }

    //! \brief Independently certify local, Horner and affine-output arithmetic.
    template<class PR>
    void check_affine_composition_budget(PR precision) {
        using Raw = Float<PR>;
        using X = FloatBounds<PR>;
        using F = ValidatedVectorTaylorFunction<Raw, SymbolicRemainderPolicy>;
        using P = typename F::Polynomial;
        using R = typename F::Remainder;
        using E = typename P::ErrorType;
        const Raw zero(0u, precision);
        const Raw one(1u, precision);
        const Raw eighth((X(1u, precision) / X(8u, precision)).upper_raw());
        const Raw quarter((X(1u, precision) / X(4u, precision)).upper_raw());
        const Raw three_eighths((X(eighth) + X(quarter)).upper_raw());
        const BoxDomainType domain{
            {-1, 1},
            {-1, 1}
        };
        const Sweeper<Raw> sweeper = GradedPolicySweeper<Raw>(precision, 2u, GradedSweepMode::Threshold, zero);
        P outer = P::identity(domain, sweeper);
        outer.model(0u).set_error(E(eighth));
        outer.model(1u).set_error(E(quarter));
        Matrix<Raw> history(2u, 1u, zero);
        history[0u][0u] = quarter;
        history[1u][0u] = neg(quarter);
        const F inner(P::constant(domain, Vector<X>(2u, X(zero)), sweeper),
                      R(Vector<Raw>(2u, zero), history, Vector<Raw>(2u, zero)),
                      SymbolicRemainderPolicy(8u));
        Matrix<X> physical(2u, 2u, X(zero));
        physical[0u][0u] = X(one);
        physical[0u][1u] = X(one);
        physical[1u][0u] = X(one);
        physical[1u][1u] = X(-1, precision);
        const Vector<Raw> offset({Raw(2u, precision), Raw(-1, precision)});
        TaylorRemainderDetail::AffineCompositionBudgetReport<PR> report;
        const std::vector<Raw> exact_targets(2u, zero);
        const auto result = compose_affine_with_budget(physical, offset, outer, inner, exact_targets,
                                                       SymbolicRemainderPolicy(8u), report);
        ARIADNE_TESTING_PROVE(report.physical_certified);
        ARIADNE_TESTING_EXPECT_EQUAL(report.physical_total_error.size(), 2u);
        if (report.physical_total_error.size() == 2u) {
            for (SizeType i = 0u; i != 2u; ++i) {
                ARIADNE_TESTING_PROVE(report.physical_local_error[i] == three_eighths);
                ARIADNE_TESTING_PROVE(report.physical_horner_error[i] == zero);
                ARIADNE_TESTING_PROVE(report.physical_mapped_scalar_error[i] == three_eighths);
                ARIADNE_TESTING_PROVE(report.physical_output_arithmetic[i] == zero);
                ARIADNE_TESTING_PROVE(report.physical_total_error[i] == three_eighths);
            }
            ARIADNE_TESTING_PROVE(report.transported[0u].lower_raw() == zero);
            ARIADNE_TESTING_PROVE(report.transported[0u].upper_raw() == zero);
            ARIADNE_TESTING_PROVE(report.transported[1u].upper_raw() == (X(quarter) + X(quarter)).upper_raw());
        }
        ARIADNE_TESTING_PROVE(result.symbolic_remainder().support(Vector<Raw>({one, zero})).raw() == three_eighths);
        ARIADNE_TESTING_PROVE(outer.model(1u).error().raw() == quarter);
        ARIADNE_TESTING_EXPECT_EQUAL(inner.symbolic_remainder().number_of_generators(), 1u);

        // A nonrepresentable translation creates a fresh error even when
        // both local and Horner radii vanish. An |A|e-only check would accept zero.
        const Raw large(Ariadne::exp2(120), precision);
        const P constant = P::constant(domain, Vector<X>(1u, X(one)), sweeper);
        Matrix<X> unit(1u, 1u, X(one));
        const auto translated = compose_affine_with_budget(unit, Vector<Raw>(1u, large), constant, inner,
                                                           std::vector<Raw>{zero}, SymbolicRemainderPolicy(0u), report);
        ARIADNE_TESTING_PROVE(report.physical_certified);
        ARIADNE_TESTING_PROVE(report.physical_mapped_scalar_error[0u] == zero);
        ARIADNE_TESTING_PROVE(report.physical_output_arithmetic[0u] > zero);
        ARIADNE_TESTING_PROVE(report.physical_total_error[0u] == report.physical_output_arithmetic[0u]);
        ARIADNE_TESTING_EXPECT_EQUAL(translated.remainder_policy().max_generators, 0u);
        const auto bounds = translated(Vector<X>(2u, X(zero)))[0u];
        const Dyadic exact = Dyadic(large) + Dyadic(1);
        ARIADNE_TESTING_PROVE(Dyadic(bounds.lower_raw()) <= exact);
        ARIADNE_TESTING_PROVE(Dyadic(bounds.upper_raw()) >= exact);

        ARIADNE_TESTING_EXPECT_EXCEPTION(compose_affine_with_budget(
            physical, Vector<Raw>(1u, zero), outer, inner, exact_targets, SymbolicRemainderPolicy(8u), report));
        ARIADNE_TESTING_PROVE(!report.physical_certified);
        ARIADNE_TESTING_EXPECT_EQUAL(report.physical_total_error.size(), 0u);
    }

    //! \brief Separate new conditioning error from the inherited remainder.
    template<class PR>
    void check_conditioned_composition_budget(PR precision) {
        using Raw = Float<PR>;
        using X = FloatBounds<PR>;
        using F = ValidatedVectorTaylorFunction<Raw, SymbolicRemainderPolicy>;
        using P = typename F::Polynomial;
        using R = typename F::Remainder;
        const Raw zero(0u, precision);
        const Raw one(1u, precision);
        const Raw eighth((X(one) / X(8u, precision)).upper_raw());
        const Raw quarter((X(one) / X(4u, precision)).upper_raw());
        const Sweeper<Raw> sweeper = GradedPolicySweeper<Raw>(precision, 2u, GradedSweepMode::Threshold, zero);
        const BoxDomainType domain{
            {-1, 1},
            {-1, 1}
        };
        Matrix<Raw> history(2u, 1u, zero);
        history[0u][0u] = quarter;
        history[1u][0u] = neg(quarter);
        const F inner(P::constant(domain, Vector<X>(2u, X(zero)), sweeper),
                      R(Vector<Raw>(2u, zero), history, Vector<Raw>(2u, zero)),
                      SymbolicRemainderPolicy(8u));
        const R fresh = R::from_bounds(Vector<X>({X(zero), X(neg(eighth), eighth)}));
        const P outer = P::identity(domain, sweeper);
        const std::vector<Raw> targets(2u, zero);
        TaylorRemainderDetail::PhysicalCompositionBudgetReport<PR> report;
        const auto ordinary = compose_conditioned_with_budget(outer, inner, fresh, targets, report);
        ARIADNE_TESTING_PROVE(report.physical_certified);
        ARIADNE_TESTING_PROVE(report.physical_conditioning_error[0u] == zero);
        ARIADNE_TESTING_PROVE(report.physical_conditioning_error[1u] == eighth);
        ARIADNE_TESTING_PROVE(report.physical_total_error[0u] == zero);
        ARIADNE_TESTING_PROVE(report.physical_total_error[1u] == eighth);
        ARIADNE_TESTING_PROVE(report.transported[0u].upper_raw() == quarter);
        ARIADNE_TESTING_PROVE(ordinary.symbolic_remainder().support(Vector<Raw>(2u, one)).raw() == eighth);

        // Physical mapping cancels the shared historical direction, not
        // the independent new conditioning error.
        const Matrix<X> sum(1u, 2u, X(one));
        const auto affine = compose_affine_with_budget(sum, Vector<Raw>(1u, zero), outer, inner, targets,
                                                       SymbolicRemainderPolicy(8u), report, {}, &fresh);
        ARIADNE_TESTING_PROVE(report.physical_certified);
        ARIADNE_TESTING_PROVE(report.transported[0u].upper_raw() == zero);
        ARIADNE_TESTING_PROVE(report.physical_conditioning_error[0u] == eighth);
        ARIADNE_TESTING_PROVE(report.physical_total_error[0u] == eighth);
        ARIADNE_TESTING_PROVE(affine.symbolic_remainder().support(Vector<Raw>(1u, one)).raw() == eighth);

        // Nonlinear transport must include the cross term between the old
        // displacement and the new one. Use point offsets h=1/4, f=1/8.
        const BoxDomainType line{
            {-1, 1}
        };
        const P identity = P::identity(line, sweeper);
        const P square = join(sqr(identity.get(0u)), P::constant(line, Vector<X>(1u, X(zero)), sweeper));
        const F displaced(P::constant(line, Vector<X>(1u, X(zero)), sweeper),
                          R::from_bounds(Vector<X>(1u, X(quarter))), SymbolicRemainderPolicy(8u));
        const R increment = R::from_bounds(Vector<X>(1u, X(eighth)));
        const auto nonlinear = compose_conditioned_with_budget(square, displaced, increment, targets, report);
        ARIADNE_TESTING_PROVE(report.physical_certified);
        const Raw cross_term((sqr(X(quarter) + X(eighth)) - sqr(X(quarter))).upper_raw());
        ARIADNE_TESTING_PROVE(report.physical_conditioning_error[0u] >= cross_term);
        const auto value = nonlinear(Vector<X>(1u, X(zero)))[0u];
        const X exact = sqr(X(quarter) + X(eighth));
        ARIADNE_TESTING_PROVE(value.lower_raw() <= exact.lower_raw());
        ARIADNE_TESTING_PROVE(value.upper_raw() >= exact.upper_raw());

        // The intermediate point must also lie in the outer domain even
        // when opposing offsets place the final point back inside.
        const F outside(P::constant(line, Vector<X>(1u, X(one)), sweeper),
                        R::from_bounds(Vector<X>(1u, X(quarter))), SymbolicRemainderPolicy(8u));
        const R opposing = R::from_bounds(Vector<X>(1u, X(neg(quarter))));
        ARIADNE_TESTING_EXPECT_EXCEPTION(compose_conditioned_with_budget(square, outside, opposing, targets, report));
        ARIADNE_TESTING_PROVE(!report.physical_certified);
        ARIADNE_TESTING_EXPECT_EXCEPTION(compose_conditioned_with_budget(outer, inner, R(1u, precision), targets, report));
        ARIADNE_TESTING_PROVE(!report.physical_certified);
        ARIADNE_TESTING_EXPECT_EQUAL(inner.symbolic_remainder().number_of_generators(), 1u);
    }

    //! \brief Extend arguments and concatenate outputs without losing or inventing shared errors.
    template<class PR>
    void check_embed_join(PR precision) {
        using Raw = Float<PR>;
        using X = FloatBounds<PR>;
        using F = ValidatedVectorTaylorFunction<Raw, SymbolicRemainderPolicy>;
        using P = typename F::Polynomial;
        using R = typename F::Remainder;
        using E = typename P::ErrorType;
        const Raw zero(0u, precision);
        const Raw quarter((X(1u, precision) / X(4u, precision)).upper_raw());
        const Raw eighth((X(1u, precision) / X(8u, precision)).upper_raw());
        const Sweeper<Raw> sweeper = TrivialSweeper<Raw>(precision);
        const BoxDomainType domain{
            {-1, 1},
            {-1, 1}
        };
        const BoxDomainType prefix{
            {2, 4}
        };
        const BoxDomainType suffix{
            {-3, -1}
        };
        const R remainder(Vector<Raw>(2u, eighth), Matrix<Raw>(2u, 1u, quarter),
                          Vector<Raw>(2u, zero));
        const F f(P::identity(domain, sweeper), remainder, SymbolicRemainderPolicy(8u));
        const auto extended = embed(prefix, f, suffix);
        ARIADNE_TESTING_PROVE(extended.domain() == product(product(prefix, domain), suffix));
        ARIADNE_TESTING_EXPECT_EQUAL(extended.symbolic_remainder().number_of_generators(), 1u);
        ARIADNE_TESTING_EXPECT_EQUAL(extended.remainder_policy().max_generators, 8u);
        const Vector<X> arguments({X(3u, precision), X(0u, precision), X(0u, precision), X(-2, precision)});
        const auto values = extended(arguments);
        const auto original = f(Vector<X>(2u, X(0u, precision)));
        for (SizeType i = 0u; i != 2u; ++i) {
            ARIADNE_TESTING_PROVE(values[i].lower_raw() == original[i].lower_raw());
            ARIADNE_TESTING_PROVE(values[i].upper_raw() == original[i].upper_raw());
        }
        ARIADNE_TESTING_PROVE(embed(f, suffix).domain() == product(domain, suffix));
        ARIADNE_TESTING_PROVE(embed(prefix, f).domain() == product(prefix, domain));
        P extra = P::constant(extended.domain(), Vector<X>(1u, X(2u, precision)), sweeper);
        const auto exact_join = join(extended, extra);
        ARIADNE_TESTING_EXPECT_EQUAL(exact_join.symbolic_remainder().number_of_generators(), 1u);
        ARIADNE_TESTING_PROVE(exact_join(arguments)[2u].lower_raw() == Raw(2u, precision));
        ARIADNE_TESTING_PROVE(exact_join(arguments)[2u].upper_raw() == Raw(2u, precision));
        extra.model(0u).set_error(E(eighth));
        const auto appended = join(extended, extra);
        const auto prepended = join(extra, extended);
        ARIADNE_TESTING_EXPECT_EQUAL(appended.result_size(), 3u);
        ARIADNE_TESTING_EXPECT_EQUAL(appended.symbolic_remainder().number_of_generators(), 2u);
        ARIADNE_TESTING_PROVE(appended.symbolic_remainder().support(
                                                               Vector<Raw>({Raw(1u, precision), Raw(-1, precision), zero}))
                                  .raw() == zero);
        ARIADNE_TESTING_PROVE(prepended.symbolic_remainder().support(
                                                                Vector<Raw>({zero, Raw(1u, precision), Raw(-1, precision)}))
                                  .raw() == zero);
        const auto appended_values = appended(arguments);
        ARIADNE_TESTING_PROVE(appended_values[2u].lower_raw() == (X(2u, precision) - X(eighth)).lower_raw());
        ARIADNE_TESTING_PROVE(appended_values[2u].upper_raw() == (X(2u, precision) + X(eighth)).upper_raw());
        const auto independent = join(f, f);
        ARIADNE_TESTING_EXPECT_EQUAL(independent.symbolic_remainder().number_of_generators(), 2u);
        ARIADNE_TESTING_PROVE(independent.symbolic_remainder().support(
                                                                  Vector<Raw>({Raw(1u, precision), zero, Raw(-1, precision), zero}))
                                  .raw() ==
                              (X(quarter) + X(quarter)).upper_raw());
        ARIADNE_TESTING_EXPECT_EQUAL(f.symbolic_remainder().number_of_generators(), 1u);
    }

    //! \brief Retry only an offending output, preserving the degree cap and affine history.
    template<class PR>
    void check_composition_budget(PR precision, bool unified = false) {
        using Raw = Float<PR>;
        using X = FloatBounds<PR>;
        using F = ValidatedVectorTaylorFunction<Raw, SymbolicRemainderPolicy>;
        using P = typename F::Polynomial;
        using R = typename F::Remainder;
        using E = typename P::ErrorType;
        const Raw zero(0u, precision);
        const X one(1u, precision);
        const Raw eighth = (one / X(8u, precision)).upper_raw();
        const Raw threshold = (one / X(32u, precision)).upper_raw();
        const Raw target = (one / X(128u, precision)).upper_raw();
        const BoxDomainType domain{
            {-1, 1}
        };
        const Sweeper<Raw> exact = TrivialSweeper<Raw>(precision);
        const auto threshold_policy = [&](DegreeType maximum_degree) -> Sweeper<Raw> {
            if (unified) {
                return GradedPolicySweeper<Raw>(precision, maximum_degree, GradedSweepMode::Threshold, threshold);
            }
            return GradedThresholdSweeper<Raw>(precision, maximum_degree, threshold);
        };
        const Sweeper<Raw> carried = threshold_policy(2u);
        const auto identity = P::identity(domain, exact);
        const auto x = identity[0u];
        P polynomial({x * X(eighth)});
        polynomial.set_properties(carried);
        const R history(Vector<Raw>(1u, zero), Matrix<Raw>(1u, 1u, threshold), Vector<Raw>(1u, zero));
        const F inner(polynomial, history, SymbolicRemainderPolicy(8u));
        P outer({x, sqr(x)});
        outer.model(1u).set_error(E(threshold));
        TaylorRemainderDetail::CompositionBudgetReport<PR> report;
        const F result = compose_with_budget(outer, inner, target, report);
        ARIADNE_TESTING_PROVE(!report.failed_output.has_value());
        ARIADNE_TESTING_EXPECT_EQUAL(report.attempts.size(), 2u);
        if (report.attempts.size() == 2u) {
            ARIADNE_TESTING_EXPECT_EQUAL(report.attempts[0u].size(), 1u);
            ARIADNE_TESTING_EXPECT_EQUAL(report.attempts[1u].size(), 2u);
            if (report.attempts[1u].size() == 2u) {
                ARIADNE_TESTING_PROVE(report.attempts[1u][0u].raw() > target);
                ARIADNE_TESTING_PROVE(report.attempts[1u][1u].raw() <= target);
                ARIADNE_TESTING_PROVE(report.thresholds[1u][0u] == threshold);
                ARIADNE_TESTING_PROVE(report.thresholds[1u][1u] > zero);
                ARIADNE_TESTING_PROVE(report.thresholds[1u][1u] < threshold);
                ARIADNE_TESTING_EXPECT_EQUAL(report.terms[1u][1u], result.polynomial_part().model(1u).number_of_terms());
            }
        }
        ARIADNE_TESTING_EXPECT_EQUAL(result.polynomial_part().model(1u).degree(), 2u);
        if (unified) {
            const auto* actual = dynamic_cast<const GradedPolicySweeper<Raw>*>(result.properties().raw_const_pointer());
            ARIADNE_TESTING_PROVE(actual != nullptr);
            if (actual != nullptr) {
                ARIADNE_TESTING_PROVE(actual->mode() == GradedSweepMode::Threshold);
                ARIADNE_TESTING_EXPECT_EQUAL(actual->degree(), 2u);
                ARIADNE_TESTING_PROVE(actual->parameter() == threshold);
            }
        } else {
            ARIADNE_TESTING_PROVE(dynamic_cast<const GradedThresholdSweeper<Raw>*>(
                                      result.properties().raw_const_pointer()) != nullptr);
        }
        ARIADNE_TESTING_PROVE(result.symbolic_remainder().support(Vector<Raw>({Raw(1u, precision), zero})).raw() == threshold);
        ARIADNE_TESTING_PROVE(outer.model(1u).error().raw() == threshold);
        ARIADNE_TESTING_PROVE(inner.polynomial_part().model(0u).error().raw() == zero);
        for (const int argument: {-1, 0, 1}) {
            const X point(argument, precision);
            const auto enclosure = result(Vector<X>(1u, point));
            for (const int generator: {-1, 0, 1}) {
                const X displaced = point * X(eighth) + X(generator, precision) * X(threshold);
                const X exact_value = sqr(displaced);
                ARIADNE_TESTING_PROVE(enclosure[1u].lower_raw() <= (exact_value - X(threshold)).lower_raw());
                ARIADNE_TESTING_PROVE(enclosure[1u].upper_raw() >= (exact_value + X(threshold)).upper_raw());
            }
        }

        // A successful prior threshold can be tried directly, without
        // evaluating the baseline for that output. Other outputs remain
        // independent and retain their ordinary policy.
        const Raw accepted_threshold = report.thresholds.at(1u).back();
        const F predicted = compose_with_budget(outer, inner, target, report,
                                                std::vector<Raw>{zero, accepted_threshold});
        ARIADNE_TESTING_PROVE(!report.failed_output.has_value());
        ARIADNE_TESTING_EXPECT_EQUAL(report.attempts.at(0u).size(), 1u);
        ARIADNE_TESTING_EXPECT_EQUAL(report.attempts.at(1u).size(), 1u);
        ARIADNE_TESTING_PROVE(!report.suggested_start.at(0u));
        ARIADNE_TESTING_PROVE(report.suggested_start.at(1u));
        ARIADNE_TESTING_PROVE(report.thresholds.at(1u).front() == accepted_threshold);
        ARIADNE_TESTING_PROVE(report.attempts.at(1u).front().raw() <= target);
        for (const int argument: {-1, 0, 1}) {
            const Vector<X> point(1u, X(argument, precision));
            const auto previous = result(point);
            const auto current = predicted(point);
            for (SizeType i = 0u; i != 2u; ++i) {
                ARIADNE_TESTING_PROVE(previous[i].lower_raw() == current[i].lower_raw());
                ARIADNE_TESTING_PROVE(previous[i].upper_raw() == current[i].upper_raw());
            }
        }
        // A per-output allocation must preserve the scalar contract when
        // repeated, but must not force a tighter output's target on its siblings.
        const F allocated = compose_with_budget(outer, inner, std::vector<Raw>{target, target}, report);
        ARIADNE_TESTING_PROVE(!report.failed_output.has_value());
        ARIADNE_TESTING_EXPECT_EQUAL(report.attempts.at(0u).size(), 1u);
        ARIADNE_TESTING_EXPECT_EQUAL(report.attempts.at(1u).size(), 2u);
        for (const int argument: {-1, 0, 1}) {
            const Vector<X> point(1u, X(argument, precision));
            const auto reference_values = result(point);
            const auto allocated_values = allocated(point);
            for (SizeType i = 0u; i != 2u; ++i) {
                ARIADNE_TESTING_PROVE(allocated_values[i].lower_raw() == reference_values[i].lower_raw());
                ARIADNE_TESTING_PROVE(allocated_values[i].upper_raw() == reference_values[i].upper_raw());
            }
        }
        (void)compose_with_budget(outer, inner, std::vector<Raw>{target, threshold}, report);
        ARIADNE_TESTING_PROVE(!report.failed_output.has_value());
        ARIADNE_TESTING_EXPECT_EQUAL(report.attempts.at(0u).size(), 1u);
        ARIADNE_TESTING_EXPECT_EQUAL(report.attempts.at(1u).size(), 1u);
        ARIADNE_TESTING_PROVE(report.attempts.at(1u).back().raw() > target);
        ARIADNE_TESTING_PROVE(report.attempts.at(1u).back().raw() <= threshold);
        ARIADNE_TESTING_EXPECT_EXCEPTION(compose_with_budget(outer, inner, std::vector<Raw>{target}, report));
        ARIADNE_TESTING_EXPECT_EXCEPTION(compose_with_budget(outer, inner,
                                                             std::vector<Raw>{target, Raw(-1, precision)}, report));
        ARIADNE_TESTING_EXPECT_EXCEPTION(compose_with_budget(outer, inner, std::vector<Raw>{}, report));

        // Suggestions above the carried cap do not change the ordinary start.
        (void)compose_with_budget(outer, inner, target, report, std::vector<Raw>{eighth, eighth});
        ARIADNE_TESTING_PROVE(!report.suggested_start.at(0u) && !report.suggested_start.at(1u));
        ARIADNE_TESTING_EXPECT_EXCEPTION(compose_with_budget(outer, inner, target, report, std::vector<Raw>{zero}));
        ARIADNE_TESTING_EXPECT_EXCEPTION(compose_with_budget(outer, inner, target, report,
                                                             std::vector<Raw>{zero, Raw(-1, precision)}));
        // A non-baseline suggestion can also fail; the calibrated retry
        // is then calculated relative to the actual starting threshold.
        const Raw insufficient = (X(threshold) * X(3u, precision) / X(4u, precision)).lower_raw();
        (void)compose_with_budget(outer, inner, target, report, std::vector<Raw>{zero, insufficient});
        ARIADNE_TESTING_PROVE(report.suggested_start.at(1u));
        ARIADNE_TESTING_EXPECT_EQUAL(report.attempts.at(1u).size(), 2u);
        ARIADNE_TESTING_PROVE(report.attempts.at(1u).front().raw() > target);
        ARIADNE_TESTING_PROVE(report.attempts.at(1u).back().raw() <= target);
        ARIADNE_TESTING_PROVE(report.thresholds.at(1u).back() < insufficient);

        // A small quadratic coefficient is still discarded by the
        // calibrated positive threshold; the degree-only fallback must
        // recover it rather than relaxing the requested error.
        const P small_outer({sqr(x) * (one / X(4u, precision))});
        const Raw small_target = (one / X(512u, precision)).upper_raw();
        const F recovered = compose_with_budget(small_outer, inner, small_target, report);
        ARIADNE_TESTING_PROVE(!report.failed_output.has_value());
        ARIADNE_TESTING_EXPECT_EQUAL(report.attempts.size(), 1u);
        if (report.attempts.size() == 1u) {
            ARIADNE_TESTING_EXPECT_EQUAL(report.attempts[0u].size(), 3u);
            if (report.attempts[0u].size() == 3u) {
                ARIADNE_TESTING_PROVE(report.attempts[0u][0u].raw() > small_target);
                ARIADNE_TESTING_PROVE(report.attempts[0u][1u].raw() > small_target);
                ARIADNE_TESTING_PROVE(report.attempts[0u][2u].raw() <= small_target);
                ARIADNE_TESTING_PROVE(report.thresholds[0u][1u] > zero);
                ARIADNE_TESTING_PROVE(report.thresholds[0u][2u] == zero);
            }
        }
        ARIADNE_TESTING_EXPECT_EQUAL(recovered.polynomial_part().model(0u).degree(), 2u);
        for (const int argument: {-1, 0, 1}) {
            const X point(argument, precision);
            const auto enclosure = recovered(Vector<X>(1u, point));
            for (const int generator: {-1, 0, 1}) {
                const X displaced = point * X(eighth) + X(generator, precision) * X(threshold);
                const X exact_value = sqr(displaced) * (one / X(4u, precision));
                ARIADNE_TESTING_PROVE(enclosure[0u].lower_raw() <= exact_value.lower_raw());
                ARIADNE_TESTING_PROVE(enclosure[0u].upper_raw() >= exact_value.upper_raw());
            }
        }

        // A mandatory degree tail is not rescued by removing optional sweeping.
        polynomial.set_properties(threshold_policy(1u));
        const F capped(polynomial, history, SymbolicRemainderPolicy(8u));
        ARIADNE_TESTING_EXPECT_EXCEPTION(compose_with_budget(outer, capped, target, report));
        ARIADNE_TESTING_PROVE(report.failed_output.has_value() && *report.failed_output == 1u);
        ARIADNE_TESTING_EXPECT_EQUAL(report.attempts.size(), 2u);
        if (report.attempts.size() == 2u) {
            ARIADNE_TESTING_EXPECT_EQUAL(report.attempts[1u].size(), 3u);
            if (report.attempts[1u].size() == 3u) {
                ARIADNE_TESTING_PROVE(report.attempts[1u][1u].raw() > target);
                ARIADNE_TESTING_PROVE(report.attempts[1u][2u].raw() > target);
                ARIADNE_TESTING_PROVE(report.thresholds[1u][2u] == zero);
            }
        }
    }

    //! \brief Execute a common coordinate change on state and associated maps.
    template<class PR>
    void check_parameter_change(PR precision) {
        using Raw = Float<PR>;
        using X = FloatBounds<PR>;
        using F = ValidatedVectorTaylorFunction<Raw, SymbolicRemainderPolicy>;
        using P = typename F::Polynomial;
        const Raw zero(0u, precision);
        const Raw one(1u, precision);
        const Raw quarter((X(one) / X(4u, precision)).upper_raw());
        const Sweeper<Raw> sweeper = TrivialSweeper<Raw>(precision);
        const BoxDomainType domain{
            { 2, 4},
            {-1, 1},
            { 6, 8}
        };
        const P identity = P::identity(domain, sweeper);
        const auto x = identity.get(0u);
        const auto y = identity.get(1u);
        const auto z = identity.get(2u);
        P state = join(x + y, z - y);
        state.model(0u).set_error(Error<Raw>(quarter));
        const auto clock = x + y;
        const auto constraint = z - y;
        const TaylorParameterChange change(domain, {1u}, 3u, {0u, 2u});
        const BoxDomainType expected_domain{
            { 2, 4},
            { 6, 8},
            {-1, 1},
            {-1, 1},
            {-1, 1}
        };
        ARIADNE_TESTING_PROVE(change.target_domain() == expected_domain);
        const auto reduced = change.project_domain(BoxDomainType{
            {3, 4},
            {0, 1},
            {6, 7}
        });
        ARIADNE_TESTING_PROVE(reduced == BoxDomainType({
                                             { 3, 4},
                                             { 6, 7},
                                             {-1, 1},
                                             {-1, 1},
                                             {-1, 1}
        }));
        const P transformed = reparameterize(state, change, {0u, 1u});
        const auto transformed_clock = reparameterize(clock, change, 2u);
        const auto transformed_constraint = reparameterize(constraint, change);
        ARIADNE_TESTING_PROVE(transformed.domain() == transformed_clock.domain());
        ARIADNE_TESTING_PROVE(transformed.domain() == transformed_constraint.domain());
        ARIADNE_TESTING_PROVE(transformed.model(0u).error().raw() == zero);
        ARIADNE_TESTING_PROVE(transformed.model(1u).error().raw() == zero);
        ARIADNE_TESTING_PROVE(transformed_clock.model().error().raw() == zero);
        ARIADNE_TESTING_PROVE(transformed_constraint.model().error().raw() == one);
        ARIADNE_TESTING_PROVE(state.model(0u).error().raw() == quarter);
        const auto values = transformed(Vector<X>({X(3u, precision), X(7u, precision),
                                                   X(one), X(-1, precision), X(zero)}));
        ARIADNE_TESTING_PROVE(values[0u].lower_raw() == (X(4u, precision) + X(quarter)).lower_raw());
        ARIADNE_TESTING_PROVE(values[0u].upper_raw() == values[0u].lower_raw());
        ARIADNE_TESTING_PROVE(values[1u].lower_raw() == Raw(6u, precision));

        // Distinct errors must not be forced onto one new variable.
        ARIADNE_TESTING_EXPECT_EXCEPTION(reparameterize(state, change, {0u, 0u}));
        ARIADNE_TESTING_EXPECT_EXCEPTION(reparameterize(clock, change, 3u));
        ARIADNE_TESTING_EXPECT_EXCEPTION(TaylorParameterChange(domain, {1u}, 0u, {1u}));
        ARIADNE_TESTING_EXPECT_EXCEPTION(TaylorParameterChange(domain, {2u, 1u}, 0u));
        ARIADNE_TESTING_EXPECT_EXCEPTION(TaylorParameterChange(domain, {1u, 1u}, 0u));
        ARIADNE_TESTING_EXPECT_EXCEPTION(TaylorParameterChange(domain, {3u}, 0u));

        // The discarded y is shared across opposite outputs. Preserve that
        // direction in a symbolic map and expose it only once if requested.
        const F symbolic = F::from_taylor_function(join(x + y, z - y), SymbolicRemainderPolicy(8u));
        const auto projected = reparameterize(symbolic, change);
        const auto exposed = reparameterize(symbolic, change, 1u);
        ARIADNE_TESTING_PROVE(projected.domain() == expected_domain);
        ARIADNE_TESTING_PROVE(exposed.domain() == expected_domain);
        ARIADNE_TESTING_EXPECT_EQUAL(projected.symbolic_remainder().number_of_generators(), 1u);
        ARIADNE_TESTING_EXPECT_EQUAL(exposed.symbolic_remainder().number_of_generators(), 0u);
        ARIADNE_TESTING_PROVE(projected.symbolic_remainder().support(Vector<Raw>(2u, one)).raw() == zero);
        const auto exposed_values = exposed(Vector<X>({X(3u, precision), X(7u, precision),
                                                       X(one), X(zero), X(zero)}));
        ARIADNE_TESTING_PROVE((exposed_values[0u] + exposed_values[1u]).lower_raw() == Raw(10u, precision));
        ARIADNE_TESTING_PROVE((exposed_values[0u] + exposed_values[1u]).upper_raw() == Raw(10u, precision));
        ARIADNE_TESTING_EXPECT_EXCEPTION(reparameterize(symbolic, change, 4u));
        const TaylorParameterChange unchanged(domain, {}, 0u);
        ARIADNE_TESTING_PROVE(same(reparameterize(state, unchanged), state));
    }

    void test_parameter_change_boundaries() {
        using Model = ValidatedVectorMultivariateTaylorFunctionModelDP;
        using Symbolic = ValidatedVectorTaylorFunction<FloatDP, SymbolicRemainderPolicy>;
        const Sweeper<FloatDP> sweeper = TrivialSweeper<FloatDP>(dp);
        const BoxDomainType domain{
            { 2, 4},
            {-1, 1},
            { 6, 8}
        };
        const BoxDomainType outside{
            { 2, 5},
            {-1, 1},
            { 6, 8}
        };
        const auto identity = Model::identity(domain, sweeper);
        const TaylorParameterChange change(domain, {1u}, 2u);
        const TaylorParameterChange wrong_source(outside, {1u}, 2u);

        const TaylorParameterChange discard_two(domain, {0u, 2u}, 0u);
        ARIADNE_TESTING_PROVE(discard_two.target_domain() == BoxDomainType(1u, domain[1u]));
        ARIADNE_TESTING_EXPECT_THROWS(std::invalid_argument, TaylorParameterChange(domain, {}, 0u, {3u}));
        ARIADNE_TESTING_EXPECT_THROWS(std::overflow_error, TaylorParameterChange(domain, {}, std::numeric_limits<SizeType>::max()));
        ARIADNE_TESTING_EXPECT_THROWS(std::invalid_argument, change.project_domain(BoxDomainType(1u, domain[0u])));
        ARIADNE_TESTING_EXPECT_THROWS(std::invalid_argument, change.project_domain(outside));

        const auto first = identity.get(0u);
        const auto second = identity.get(1u);
        const Model pair = join(first, second);
        ARIADNE_TESTING_EXPECT_THROWS(std::invalid_argument, reparameterize(first, wrong_source));
        ARIADNE_TESTING_EXPECT_THROWS(std::invalid_argument, reparameterize(pair, wrong_source));
        ARIADNE_TESTING_EXPECT_THROWS(std::invalid_argument, reparameterize(pair, change, {0u}));
        ARIADNE_TESTING_EXPECT_THROWS(std::invalid_argument, reparameterize(pair, change, {0u, 2u}));

        const Model mixed = reparameterize(pair, change, {0u, std::nullopt});
        ARIADNE_TESTING_EXPECT_EQUAL(mixed.model(0u).error().raw(), FloatDP(0u, dp));
        ARIADNE_TESTING_EXPECT_EQUAL(mixed.model(1u).error().raw(), FloatDP(1u, dp));
        const Vector<FloatDPBounds> point({3, 7, 1, -1}, dp);
        ARIADNE_TESTING_EXPECT_SAME(mixed.get(0u)(point), FloatDPBounds(3u, dp));

        auto unbounded = first;
        unbounded.model().set_error(FloatDPError(FloatDP::inf(dp)));
        ARIADNE_TESTING_EXPECT_THROWS_MESSAGE(std::invalid_argument, reparameterize(unbounded, change, 0u),
                                              "Cannot expose a nonfinite Taylor error");

        const Symbolic symbolic = Symbolic::from_taylor_function(pair, SymbolicRemainderPolicy(8u));
        ARIADNE_TESTING_EXPECT_THROWS(std::invalid_argument, reparameterize(symbolic, wrong_source));
        const auto unchanged = reparameterize(symbolic, TaylorParameterChange(domain, {}, 0u));
        ARIADNE_TESTING_PROVE(same(unchanged.polynomial_part(), symbolic.polynomial_part()));
        ARIADNE_TESTING_EXPECT_EQUAL(unchanged.symbolic_remainder().number_of_generators(),
                                     symbolic.symbolic_remainder().number_of_generators());
    }

    //! \brief The native interval path budgets only fresh errors, not transported history.
    template<class PR>
    void check_interval_composition_budget(PR precision) {
        using Raw = Float<PR>;
        using X = FloatBounds<PR>;
        using P = ValidatedVectorTaylorFunction<Raw, IntervalRemainderPolicy>;
        using E = typename P::ErrorType;
        const Raw zero(0u, precision);
        const X one(1u, precision);
        const Raw eighth = (one / X(8u, precision)).upper_raw();
        const Raw threshold = (one / X(32u, precision)).upper_raw();
        const Raw target = (one / X(128u, precision)).upper_raw();
        const BoxDomainType domain{
            {-1, 1}
        };
        const Sweeper<Raw> exact = TrivialSweeper<Raw>(precision);
        const Sweeper<Raw> carried = GradedPolicySweeper<Raw>(
            precision, 2u, GradedSweepMode::Threshold, threshold);
        const auto identity = P::identity(domain, exact);
        const auto x = identity[0u];
        P inner({x * X(eighth)});
        inner.set_properties(carried);
        inner.model(0u).set_error(E(threshold));
        P outer({x, sqr(x)});
        outer.model(1u).set_error(E(threshold));
        const std::vector<Raw> targets{target, target};
        TaylorRemainderDetail::CompositionBudgetReport<PR> report;
        const P result = compose_with_budget(outer, inner, targets, report);
        ARIADNE_TESTING_REQUIRE(report.attempts.size() == 2u);
        ARIADNE_TESTING_PROVE(!report.failed_output.has_value());
        ARIADNE_TESTING_EXPECT_EQUAL(report.attempts[0u].size(), 1u);
        ARIADNE_TESTING_PROVE(report.attempts[1u].size() > 1u);
        ARIADNE_TESTING_PROVE(report.attempts[1u].front().raw() > target);
        ARIADNE_TESTING_PROVE(report.attempts[1u].back().raw() <= target);
        ARIADNE_TESTING_PROVE(result.model(0u).error().raw() == threshold);
        ARIADNE_TESTING_PROVE(result.model(1u).error().raw() > target);
        const Matrix<X> output(1u, 2u, one);
        const Vector<Raw> offset(1u, Raw(1u, precision));
        TaylorRemainderDetail::PhysicalCompositionBudgetReport<PR> physical_report;
        const P affine = compose_affine_with_budget(output, offset, outer, inner, targets, physical_report);
        ARIADNE_TESTING_PROVE(physical_report.physical_certified);
        ARIADNE_TESTING_REQUIRE(physical_report.physical_total_error.size() == 1u);
        ARIADNE_TESTING_PROVE(affine.model(0u).error().raw() > physical_report.physical_total_error[0u]);
        ARIADNE_TESTING_PROVE(physical_report.physical_total_error[0u] <=
                              (X(threshold) + X(target)).upper_raw());
        // The recovered quadratic coefficient 1/64 is below the carried
        // threshold 1/32. Exact affine reconstruction must not sweep it again.
        ARIADNE_TESTING_PROVE(physical_report.physical_output_arithmetic[0u] == zero);
        ARIADNE_TESTING_PROVE(affine.properties().absolute_sweep_threshold().value() == threshold);
        using S = ValidatedVectorTaylorFunction<Raw, SymbolicRemainderPolicy>;
        const auto symbolic_inner = S::from_taylor_function(inner, SymbolicRemainderPolicy(8u));
        TaylorRemainderDetail::PhysicalCompositionBudgetReport<PR> symbolic_report;
        const auto symbolic_affine = compose_affine_with_budget(
            output, offset, outer, symbolic_inner, targets, SymbolicRemainderPolicy(8u), symbolic_report);
        ARIADNE_TESTING_PROVE(symbolic_report.physical_certified);
        ARIADNE_TESTING_REQUIRE(symbolic_report.physical_total_error.size() == 1u);
        ARIADNE_TESTING_PROVE(symbolic_report.physical_output_arithmetic[0u] == zero);
        ARIADNE_TESTING_PROVE(symbolic_report.physical_total_error[0u] <=
                              (X(threshold) + X(target)).upper_raw());
        for (const int argument: {-1, 0, 1}) {
            const X point(argument, precision);
            const auto enclosure = result(Vector<X>(1u, point));
            const auto physical = affine(Vector<X>(1u, point));
            const auto symbolic_physical = symbolic_affine(Vector<X>(1u, point));
            for (const int sign: {-1, 0, 1}) {
                const X displaced = point * X(eighth) + X(sign, precision) * X(threshold);
                const X square = sqr(displaced);
                ARIADNE_TESTING_PROVE(enclosure[0u].lower_raw() <= displaced.lower_raw());
                ARIADNE_TESTING_PROVE(enclosure[0u].upper_raw() >= displaced.upper_raw());
                ARIADNE_TESTING_PROVE(enclosure[1u].lower_raw() <= (square - X(threshold)).lower_raw());
                ARIADNE_TESTING_PROVE(enclosure[1u].upper_raw() >= (square + X(threshold)).upper_raw());
                const X sum = one + displaced + square;
                ARIADNE_TESTING_PROVE(physical[0u].lower_raw() <= (sum - X(threshold)).lower_raw());
                ARIADNE_TESTING_PROVE(physical[0u].upper_raw() >= (sum + X(threshold)).upper_raw());
                ARIADNE_TESTING_PROVE(symbolic_physical[0u].lower_raw() <= (sum - X(threshold)).lower_raw());
                ARIADNE_TESTING_PROVE(symbolic_physical[0u].upper_raw() >= (sum + X(threshold)).upper_raw());
            }
        }
        ARIADNE_TESTING_PROVE(inner.model(0u).error().raw() == threshold);
        ARIADNE_TESTING_PROVE(outer.model(1u).error().raw() == threshold);
        ARIADNE_TESTING_PROVE(result.domain() == domain);
        ARIADNE_TESTING_PROVE(affine.domain() == domain);
        P outside({x});
        outside.model(0u).set_error(E(threshold));
        ARIADNE_TESTING_EXPECT_EXCEPTION(compose_with_budget(outer, outside, targets, report));
        ARIADNE_TESTING_PROVE(report.attempts.empty());
        const auto prediction = physical_report.local.thresholds.at(1u).back();
        const P predicted = compose_with_budget(outer, inner, targets, report, std::vector<Raw>{zero, prediction});
        ARIADNE_TESTING_PROVE(report.suggested_start.at(1u));
        ARIADNE_TESTING_PROVE(predicted.model(0u).error().raw() == threshold);
    }

    //! \brief Reuse interval budget evidence without repeating Horner trials.
    template<class PR>
    void check_interval_composition_evidence(PR precision) {
        using Raw = Float<PR>;
        using X = FloatBounds<PR>;
        using P = ValidatedVectorTaylorFunction<Raw, IntervalRemainderPolicy>;
        using E = typename P::ErrorType;
        using Evidence = TaylorRemainderDetail::IntervalCompositionEvidence<Raw>;
        const Raw zero(0u, precision);
        const X one(1u, precision);
        const Raw eighth = (one / X(8u, precision)).upper_raw();
        const Raw quarter = (one / X(4u, precision)).upper_raw();
        const Raw threshold = (one / X(32u, precision)).upper_raw();
        const Raw target = (one / X(128u, precision)).upper_raw();
        const BoxDomainType domain{
            {-1, 1}
        };
        const Sweeper<Raw> exact = TrivialSweeper<Raw>(precision);
        const Sweeper<Raw> carried = GradedPolicySweeper<Raw>(precision, 2u, GradedSweepMode::Threshold, threshold);
        const auto identity = P::identity(domain, exact);
        const auto x = identity[0u];
        P inner({x * X(eighth)});
        inner.set_properties(carried);
        inner.model(0u).set_error(E(threshold));
        P outer({x, sqr(x)});
        outer.model(1u).set_error(E(threshold));
        const std::vector<Raw> targets{target, target};
        TaylorRemainderDetail::CompositionBudgetReport<PR> initial_report, replay_report, ordinary_report;
        const auto captured = Evidence::capture(outer, inner, targets, initial_report);
        ARIADNE_TESTING_REQUIRE(initial_report.attempts.size() == 2u);
        ARIADNE_TESTING_PROVE(initial_report.attempts[1u].size() > 1u);
        ARIADNE_TESTING_PROVE(same(captured.first, compose_with_budget(outer, inner, targets, ordinary_report)));
        ARIADNE_TESTING_PROVE(!initial_report.reused_local_evidence);

        const Matrix<X> output(1u, 2u, one);
        const Vector<Raw> offset(1u, Raw(1u, precision));
        TaylorRemainderDetail::PhysicalCompositionBudgetReport<PR> initial_physical, replay_physical, ordinary_physical;
        const auto affine = Evidence::capture_affine(output, offset, outer, inner, targets, initial_physical);
        ARIADNE_TESTING_PROVE(initial_physical.physical_certified);
        ARIADNE_TESTING_PROVE(same(affine.first, compose_affine_with_budget(output, offset, outer, inner, targets, ordinary_physical)));
        ARIADNE_TESTING_PROVE(affine.second.matches(outer, inner));
        ARIADNE_TESTING_PROVE(affine.second.accepts_local_budget(targets));
        const std::vector<Raw> relaxed(2u, threshold);
        ARIADNE_TESTING_PROVE(affine.second.accepts_local_budget(relaxed));
        // With the relaxed target the original threshold may discard the
        // quadratic term. That accepted positive charge cannot satisfy a
        // later smaller target, even on identical operands.
        const auto loose = Evidence::capture_affine(output, offset, outer, inner, relaxed, ordinary_physical);
        ARIADNE_TESTING_PROVE(ordinary_physical.local.attempts.at(1u).back().raw() > target);
        ARIADNE_TESTING_PROVE(!loose.second.accepts_local_budget(targets));
        ARIADNE_TESTING_PROVE(!loose.second.replay_affine(output, offset, outer, inner, targets, replay_physical).has_value());
        ARIADNE_TESTING_PROVE(!replay_physical.physical_certified && replay_physical.local.attempts.empty());
        auto changed_outer = outer;
        changed_outer.model(1u).set_error(E(zero));
        ARIADNE_TESTING_PROVE(!affine.second.matches(changed_outer, inner));
        auto changed_inner = inner;
        changed_inner.model(0u) += X(eighth);
        ARIADNE_TESTING_PROVE(!affine.second.matches(outer, changed_inner));
        ARIADNE_TESTING_PROVE(!affine.second.replay_affine(output, offset, outer, changed_inner, targets, replay_physical).has_value());
        auto retuned_inner = inner;
        retuned_inner.set_properties(carried.with_absolute_sweep_threshold(target));
        ARIADNE_TESTING_PROVE(!affine.second.matches(outer, retuned_inner));
        const auto changed_chart = P::identity(BoxDomainType{
                                                   {-2, 2}
        },
                                               carried);
        ARIADNE_TESTING_PROVE(!affine.second.matches(outer, changed_chart));
        ARIADNE_TESTING_PROVE(!affine.second.accepts_local_budget({target}));
        if constexpr (std::is_same_v<Raw, FloatMP>) {
            ARIADNE_TESTING_PROVE(!affine.second.accepts_local_budget({target, Raw(0u, MultiplePrecision(64u))}));
        }

        // The accepted local budget is independent of the inherited radius.
        // Test a vanishing and a larger replacement, retaining the retry term.
        for (const Raw& radius: {zero, quarter}) {
            auto updated = inner;
            updated.model(0u).set_error(E(radius));
            TaylorCompositionDetail::Diagnostics<PR> replay_diagnostics(precision);
            const auto reused = [&] {
                const TaylorCompositionDetail::Scope<PR> scope(&replay_diagnostics);
                return captured.second.replay({E(radius)}, replay_report);
            }();
            ARIADNE_TESTING_REQUIRE(reused.has_value());
            ARIADNE_TESTING_EXPECT_EQUAL(replay_diagnostics.compositions, 0u);
            ARIADNE_TESTING_PROVE(replay_report.reused_local_evidence);
            ARIADNE_TESTING_PROVE(same(*reused, compose_with_budget(outer, updated, targets, ordinary_report)));
            ARIADNE_TESTING_PROVE(affine.second.matches(outer, updated));
            const auto mapped = affine.second.replay_affine(output, offset, outer, updated, relaxed, replay_physical);
            ARIADNE_TESTING_REQUIRE(mapped.has_value());
            const auto fresh = compose_affine_with_budget(output, offset, outer, updated, targets, ordinary_physical);
            ARIADNE_TESTING_PROVE(same(*mapped, fresh));
            ARIADNE_TESTING_PROVE(replay_physical.physical_certified);
            ARIADNE_TESTING_PROVE(replay_physical.local.reused_local_evidence);
            ARIADNE_TESTING_PROVE(replay_physical.physical_total_error.at(0u) == ordinary_physical.physical_total_error.at(0u));
            ARIADNE_TESTING_PROVE(replay_physical.transported.at(0u).upper_raw() == ordinary_physical.transported.at(0u).upper_raw());
            for (const int argument: {-1, 0, 1}) {
                const X point(argument, precision);
                const auto enclosure = (*mapped)(Vector<X>(1u, point));
                for (const int sign: {-1, 1}) {
                    const X displaced = point * X(eighth) + X(sign, precision) * X(radius);
                    const X value = one + displaced + sqr(displaced);
                    ARIADNE_TESTING_PROVE(enclosure[0u].lower_raw() <= (value - X(threshold)).lower_raw());
                    ARIADNE_TESTING_PROVE(enclosure[0u].upper_raw() >= (value + X(threshold)).upper_raw());
                }
            }
        }
        ARIADNE_TESTING_PROVE(!captured.second.replay({}, replay_report).has_value());
        ARIADNE_TESTING_PROVE(!captured.second.replay({E(Raw(2u, precision))}, replay_report).has_value());
        ARIADNE_TESTING_PROVE(replay_report.attempts.empty());
        ARIADNE_TESTING_PROVE(!affine.second.replay_affine({E(Raw(2u, precision))}, output, offset, replay_physical).has_value());
        ARIADNE_TESTING_PROVE(!replay_physical.physical_certified);
        if constexpr (std::is_same_v<Raw, FloatMP>) {
            ARIADNE_TESTING_PROVE(!captured.second.replay({E(Raw(0u, MultiplePrecision(64u)))}, replay_report).has_value());
        }

        // Reuse the same local certificate after rejection, but replace
        // the physical output map, offset and number of output rows.
        Matrix<X> remap(2u, 2u, X(zero));
        remap[0u][0u] = one;
        remap[0u][1u] = -one;
        remap[1u][1u] = X(2u, precision);
        const Vector<Raw> shifted_offset({Raw(-1, precision), zero});
        auto updated = inner;
        updated.model(0u).set_error(E(quarter));
        const auto remapped = affine.second.replay_affine(remap, shifted_offset, outer, updated, targets, replay_physical);
        ARIADNE_TESTING_REQUIRE(remapped.has_value());
        const auto remapped_fresh = compose_affine_with_budget(remap, shifted_offset, outer, updated, targets, ordinary_physical);
        ARIADNE_TESTING_PROVE(same(*remapped, remapped_fresh));
        ARIADNE_TESTING_PROVE(replay_physical.physical_certified);
        ARIADNE_TESTING_PROVE(replay_physical.local.reused_local_evidence);
        ARIADNE_TESTING_REQUIRE(replay_physical.physical_total_error.size() == 2u);
        for (SizeType i = 0u; i != 2u; ++i) {
            ARIADNE_TESTING_PROVE(replay_physical.physical_total_error[i] == ordinary_physical.physical_total_error[i]);
            ARIADNE_TESTING_PROVE(replay_physical.transported[i].upper_raw() == ordinary_physical.transported[i].upper_raw());
        }
    }

    //! \brief Reuse accepted budget trials while recertifying new physical errors.
    template<class PR>
    void check_budgeted_composition_evidence(PR precision) {
        using Raw = Float<PR>;
        using X = FloatBounds<PR>;
        using F = ValidatedVectorTaylorFunction<Raw, SymbolicRemainderPolicy>;
        using P = typename F::Polynomial;
        using R = typename F::Remainder;
        const Raw zero(0u, precision);
        const Raw one(1u, precision);
        const Raw eighth((X(one) / X(8u, precision)).upper_raw());
        const Raw quarter((X(one) / X(4u, precision)).upper_raw());
        const Raw threshold((X(one) / X(32u, precision)).upper_raw());
        const Raw target((X(one) / X(128u, precision)).upper_raw());
        const Sweeper<Raw> exact = TrivialSweeper<Raw>(precision);
        const Sweeper<Raw> carried = GradedThresholdSweeper<Raw>(precision, 2u, threshold);
        const BoxDomainType domain{
            {-1, 1}
        };
        const P identity = P::identity(domain, exact);
        const auto x = identity[0u];
        P polynomial({x * X(eighth)});
        polynomial.set_properties(carried);
        const P outer({x, sqr(x)});
        const SymbolicRemainderPolicy policy(8u);
        const R history = R::from_bounds(Vector<X>(1u, X(neg(threshold), threshold)));
        const R replacement = R::from_bounds(Vector<X>(1u, X(quarter)));
        const R fresh = R::from_bounds(Vector<X>(1u, X(eighth)));
        const F inner(polynomial, history, policy);
        const F updated(polynomial, replacement, policy);
        const std::vector<Raw> targets(2u, target);
        const Matrix<X> output(1u, 2u, X(one));
        const Vector<Raw> offset(1u, one);
        TaylorRemainderDetail::PhysicalCompositionBudgetReport<PR> captured_report, replay_report, ordinary_report;
        const auto captured = F::capture_affine_composition_with_budget(
            output, offset, outer, inner, targets, policy, captured_report, {}, &fresh);
        ARIADNE_TESTING_PROVE(captured_report.physical_certified);
        ARIADNE_TESTING_PROVE(!captured_report.local.reused_local_evidence);
        ARIADNE_TESTING_REQUIRE(captured_report.local.attempts.size() == 2u);
        ARIADNE_TESTING_PROVE(captured_report.local.attempts[1u].size() > 1u);
        ARIADNE_TESTING_PROVE(captured.second.matches(outer, updated));
        const std::vector<Raw> relaxed(2u, threshold);
        ARIADNE_TESTING_PROVE(captured.second.accepts_local_budget(relaxed));
        const auto loose = F::capture_affine_composition_with_budget(
            output, offset, outer, inner, relaxed, policy, ordinary_report, {}, &fresh);
        ARIADNE_TESTING_PROVE(ordinary_report.local.attempts.at(1u).back().raw() > target);
        ARIADNE_TESTING_PROVE(!loose.second.replay_affine_with_budget(
                                               output, offset, outer, updated, targets, policy, replay_report, &fresh)
                                   .has_value());
        ARIADNE_TESTING_PROVE(!replay_report.physical_certified && replay_report.local.attempts.empty());
        const F changed_policy(polynomial, replacement, SymbolicRemainderPolicy(2u));
        ARIADNE_TESTING_PROVE(!captured.second.matches(outer, changed_policy));
        auto changed_outer = outer;
        changed_outer.model(0u).set_error(typename P::ErrorType(eighth));
        ARIADNE_TESTING_PROVE(!captured.second.matches(changed_outer, updated));
        const auto ordinary_capture = compose_affine_with_budget(
            output, offset, outer, inner, targets, policy, ordinary_report, {}, &fresh);
        ARIADNE_TESTING_PROVE(same(captured.first.polynomial_part(), ordinary_capture.polynomial_part()));
        const R new_fresh = R::from_bounds(Vector<X>(1u, X(neg(eighth), eighth)));
        TaylorCompositionDetail::Diagnostics<PR> replay_diagnostics(precision);
        const auto replayed = [&] {
            const TaylorCompositionDetail::Scope<PR> scope(&replay_diagnostics);
            return captured.second.replay_affine_with_budget(
                output, offset, outer, updated, relaxed, policy, replay_report, &new_fresh);
        }();
        ARIADNE_TESTING_REQUIRE(replayed.has_value());
        ARIADNE_TESTING_EXPECT_EQUAL(replay_diagnostics.compositions, 0u);
        ARIADNE_TESTING_PROVE(replay_report.local.reused_local_evidence);
        ARIADNE_TESTING_PROVE(replay_report.physical_certified);
        const auto ordinary = compose_affine_with_budget(
            output, offset, outer, updated, targets, policy, ordinary_report, {}, &new_fresh);
        ARIADNE_TESTING_PROVE(same(replayed->polynomial_part(), ordinary.polynomial_part()));
        ARIADNE_TESTING_PROVE(replay_report.physical_conditioning_error.at(0u) == ordinary_report.physical_conditioning_error.at(0u));
        ARIADNE_TESTING_PROVE(replay_report.physical_total_error.at(0u) == ordinary_report.physical_total_error.at(0u));
        ARIADNE_TESTING_PROVE(replay_report.local.attempts.at(1u).back().raw() == captured_report.local.attempts.at(1u).back().raw());
        for (const int argument: {-1, 0, 1}) {
            const Vector<X> point(1u, X(argument, precision));
            const auto enclosure = (*replayed)(point);
            for (const int sign: {-1, 1}) {
                const X displaced = point[0u] * X(eighth) + X(quarter) + X(sign, precision) * X(eighth);
                const X expected = X(one) + displaced + sqr(displaced);
                ARIADNE_TESTING_PROVE(enclosure[0u].lower_raw() <= expected.lower_raw());
                ARIADNE_TESTING_PROVE(enclosure[0u].upper_raw() >= expected.upper_raw());
            }
        }
        const auto conditioned = F::capture_conditioned_composition_with_budget(
            outer, inner, fresh, targets, captured_report);
        const auto conditioned_replay = conditioned.second.replay_conditioned_with_budget(replacement, new_fresh, replay_report);
        ARIADNE_TESTING_REQUIRE(conditioned_replay.has_value());
        const auto conditioned_fresh = compose_conditioned_with_budget(outer, updated, new_fresh, targets, ordinary_report);
        ARIADNE_TESTING_PROVE(same(conditioned_replay->polynomial_part(), conditioned_fresh.polynomial_part()));
        ARIADNE_TESTING_PROVE(replay_report.local.reused_local_evidence);
        ARIADNE_TESTING_PROVE(replay_report.physical_total_error.at(1u) == ordinary_report.physical_total_error.at(1u));
        TaylorRemainderDetail::CompositionBudgetReport<PR> local_report;
        const auto local = F::capture_composition_with_budget(outer, inner, targets, local_report);
        const auto local_replay = local.second.replay_with_budget(replacement, local_report);
        ARIADNE_TESTING_REQUIRE(local_replay.has_value());
        ARIADNE_TESTING_PROVE(local_report.reused_local_evidence);
        const auto local_fresh = compose_with_budget(outer, updated, targets, local_report);
        ARIADNE_TESTING_PROVE(same(local_replay->polynomial_part(), local_fresh.polynomial_part()));
        ARIADNE_TESTING_PROVE(!local_report.reused_local_evidence);
        // Reject out-of-chart new errors and incompatible fresh errors.
        const R outside = R::from_bounds(Vector<X>(1u, X(Raw(2u, precision))));
        ARIADNE_TESTING_PROVE(!captured.second.replay_affine_with_budget(
                                                  replacement, output, offset, policy, replay_report, &outside)
                                   .has_value());
        ARIADNE_TESTING_PROVE(!replay_report.physical_certified);
        ARIADNE_TESTING_PROVE(replay_report.local.attempts.empty());
        const R incompatible(2u, precision);
        ARIADNE_TESTING_PROVE(!conditioned.second.replay_conditioned_with_budget(
                                                     replacement, incompatible, replay_report)
                                   .has_value());
        ARIADNE_TESTING_PROVE(!replay_report.physical_certified);

        // A certificate for the local substitution is independent of the
        // affine output map and fresh-input contribution. Replace the map,
        // output policy and offset, and remove fresh input after rejection.
        Matrix<X> remap(2u, 2u, X(zero));
        remap[0u][0u] = X(one);
        remap[0u][1u] = X(neg(one));
        remap[1u][1u] = X(2u, precision);
        const Vector<Raw> shifted_offset({Raw(-1, precision), zero});
        const SymbolicRemainderPolicy reduced(0u);
        const auto remapped = captured.second.replay_affine_with_budget(
            remap, shifted_offset, outer, updated, targets, reduced, replay_report);
        ARIADNE_TESTING_REQUIRE(remapped.has_value());
        const auto remapped_fresh = compose_affine_with_budget(
            remap, shifted_offset, outer, updated, targets, reduced, ordinary_report);
        ARIADNE_TESTING_PROVE(same(remapped->polynomial_part(), remapped_fresh.polynomial_part()));
        ARIADNE_TESTING_PROVE(replay_report.physical_certified);
        ARIADNE_TESTING_PROVE(replay_report.local.reused_local_evidence);
        ARIADNE_TESTING_EXPECT_EQUAL(remapped->symbolic_remainder().number_of_generators(), 0u);
        ARIADNE_TESTING_REQUIRE(replay_report.physical_total_error.size() == 2u);
        for (SizeType i = 0u; i != 2u; ++i) {
            ARIADNE_TESTING_PROVE(replay_report.physical_conditioning_error[i] == zero);
            ARIADNE_TESTING_PROVE(replay_report.physical_total_error[i] == ordinary_report.physical_total_error[i]);
            ARIADNE_TESTING_PROVE(replay_report.transported[i].upper_raw() == ordinary_report.transported[i].upper_raw());
        }
    }

    //! \brief Reuse the fixed polynomial composition while recertifying a changed correlated remainder.
    template<class PR>
    void check_symbolic_composition_evidence(PR precision) {
        using Raw = Float<PR>;
        using X = FloatBounds<PR>;
        using F = ValidatedVectorTaylorFunction<Raw, SymbolicRemainderPolicy>;
        using P = typename F::Polynomial;
        using R = typename F::Remainder;
        using E = typename P::ErrorType;
        const Raw zero(0u, precision);
        const Raw quarter = (X(1u, precision) / X(4u, precision)).upper_raw();
        const Raw half = (X(1u, precision) / X(2u, precision)).upper_raw();
        const Raw eighth = (X(1u, precision) / X(8u, precision)).upper_raw();
        const Sweeper<Raw> sweeper = TrivialSweeper<Raw>(precision);
        const BoxDomainType inner_domain{
            { 3, 5},
            {-1, 1}
        };
        const BoxDomainType outer_domain{
            { 2, 6},
            {-4, 4}
        };
        const P identity = P::identity(inner_domain, sweeper);
        const P coordinates = P::identity(outer_domain, sweeper);
        const auto x = coordinates[0u];
        const auto y = coordinates[1u];
        P outer({x - y, x + sqr(x - X(4u, precision))});
        outer.model(1u).set_error(E(eighth));
        const R original_remainder(Vector<Raw>(2u, zero), Matrix<Raw>(2u, 1u, quarter),
                                   Vector<Raw>(2u, zero));
        const SymbolicRemainderPolicy policy(32u);
        const F inner(identity, original_remainder, policy);
        TaylorCompositionDetail::Diagnostics<PR> capture_diagnostics(precision);
        const auto captured = [&] {
            const TaylorCompositionDetail::Scope<PR> scope(&capture_diagnostics);
            return F::capture_composition(outer, inner);
        }();
        ARIADNE_TESTING_EXPECT_EQUAL(capture_diagnostics.compositions, 2u);
        const auto ordinary = compose(outer, inner);
        ARIADNE_TESTING_PROVE(same(captured.first.polynomial_part(), ordinary.polynomial_part()));
        const Vector<Raw> first_axis({Raw(1u, precision), zero});
        const Vector<Raw> second_axis({zero, Raw(1u, precision)});
        ARIADNE_TESTING_PROVE(captured.first.symbolic_remainder().support(first_axis).raw() == zero);
        ARIADNE_TESTING_PROVE(captured.first.symbolic_remainder().support(second_axis).raw() ==
                              ordinary.symbolic_remainder().support(second_axis).raw());

        // The certificate owns its outer errors and polynomial. Mutation of
        // the source after capture must not affect its subsequent results.
        const P fixed_outer(outer);
        outer.model(1u).set_error(E(zero));
        for (const Raw& radius: {zero, half}) {
            const R replacement(Vector<Raw>(2u, zero), Matrix<Raw>(2u, 1u, radius),
                                Vector<Raw>(2u, zero));
            const F updated(identity, replacement, policy);
            const auto fresh = compose(fixed_outer, updated);
            TaylorCompositionDetail::Diagnostics<PR> replay_diagnostics(precision);
            const auto replayed = [&] {
                const TaylorCompositionDetail::Scope<PR> scope(&replay_diagnostics);
                return captured.second.replay(replacement);
            }();
            ARIADNE_TESTING_REQUIRE(replayed.has_value());
            ARIADNE_TESTING_EXPECT_EQUAL(replay_diagnostics.compositions, 0u);
            ARIADNE_TESTING_PROVE(same(replayed->polynomial_part(), fresh.polynomial_part()));
            ARIADNE_TESTING_PROVE(replayed->symbolic_remainder().support(first_axis).raw() == zero);
            ARIADNE_TESTING_PROVE(replayed->symbolic_remainder().support(second_axis).raw() ==
                                  fresh.symbolic_remainder().support(second_axis).raw());
            for (const int argument: {3, 4, 5}) {
                Vector<X> point(2u, X(0u, precision));
                point[0u] = X(argument, precision);
                const auto enclosure = replayed->evaluate(point);
                for (const int sign: {-1, 1}) {
                    const X displaced = point[0u] + X(sign, precision) * X(radius);
                    const X exact_value = displaced + sqr(displaced - X(4u, precision));
                    ARIADNE_TESTING_PROVE(enclosure[0u].lower_raw() <= point[0u].lower_raw());
                    ARIADNE_TESTING_PROVE(enclosure[0u].upper_raw() >= point[0u].upper_raw());
                    ARIADNE_TESTING_PROVE(enclosure[1u].lower_raw() <= (exact_value - X(eighth)).lower_raw());
                    ARIADNE_TESTING_PROVE(enclosure[1u].upper_raw() >= (exact_value + X(eighth)).upper_raw());
                }
            }
        }
        const R outside(Vector<Raw>(2u, zero), Matrix<Raw>(2u, 1u, Raw(2u, precision)),
                        Vector<Raw>(2u, zero));
        ARIADNE_TESTING_PROVE(!captured.second.replay(outside).has_value());
        ARIADNE_TESTING_PROVE(!captured.second.replay(R(1u, precision)).has_value());
        if constexpr (std::is_same_v<Raw, FloatMP>) {
            ARIADNE_TESTING_PROVE(!captured.second.replay(R(2u, MultiplePrecision(64u))).has_value());
        }
    }

    void test_double_precision() {
        check_conversion(dp);
        check_correlations(dp);
        check_composition(dp);
        check_symbolic_composition_evidence(dp);
        check_budgeted_composition_evidence(dp);
        check_interval_composition_evidence(dp);
        check_composition_budget(dp);
        check_composition_budget(dp, true);
        check_interval_composition_budget(dp);
        check_expose_remainder(dp);
        check_discard_terms(dp);
        check_composed_linear_output(dp);
        check_affine_composition_budget(dp);
        check_conditioned_composition_budget(dp);
        check_embed_join(dp);
        check_composition_scaling(dp);
        check_parameter_change(dp);
        test_parameter_change_boundaries();
    }

    void test_multiple_precision() {
        const MultiplePrecision precision(80u);
        check_conversion(precision);
        check_correlations(precision);
        check_composition(precision);
        check_symbolic_composition_evidence(MultiplePrecision(128u));
        check_budgeted_composition_evidence(MultiplePrecision(128u));
        check_interval_composition_evidence(MultiplePrecision(128u));
        check_composition_budget(precision);
        check_composition_budget(precision, true);
        check_interval_composition_budget(precision);
        check_expose_remainder(precision);
        check_discard_terms(precision);
        check_composed_linear_output(precision);
        check_affine_composition_budget(precision);
        check_conditioned_composition_budget(precision);
        check_embed_join(precision);
        check_composition_scaling(precision);
        check_parameter_change(precision);
    }
};

} // namespace

int main(int argc, char** argv) {
    ARIADNE_TESTING_SUITE("test_taylor_remainder_policy");
    ARIADNE_TESTING_ADD_TEST(TestTaylorRemainderPolicy, test_double_precision);
    ARIADNE_TESTING_ADD_TEST(TestTaylorRemainderPolicy, test_multiple_precision);
    return ARIADNE_TESTING_RUN_TESTS_WITH_ARGS(argc, argv);
}
