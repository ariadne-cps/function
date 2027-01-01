/***************************************************************************
 * test_scaled_function_patch.cpp
 * Distributed under the GNU GPL version 3 or later.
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

#include <sstream>
#include <stdexcept>

#include "function/bernstein_model.hpp"
#include "function/polynomial_model_concepts.hpp"
#include "function/scaled_function_patch.tpl.hpp"
#include "function/taylor_function.hpp"

#include "ariadne-testing.hpp"
using namespace Ariadne;
using M = ValidatedTaylorModelDP;
using S = ScaledFunctionPatch<M>;
using VectorPatch = VectorScaledFunctionPatch<M>;

class TestScaledFunctionPatch : public Ariadne::Testing::ContextFixture {
  public:
    using ContextFixture::ContextFixture;
    Void test_scaled_patch_values_and_domains() {
        const Sweeper<FloatDP> swp = ThresholdSweeper<FloatDP>(dp, 1e-12);
        const BoxDomainType domain{
            {-1, 1},
            {-1, 1}
        },
            other{{0, 2}, {0, 2}};
        const auto x = S::coordinate(domain, 0u, swp), y = S::coordinate(domain, 1u, swp);
        const VectorPatch vector(domain, Vector<M>{x.model(), y.model()});
        const Vector<FloatDPBounds> point({0.5_x, -0.25_x}, dp), outside({2, 2}, dp);
        const Vector<FloatDPApproximation> approximate({0.5_x, -0.25_x}, dp), approximate_outside({2, 2}, dp);
        ARIADNE_TESTING_EXPECT_SAME(x(approximate), FloatDPApproximation(0.5_x, dp));
        ARIADNE_TESTING_EXPECT_THROWS(DomainException, x(approximate_outside));
        ARIADNE_TESTING_EXPECT_THROWS(DomainException, x(outside));
        ARIADNE_TESTING_EXPECT_THROWS(DomainException, vector(approximate_outside));
        ARIADNE_TESTING_EXPECT_THROWS(DomainException, vector(outside));
        ARIADNE_TESTING_EXPECT_EQUAL(vector(Vector<ValidatedNumber>{0.5_x, -0.25_x}), Vector<ValidatedNumber>({0.5_x, -0.25_x}));
        ARIADNE_TESTING_EXPECT_EQUAL(evaluate(vector, Vector<ValidatedNumber>{0.5_x, -0.25_x}), Vector<ValidatedNumber>({0.5_x, -0.25_x}));
        ARIADNE_TESTING_EXPECT_EQUAL(unchecked_evaluate(vector, Vector<ValidatedNumber>{0.5_x, -0.25_x}), Vector<ValidatedNumber>({0.5_x, -0.25_x}));
        ARIADNE_TESTING_EXPECT_EQUAL(x.characteristics(), S::CharacteristicsType(domain, swp));
        auto simplified = x;
        simplified.simplify(swp);
        simplified.simplify();
        ARIADNE_TESTING_EXPECT_EQUAL(simplified.expansion().argument_size(), 2u);
        ARIADNE_TESTING_EXPECT_SAME(simplified(point), point[0u]);
        ScaledFunctionPatchFactory<M> factory(swp);
        ARIADNE_TESTING_EXPECT_SAME(factory.create_constant(domain, FloatDPBounds(2, dp))(point), FloatDPBounds(2, dp));
        ARIADNE_TESTING_EXPECT_SAME(factory.create_identity(IntervalDomainType(-1, 1))(Vector<FloatDPBounds>{point[0u]}), point[0u]);
        ARIADNE_TESTING_EXPECT_SAME(factory.create_number(ValidatedNumber(2)), FloatDPBounds(2, dp));
        ARIADNE_TESTING_EXPECT_THROWS(DomainException, restriction(x, other));
        ARIADNE_TESTING_EXPECT_EXCEPTION(antiderivative(x, 2u, FloatDPBounds(0, dp)));
        ARIADNE_TESTING_EXPECT_EXCEPTION(antiderivative(x, 0u, FloatDPBounds(2, dp)));
        ARIADNE_TESTING_EXPECT_EXCEPTION(partial_evaluate(x, 0u, FloatDPBounds(2, dp)));
        ARIADNE_TESTING_EXPECT_EXCEPTION(partial_evaluate(x, 0u, ValidatedNumber(2)));
        ARIADNE_TESTING_EXPECT_EXCEPTION(partial_evaluate(vector, 0u, FloatDPBounds(2, dp)));
        ARIADNE_TESTING_EXPECT_EXCEPTION(derivative(vector, 2u));
        ARIADNE_TESTING_EXPECT_EXCEPTION(antiderivative(vector, 2u));
        ARIADNE_TESTING_EXPECT_EXCEPTION(antiderivative(vector, 2u, FloatDPBounds(0, dp)));
        ARIADNE_TESTING_EXPECT_EXCEPTION(restriction(vector, other));
        ARIADNE_TESTING_PROVE(same(restriction(vector, domain), vector));
        const auto shifted = S::coordinate(other, 0u, swp);
        const VectorPatch shifted_vector(other, Vector<M>{shifted.model(), shifted.model()});
        ARIADNE_TESTING_EXPECT_EXCEPTION(join(vector, shifted_vector));
        ARIADNE_TESTING_EXPECT_EXCEPTION(refinement(x, shifted));
        using O = AlgebraOperations<S>;
        ARIADNE_TESTING_EXPECT_EXCEPTION(O::apply(BinaryElementaryOperator(Add()), x, shifted));
        ARIADNE_TESTING_PROVE(!same(vector, shifted_vector));
        const VectorPatch changed(domain, Vector<M>{x.model() + 1, y.model()});
        ARIADNE_TESTING_PROVE(!same(vector, changed));
        const VectorPatch single(domain, Vector<M>{x.model()});
        ARIADNE_TESTING_PROVE(!same(vector, single));
        ARIADNE_TESTING_PROVE(!same(single, vector));
        auto difference = vector;
        difference -= vector;
        ARIADNE_TESTING_EXPECT_EQUAL(difference(point), Vector<FloatDPBounds>({0, 0}, dp));
        ARIADNE_TESTING_EXPECT_EXCEPTION(difference -= single);
        ARIADNE_TESTING_EXPECT_EXCEPTION(difference -= shifted_vector);
        ARIADNE_TESTING_EXPECT_EXCEPTION(refines(vector, single));
        ARIADNE_TESTING_EXPECT_EXCEPTION(inconsistent(vector, single));
        ARIADNE_TESTING_EXPECT_EXCEPTION(refinement(vector, single));
        // Composition through the public model interface must preserve values.
        ValidatedVectorMultivariateFunctionModelDP abstract_vector = vector;
        ARIADNE_TESTING_EXPECT_EQUAL(compose(abstract_vector, vector)(point), point);
        // Compile-time-dispatched model evaluation, distinct from numeric evaluation.
        const Vector<ApproximateNumber> unsupported{ApproximateNumber(0), ApproximateNumber(0)};
        ARIADNE_TESTING_EXPECT_EXCEPTION(x(unsupported));
        ARIADNE_TESTING_EXPECT_EXCEPTION(vector(unsupported));
        const Vector<M> model_arguments = M::coordinates(2u, swp);
        const auto model_results = vector.template operator()<M>(model_arguments);
        ARIADNE_TESTING_EXPECT_SAME(evaluate(model_results[1u], point), point[1u]);
        const M scalar_result = x.template operator()<M>(model_arguments);
        ARIADNE_TESTING_EXPECT_SAME(evaluate(scalar_result, point), point[0u]);
        const VectorPatch empty_vector(0u, domain, swp);
        const auto empty_result = empty_vector.template operator()<M>(model_arguments);
        ARIADNE_TESTING_EXPECT_EQUAL(empty_result.size(), 0u);
        ARIADNE_TESTING_EXPECT_EQUAL(empty_result.zero_element().argument_size(), 2u);
        ARIADNE_TESTING_EXPECT_EQUAL(empty_result.zero_element().precision(), dp);
    }

    Void test_scaled_patch_construction_contracts() {
        const Sweeper<FloatDP> swp = ThresholdSweeper<FloatDP>(dp, 1e-12);
        const BoxDomainType domain{
            {-1, 1},
            {-1, 1}
        },
            other{{0, 2}, {0, 2}};
        const auto x = S::coordinate(domain, 0u, swp);
        ARIADNE_TESTING_EXPECT_EXCEPTION(S::coordinate(domain, 2u, swp));
        ARIADNE_TESTING_EXPECT_EXCEPTION(VectorPatch(List<S>{}));
        const auto scalar = ValidatedScalarMultivariateFunction::coordinate(1u, 0u);
        ARIADNE_TESTING_EXPECT_EXCEPTION(S(domain, scalar, swp));
        const auto model = M::coordinate(1u, 0u, swp);
        ARIADNE_TESTING_EXPECT_THROWS(std::runtime_error, S(domain, model));
        ARIADNE_TESTING_EXPECT_EXCEPTION(VectorPatch(domain, Vector<M>{model}));
        // Avoid UniformArray's iterator-range constructor (-Wshadow with GCC 13).
        Vector<Expansion<MultiIndex, FloatDP>> expansions(1u, x.expansion());
        Vector<M::ErrorType> errors{FloatDPError(0u, dp)};
        ARIADNE_TESTING_EXPECT_EXCEPTION(VectorPatch(domain, expansions, Vector<M::ErrorType>{}, swp));
        ARIADNE_TESTING_EXPECT_EXCEPTION(VectorPatch(BoxDomainType{
                                                         {-1, 1}
        },
                                                     expansions, errors, swp));
        const VectorPatch raw_vector(domain, expansions, Vector<FloatDP>{FloatDP(0, dp)}, swp);
        // Keep the evaluated vector alive while Testing compares its element.
        const auto evaluated_raw_vector = raw_vector(Vector<FloatDPBounds>({0.5_x, 0}, dp));
        ARIADNE_TESTING_EXPECT_SAME(evaluated_raw_vector[0u], FloatDPBounds(0.5_x, dp));
        Vector<FloatDP> raw_errors(0u, FloatDP(0, dp));
        // The API must reject unequal numbers of expansions and error bounds.
        ARIADNE_TESTING_EXPECT_EXCEPTION(VectorPatch(domain, expansions, raw_errors, swp));
        const auto vector = ValidatedVectorMultivariateFunction::identity(1u);
        ARIADNE_TESTING_EXPECT_EXCEPTION(VectorPatch(domain, vector, swp));
        const auto shifted = S::coordinate(other, 0u, swp);
        ARIADNE_TESTING_EXPECT_EXCEPTION(VectorPatch(List<S>{x, shifted}));
        ARIADNE_TESTING_EXPECT_EXCEPTION(VectorPatch(Vector<S>{x, shifted}));
        VectorPatch mutable_vector(domain, Vector<M>{x.model()});
        ARIADNE_TESTING_EXPECT_EXCEPTION(mutable_vector.set(1u, x));
        ARIADNE_TESTING_EXPECT_EXCEPTION(mutable_vector.set(0u, shifted));
        ARIADNE_TESTING_EXPECT_EXCEPTION(mutable_vector.adjoin(shifted));
    }

    Void test_vector_patch_set_properties() {
        const Sweeper<FloatDP> initial = ThresholdSweeper<FloatDP>(dp, 1e-12);
        const Sweeper<FloatDP> updated = ThresholdSweeper<FloatDP>(dp, 0.125);
        const BoxDomainType domain{
            {-1, 1},
            {-1, 1}
        };
        const auto x = S::coordinate(domain, 0u, initial);
        const auto y = S::coordinate(domain, 1u, initial);
        VectorPatch vector(domain, Vector<M>{x.model(), y.model() + 1});
        const Vector<FloatDPBounds> point({0.5_x, -0.25_x}, dp);
        const auto before = vector(point);
        vector.set_properties(updated);
        ARIADNE_TESTING_EXPECT_EQUAL(vector.properties(), updated);
        ARIADNE_TESTING_EXPECT_EQUAL(vector.models().zero_element().properties(), updated);
        for (SizeType i = 0; i != vector.result_size(); ++i) {
            ARIADNE_TESTING_EXPECT_EQUAL(vector.models().get(i).properties(), updated);
        }
        ARIADNE_TESTING_EXPECT_EQUAL(vector(point), before);
        vector.set_properties(initial);
        ARIADNE_TESTING_EXPECT_EQUAL(vector.properties(), initial);
        ARIADNE_TESTING_EXPECT_EQUAL(vector(point), before);

        VectorPatch empty(0u, domain, initial);
        empty.set_properties(updated);
        ARIADNE_TESTING_EXPECT_EQUAL(empty.result_size(), 0u);
        ARIADNE_TESTING_EXPECT_EQUAL(empty.properties(), updated);
        ARIADNE_TESTING_EXPECT_EQUAL(empty.models().zero_element().properties(), updated);
    }

    //! \brief Check physical Bernstein bounds without restricting the stored normalized model.
    Void test_bernstein_physical_subbox_range() {
        const auto check = [this]<class Model>(typename Model::PrecisionType pr) {
            using Raw = typename Model::RawFloatType;
            using Coefficient = typename Model::CoefficientType;
            using ModelRange = typename Model::RangeType;
            using Scalar = ScaledFunctionPatch<Model>;
            using VectorModel = VectorScaledFunctionPatch<Model>;
            using PointBounds = FloatBounds<typename Model::PrecisionType>;
            const Sweeper<Raw> swp = ThresholdSweeper<Raw>(pr, 1e-12);
            const typename Model::ErrorType remainder(Raw(0.125_x, pr));
            const BoxDomainType domain{
                { 2,  6},
                {-3, -1}
            };
            const BoxDomainType subbox{
                {      3,   4.5_x},
                {-1.75_x, -1.25_x}
            };
            Model affine(2u, swp);
            affine._append(MultiIndex{0, 1}, Coefficient(-1, pr));
            affine._append(MultiIndex{1, 0}, Coefficient(2u, pr));
            affine._append(MultiIndex{0, 0}, Coefficient(1u, pr));
            affine.set_error(remainder);
            Model mixed(2u, swp);
            mixed._append(MultiIndex{1, 1}, Coefficient(1u, pr));
            mixed.set_error(remainder);
            const Scalar scalar(domain, affine);
            const VectorModel vector(domain, Vector<Model>{affine, mixed});
            const auto before = scalar.range();
            ARIADNE_TESTING_EXPECT_SAME(scalar.range(BoundingMethod::Bernstein), affine.range(BoundingMethod::Bernstein));
            ARIADNE_TESTING_EXPECT_SAME(scalar.range(domain, BoundingMethod::Bernstein), affine.range(BoundingMethod::Bernstein));
            ARIADNE_TESTING_EXPECT_SAME(scalar.range(subbox, BoundingMethod::Bernstein), ModelRange(-0.875_x, 1.375_x, pr));
            const auto vector_range = vector.range(subbox, BoundingMethod::Bernstein);
            ARIADNE_TESTING_EXPECT_SAME(vector_range[0u], ModelRange(-0.875_x, 1.375_x, pr));
            ARIADNE_TESTING_EXPECT_SAME(vector_range[1u], ModelRange(-0.5_x, 0.3125_x, pr));
            const auto full_vector_range = vector.range(BoundingMethod::Bernstein);
            ARIADNE_TESTING_EXPECT_SAME(full_vector_range[0u], affine.range(BoundingMethod::Bernstein));
            ARIADNE_TESTING_EXPECT_SAME(full_vector_range[1u], mixed.range(BoundingMethod::Bernstein));
            ARIADNE_TESTING_EXPECT_SAME(scalar.range(), before);
            ARIADNE_TESTING_EXPECT_EQUAL(scalar.domain(), domain);
            ARIADNE_TESTING_EXPECT_EQUAL(scalar.error().raw(), Raw(0.125_x, pr));
            ARIADNE_TESTING_EXPECT_EQUAL(scalar.model().number_of_terms(), 3u);
            const BoxDomainType singleton{
                { 4.5_x,  4.5_x},
                {-2.5_x, -2.5_x}
            };
            const auto singleton_range = vector.range(singleton, BoundingMethod::Bernstein);
            ARIADNE_TESTING_EXPECT_SAME(singleton_range[0u], ModelRange(1.875_x, 2.125_x, pr));
            ARIADNE_TESTING_EXPECT_SAME(singleton_range[1u], ModelRange(-0.25_x, 0u, pr));

            // A physical point can have a non-dyadic normalized coordinate.
            const Model coordinate_model = Model::coordinate(1u, 0u, swp);
            const Scalar rational_patch(BoxDomainType{
                                            {0, 3}
            },
                                        coordinate_model);
            const PointBounds exact_third(Dyadic(-1) / Dyadic(3), pr);
            const PointBounds rational_range = cast_singleton(rational_patch.range(BoxDomainType{
                                                                                       {1, 1}
            },
                                                                                   BoundingMethod::Bernstein));
            ARIADNE_TESTING_PROVE(refines(exact_third, rational_range));
            ARIADNE_TESTING_PROVE(refines(rational_range, PointBounds(-0.375_x, -0.25_x, pr)));

            // A singleton physical domain uses the existing zero-coordinate convention.
            const Scalar degenerate_patch(BoxDomainType{
                                              {3, 3}
            },
                                          coordinate_model);
            ARIADNE_TESTING_EXPECT_SAME(degenerate_patch.range(BoundingMethod::Bernstein), ModelRange(0, 0, pr));
            const VectorModel empty(0u, domain, swp);
            ARIADNE_TESTING_EXPECT_EQUAL(empty.range(subbox, BoundingMethod::Bernstein).dimension(), 0u);
            const BoxDomainType wrong_dimension{
                {2, 6}
            };
            const BoxDomainType outside{
                { 1,  3},
                {-3, -1}
            };
            const BoxDomainType reversed{
                { 5,  3},
                {-3, -1}
            };
            ARIADNE_TESTING_EXPECT_EXCEPTION(scalar.range(wrong_dimension, BoundingMethod::Bernstein));
            ARIADNE_TESTING_EXPECT_EXCEPTION(scalar.range(outside, BoundingMethod::Bernstein));
            ARIADNE_TESTING_EXPECT_EXCEPTION(scalar.range(reversed, BoundingMethod::Bernstein));
            ARIADNE_TESTING_EXPECT_EXCEPTION(empty.range(outside, BoundingMethod::Bernstein));
            ARIADNE_TESTING_EXPECT_EXCEPTION(vector.range(wrong_dimension, BoundingMethod::Bernstein));
        };
        check.template operator()<ValidatedTaylorModelDP>(dp);
        check.template operator()<ValidatedBoundsTaylorModelDP>(dp);
        const MultiplePrecision precision(128_bits);
        check.template operator()<ValidatedTaylorModelMP>(precision);
        check.template operator()<ValidatedBoundsTaylorModelMP>(precision);
    }

    //! \brief Check subdivision on physical boxes, including distinct component remainders.
    Void test_bernstein_physical_subdivision_range() {
        const auto check = [this]<class Model>(typename Model::PrecisionType pr) {
            using Raw = typename Model::RawFloatType;
            using Coefficient = typename Model::CoefficientType;
            using ModelRange = typename Model::RangeType;
            using Scalar = ScaledFunctionPatch<Model>;
            using VectorModel = VectorScaledFunctionPatch<Model>;
            using PointBounds = FloatBounds<typename Model::PrecisionType>;
            const Sweeper<Raw> swp = ThresholdSweeper<Raw>(pr, 1e-12);
            const BoxDomainType domain{
                { 2,  6},
                {-3, -1}
            };
            const BoxDomainType subbox{
                {     3,      5},
                {-2.5_x, -1.5_x}
            };
            Model sum_of_squares(2u, swp);
            sum_of_squares._append(MultiIndex{0, 2}, Coefficient(1u, pr));
            sum_of_squares._append(MultiIndex{2, 0}, Coefficient(1u, pr));
            sum_of_squares.set_error(typename Model::ErrorType(Raw(0.125_x, pr)));
            Model second_square(2u, swp);
            second_square._append(MultiIndex{0, 2}, Coefficient(1u, pr));
            second_square.set_error(typename Model::ErrorType(Raw(0.25_x, pr)));
            const Scalar scalar(domain, sum_of_squares);
            const VectorModel vector(domain, Vector<Model>{sum_of_squares, second_square});
            const auto before = scalar.range();
            ARIADNE_TESTING_EXPECT_SAME(scalar.range(BoundingMethod::Bernstein, 0u), scalar.range(BoundingMethod::Bernstein));
            ARIADNE_TESTING_EXPECT_SAME(scalar.range(subbox, BoundingMethod::Bernstein, 0u), scalar.range(subbox, BoundingMethod::Bernstein));
            ARIADNE_TESTING_EXPECT_SAME(scalar.range(BoundingMethod::Bernstein, 1u), ModelRange(-1.125_x, 2.125_x, pr));
            ARIADNE_TESTING_EXPECT_SAME(scalar.range(BoundingMethod::Bernstein, 2u), ModelRange(-0.125_x, 2.125_x, pr));
            ARIADNE_TESTING_EXPECT_SAME(scalar.range(domain, BoundingMethod::Bernstein, 2u), scalar.range(BoundingMethod::Bernstein, 2u));
            ARIADNE_TESTING_EXPECT_SAME(scalar.range(subbox, BoundingMethod::Bernstein, 0u), ModelRange(-0.625_x, 0.625_x, pr));
            ARIADNE_TESTING_EXPECT_SAME(scalar.range(subbox, BoundingMethod::Bernstein, 1u), ModelRange(-0.375_x, 0.625_x, pr));
            ARIADNE_TESTING_EXPECT_SAME(scalar.range(subbox, BoundingMethod::Bernstein, 2u), ModelRange(-0.125_x, 0.625_x, pr));
            const auto vector_zero = vector.range(subbox, BoundingMethod::Bernstein, 0u);
            const auto vector_unsplit = vector.range(subbox, BoundingMethod::Bernstein);
            const auto vector_split = vector.range(subbox, BoundingMethod::Bernstein, 2u);
            const auto vector_full = vector.range(BoundingMethod::Bernstein, 2u);
            for (SizeType i = 0u; i != vector.result_size(); ++i) {
                ARIADNE_TESTING_EXPECT_SAME(vector_zero[i], vector_unsplit[i]);
                ARIADNE_TESTING_PROVE(refines(vector_split[i], vector_zero[i]));
            }
            ARIADNE_TESTING_EXPECT_SAME(vector_split[0u], ModelRange(-0.125_x, 0.625_x, pr));
            ARIADNE_TESTING_EXPECT_SAME(vector_split[1u], ModelRange(-0.25_x, 0.5_x, pr));
            ARIADNE_TESTING_EXPECT_SAME(vector_full[0u], ModelRange(-0.125_x, 2.125_x, pr));
            ARIADNE_TESTING_EXPECT_SAME(vector_full[1u], ModelRange(-0.25_x, 1.25_x, pr));
            const BoxDomainType asymmetric{
                {     3,  5},
                {-2.5_x, -2}
            };
            ARIADNE_TESTING_EXPECT_SAME(scalar.range(asymmetric, BoundingMethod::Bernstein, 2u), ModelRange(-0.125_x, 0.625_x, pr));
            const BoxDomainType one_degenerate{
                { 5,  5},
                {-3, -1}
            };
            ARIADNE_TESTING_EXPECT_SAME(scalar.range(one_degenerate, BoundingMethod::Bernstein, 1u), ModelRange(0.125_x, 1.375_x, pr));
            const BoxDomainType singleton{
                {     5,      5},
                {-1.5_x, -1.5_x}
            };
            ARIADNE_TESTING_EXPECT_SAME(scalar.range(singleton, BoundingMethod::Bernstein, 4u), ModelRange(0.375_x, 0.625_x, pr));
            const Scalar degenerate_patch(BoxDomainType{
                                              { 2,  2},
                                              {-3, -1}
            },
                                          sum_of_squares);
            ARIADNE_TESTING_EXPECT_SAME(degenerate_patch.range(BoundingMethod::Bernstein, 1u), ModelRange(-0.125_x, 1.125_x, pr));
            const Model coordinate_model = Model::coordinate(1u, 0u, swp);
            const Scalar rational_patch(BoxDomainType{
                                            {0, 3}
            },
                                        coordinate_model);
            const BoxDomainType rational_point{
                {1, 1}
            };
            const PointBounds exact_third(Dyadic(-1) / Dyadic(3), pr);
            const PointBounds rational_unsplit = cast_singleton(rational_patch.range(rational_point, BoundingMethod::Bernstein));
            const PointBounds rational_split = cast_singleton(rational_patch.range(rational_point, BoundingMethod::Bernstein, 2u));
            ARIADNE_TESTING_PROVE(refines(exact_third, rational_split));
            ARIADNE_TESTING_PROVE(refines(rational_split, rational_unsplit));
            ARIADNE_TESTING_EXPECT_SAME(scalar.range(), before);
            ARIADNE_TESTING_EXPECT_EQUAL(scalar.domain(), domain);
            ARIADNE_TESTING_EXPECT_EQUAL(scalar.error().raw(), Raw(0.125_x, pr));
            ARIADNE_TESTING_EXPECT_EQUAL(scalar.model().number_of_terms(), 2u);
            const VectorModel empty(0u, domain, swp);
            ARIADNE_TESTING_EXPECT_EQUAL(empty.range(subbox, BoundingMethod::Bernstein, 2u).dimension(), 0u);
            const BoxDomainType wrong_dimension{
                {2, 6}
            };
            const BoxDomainType outside{
                { 1,  3},
                {-3, -1}
            };
            const BoxDomainType reversed{
                { 5,  3},
                {-3, -1}
            };
            ARIADNE_TESTING_EXPECT_EXCEPTION(scalar.range(wrong_dimension, BoundingMethod::Bernstein, 1u));
            ARIADNE_TESTING_EXPECT_EXCEPTION(scalar.range(outside, BoundingMethod::Bernstein, 1u));
            ARIADNE_TESTING_EXPECT_EXCEPTION(vector.range(reversed, BoundingMethod::Bernstein, 1u));
            ARIADNE_TESTING_EXPECT_EXCEPTION(empty.range(outside, BoundingMethod::Bernstein, 1u));
        };
        check.template operator()<ValidatedTaylorModelDP>(dp);
        check.template operator()<ValidatedBoundsTaylorModelDP>(dp);
        const MultiplePrecision precision(128_bits);
        check.template operator()<ValidatedTaylorModelMP>(precision);
        check.template operator()<ValidatedBoundsTaylorModelMP>(precision);
    }

    //! \brief Dispatch physical Bernstein bounding through scalar and vector patch handles.
    Void test_polymorphic_bernstein_range() {
        using SP = ValidatedScalarMultivariateFunctionPatch;
        using VP = ValidatedVectorMultivariateFunctionPatch;
        static_assert(PolynomialModelSelectableRange<ValidatedTaylorModelDP>);
        static_assert(PolynomialModelSelectableRange<ValidatedTaylorModelMP>);
        static_assert(PolynomialModelSelectableRange<ValidatedBoundsTaylorModelDP>);
        static_assert(PolynomialModelSelectableRange<ValidatedBoundsTaylorModelMP>);
        static_assert(PolynomialModelSelectableRange<ValidatedIntervalTaylorModelDP>);
        static_assert(PolynomialModelSelectableRange<ValidatedIntervalTaylorModelMP>);
        const auto check = [this]<class Model>(typename Model::PrecisionType pr) {
            using Raw = typename Model::RawFloatType;
            using Coefficient = typename Model::CoefficientType;
            using Scalar = ScaledFunctionPatch<Model>;
            using VectorModel = VectorScaledFunctionPatch<Model>;
            const Sweeper<Raw> swp = TrivialSweeper<Raw>(pr);
            const BoxDomainType domain{
                { 2,  6},
                {-3, -1}
            };
            const BoxDomainType subbox{
                {     3,      5},
                {-2.5_x, -1.5_x}
            };
            const BoxDomainType singleton{
                {     5,      5},
                {-1.5_x, -1.5_x}
            };
            const BoxDomainType outside{
                { 1,  3},
                {-3, -1}
            };
            const BoxDomainType wrong_dimension{
                {2, 6}
            };
            const BoxDomainType reversed{
                { 5,  3},
                {-3, -1}
            };
            Model first(2u, swp);
            first._append(MultiIndex{0, 2}, Coefficient(1u, pr));
            first._append(MultiIndex{2, 0}, Coefficient(1u, pr));
            first.set_error(typename Model::ErrorType(Raw(0.125_x, pr)));
            Model second(2u, swp);
            second._append(MultiIndex{0, 2}, Coefficient(1u, pr));
            second.set_error(typename Model::ErrorType(Raw(0.25_x, pr)));
            const Scalar native_scalar(domain, first);
            const VectorModel native_vector(domain, Vector<Model>{first, second});
            const SP scalar(static_cast<const SP::Interface&>(native_scalar));
            const VP vector(static_cast<const VP::Interface&>(native_vector));
            using SM = ScalarFunctionModelType<Model>;
            using VM = VectorFunctionModelType<Model>;
            const SM scalar_model(static_cast<const typename SM::Interface&>(native_scalar));
            const VM vector_model(static_cast<const typename VM::Interface&>(native_vector));
            const auto scalar_before = scalar.range();
            const auto vector_before = vector.range();
            // The type-erased range type is DP even for an MP backend.
            // Compare to an outward conversion of the concrete result.
            const auto check_scalar = [&](const SP::RangeType& actual, const typename Scalar::RangeType& native) {
                const SP::RangeType expected(native);
                ARIADNE_TESTING_EXPECT_SAME(actual, expected);
            };
            const auto check_vector = [&](const VP::RangeType& actual, const typename VectorModel::RangeType& native) {
                const VP::RangeType expected(native);
                ARIADNE_TESTING_EXPECT_EQUAL(actual.dimension(), expected.dimension());
                for (SizeType i = 0u; i != actual.dimension(); ++i) {
                    ARIADNE_TESTING_EXPECT_SAME(actual[i], expected[i]);
                }
            };
            check_scalar(scalar.range(BoundingMethod::Bernstein), native_scalar.range(BoundingMethod::Bernstein));
            check_scalar(scalar.range(subbox, BoundingMethod::Bernstein), native_scalar.range(subbox, BoundingMethod::Bernstein));
            check_scalar(scalar.range(BoundingMethod::Bernstein, 2u), native_scalar.range(BoundingMethod::Bernstein, 2u));
            check_scalar(scalar.range(subbox, BoundingMethod::Bernstein, 2u), native_scalar.range(subbox, BoundingMethod::Bernstein, 2u));
            check_scalar(scalar.range(singleton, BoundingMethod::Bernstein, 4u), native_scalar.range(singleton, BoundingMethod::Bernstein, 4u));
            check_vector(vector.range(BoundingMethod::Bernstein), native_vector.range(BoundingMethod::Bernstein));
            check_vector(vector.range(subbox, BoundingMethod::Bernstein), native_vector.range(subbox, BoundingMethod::Bernstein));
            check_vector(vector.range(BoundingMethod::Bernstein, 2u), native_vector.range(BoundingMethod::Bernstein, 2u));
            check_vector(vector.range(subbox, BoundingMethod::Bernstein, 2u), native_vector.range(subbox, BoundingMethod::Bernstein, 2u));
            const auto check_selection = [&](const auto& method, SizeType depth) {
                check_scalar(scalar.range(method, depth), native_scalar.range(method, depth));
                check_scalar(scalar.range(subbox, method, depth), native_scalar.range(subbox, method, depth));
                check_vector(vector.range(method, depth), native_vector.range(method, depth));
                check_vector(vector.range(subbox, method, depth), native_vector.range(subbox, method, depth));
                const typename SM::RangeType scalar_expected(native_scalar.range(subbox, method, depth));
                ARIADNE_TESTING_EXPECT_SAME(scalar_model.range(subbox, method, depth), scalar_expected);
                const typename VM::RangeType vector_expected(native_vector.range(subbox, method, depth));
                const auto vector_actual = vector_model.range(subbox, method, depth);
                ARIADNE_TESTING_EXPECT_EQUAL(vector_actual.dimension(), vector_expected.dimension());
                for (SizeType i = 0u; i != vector_expected.dimension(); ++i) {
                    ARIADNE_TESTING_EXPECT_SAME(vector_actual[i], vector_expected[i]);
                }
            };
            check_selection(BoundingMethod::Taylor, 0u);
            check_selection(BoundingMethod::Bernstein, 2u);
            check_selection(BoundingPolicy({BoundingMethod::Taylor, BoundingMethod::Bernstein}), 2u);
            ARIADNE_TESTING_EXPECT_EXCEPTION(scalar.range(BoundingMethod::Taylor, 1u));
            ARIADNE_TESTING_EXPECT_EXCEPTION(vector.range(subbox, BoundingMethod::Taylor, 1u));
            check_vector(vector.reference()._range_with_method(subbox, BoundingMethod::Bernstein, 2u), native_vector.range(subbox, BoundingMethod::Bernstein, 2u));
            const VP copy(vector);
            check_vector(copy.range(subbox, BoundingMethod::Bernstein, 2u), native_vector.range(subbox, BoundingMethod::Bernstein, 2u));
            const auto component = vector.get(0u);
            check_scalar(component.range(subbox, BoundingMethod::Bernstein, 2u), native_scalar.range(subbox, BoundingMethod::Bernstein, 2u));
            const auto split = vector.range(subbox, BoundingMethod::Bernstein, 2u);
            const auto unsplit = vector.range(subbox, BoundingMethod::Bernstein);
            ARIADNE_TESTING_EXPECT_SAME(split[0u], SP::RangeType(-0.125_x, 0.625_x, dp));
            ARIADNE_TESTING_EXPECT_SAME(split[1u], SP::RangeType(-0.25_x, 0.5_x, dp));
            ARIADNE_TESTING_PROVE(refines(split[0u], unsplit[0u]));
            ARIADNE_TESTING_PROVE(refines(split[1u], unsplit[1u]));
            const auto scalar_after = scalar.range();
            const auto vector_after = vector.range();
            ARIADNE_TESTING_EXPECT_SAME(scalar_after, scalar_before);
            for (SizeType i = 0u; i != vector.result_size(); ++i) {
                ARIADNE_TESTING_EXPECT_SAME(vector_after[i], vector_before[i]);
            }
            const VectorModel native_empty(0u, domain, swp);
            const VP empty(static_cast<const VP::Interface&>(native_empty));
            ARIADNE_TESTING_EXPECT_EQUAL(empty.range(subbox, BoundingMethod::Bernstein, 2u).dimension(), 0u);
            ARIADNE_TESTING_EXPECT_EXCEPTION(scalar.range(outside, BoundingMethod::Bernstein));
            ARIADNE_TESTING_EXPECT_EXCEPTION(vector.range(wrong_dimension, BoundingMethod::Bernstein, 1u));
            ARIADNE_TESTING_EXPECT_EXCEPTION(vector.range(reversed, BoundingMethod::Bernstein, 1u));
            ARIADNE_TESTING_EXPECT_EXCEPTION(empty.range(outside, BoundingMethod::Bernstein, 1u));
        };
        check.template operator()<ValidatedTaylorModelDP>(dp);
        check.template operator()<ValidatedBoundsTaylorModelDP>(dp);
        const MultiplePrecision precision(128_bits);
        check.template operator()<ValidatedTaylorModelMP>(precision);
        check.template operator()<ValidatedBoundsTaylorModelMP>(precision);
    }

    Void test_scaled_patch_numeric_helpers() {
        const MultiplePrecision mp(128_bits);
        const FloatDPError error(0.25_x, dp);
        ARIADNE_TESTING_EXPECT_SAME(convert_error_to_bounds(error), FloatDPBounds(-0.25_x, 0.25_x, dp));
        ARIADNE_TESTING_EXPECT_SAME(convert_error_to_bounds(PositiveFloatDPUpperBound(0.25_x, dp)), FloatDPBounds(-0.25_x, 0.25_x, dp));
        ARIADNE_TESTING_EXPECT_EQUAL(convert_error_to_bounds(PositiveFloatDPApproximation(FloatDPApproximation(0.25_x, dp))).raw(), FloatDP(0, dp));
        ARIADNE_TESTING_EXPECT_SAME(convert_error_to_bounds(FloatMPError(0.25_x, mp)), FloatMPBounds(-0.25_x, 0.25_x, mp));
        ARIADNE_TESTING_EXPECT_SAME(convert_error_to_bounds(PositiveFloatMPUpperBound(0.25_x, mp)), FloatMPBounds(-0.25_x, 0.25_x, mp));
        ARIADNE_TESTING_EXPECT_EQUAL(convert_error_to_bounds(PositiveFloatMPApproximation(FloatMPApproximation(0.25_x, mp))).raw(), FloatMP(0, mp));
        ARIADNE_TESTING_PROVE(contains(IntervalDomainType(-1, 1), FloatMPBounds(0, mp)));
        // Approximate membership carries possible, not definite, evidence. The validated enclosure is checked above.
        ARIADNE_TESTING_EXPECT_POSSIBLY(contains(IntervalDomainType(-1, 1), FloatMPApproximation(0, mp)));
        ARIADNE_TESTING_EXPECT_POSSIBLY(contains(BoxDomainType{
                                                     {-1, 1}
        },
                                                 Vector<FloatMPApproximation>{FloatMPApproximation(0, mp)}));
        std::ostringstream text;
        text << representation(FloatMP(2, mp));
        ARIADNE_TESTING_PROVE(!text.str().empty());
        ARIADNE_TESTING_PROVE(FloatDPApproximation(2, dp) == Int(2));
        ARIADNE_TESTING_PROVE(FloatDPBounds(2, dp) != Int(3));
        ARIADNE_TESTING_PROVE(FloatDPBounds(3, dp) > Int(2));
    }
    //! \brief Exercise an exact upper time section through the physical vector patch.
    void test_taylor_physical_endpoint_section() {
        const auto check = [this]<class Model>(typename Model::PrecisionType pr) {
            using Raw = typename Model::RawFloatType;
            using B = Bounds<Raw>;
            using E = typename Model::ErrorType;
            const Sweeper<Raw> policy = TrivialSweeper<Raw>(pr);
            const BoxDomainType domain{
                {2,       6},
                {0, 0.125_x}
            };
            const BoxDomainType state_domain{
                {2, 6}
            };
            const Model x = Model::coordinate(2u, 0u, policy);
            const Model t = Model::coordinate(2u, 1u, policy);
            Model model = x + t + x * t;
            model.set_error(E(Raw(0.125_x, pr)));
            const VectorScaledFunctionPatch<Model> patch(domain, Vector<Model>{model, -model});
            const auto endpoint = partial_evaluate(patch, 1u, B(0.125_x, pr));
            ARIADNE_TESTING_EXPECT_EQUAL(endpoint.domain(), state_domain);
            ARIADNE_TESTING_EXPECT_EQUAL(endpoint.precision(), pr);
            const auto values = endpoint(Vector<B>{B(5u, pr)});
            ARIADNE_TESTING_PROVE(refines(B(1.875_x, 2.125_x, pr), values[0u]));
            ARIADNE_TESTING_PROVE(refines(B(-2.125_x, -1.875_x, pr), values[1u]));
            ARIADNE_TESTING_EXPECT_EQUAL(patch.domain(), domain);
            ARIADNE_TESTING_PROVE(same(patch.model(0u), model));
        };
        check.template operator()<ValidatedTaylorModelDP>(dp);
        check.template operator()<ValidatedTaylorModelMP>(MultiplePrecision(128u));
    }

    //! \brief Exercise the actual shared physical-patch boundaries with native Bernstein models.
    void test_native_bernstein_physical_boundaries() {
        const auto check = [this]<class Model>(typename Model::PrecisionType pr) {
            using F = typename Model::RawFloatType;
            using B = Bounds<F>;
            using E = typename Model::ErrorType;
            using C = typename Model::CoefficientType;
            const Sweeper<F> policy = TrivialSweeper<F>(pr);
            static_assert(PolynomialModelConstruction<Model>);
            static_assert(PolynomialModelVectorConstruction<Model>);
            static_assert(PolynomialModelLifecycle<Model>);
            static_assert(PolynomialModelAccuracyControl<Model>);
            const BoxDomainType domain{
                { 2, 6},
                {-2, 2}
            };
            const auto coordinates = Model::coordinates(2u, policy);
            const auto physical = Model::scalings(domain, policy);
            const Vector<B> point{B(5u, pr), B(-0.5_x, pr)};
            const Vector<B> normalized{B(0.5_x, pr), B(-0.25_x, pr)};
            const Model x = coordinates[0u];
            const Model y = coordinates[1u];
            const auto mapped = ScaledFunctionPatchDetail::evaluate_physical_unchecked(physical, domain, point);
            ARIADNE_TESTING_EXPECT_SAME(mapped[0u], point[0u]);
            ARIADNE_TESTING_EXPECT_SAME(mapped[1u], point[1u]);
            Model model = x * y;
            model.set_error(E(0.125_x, pr));
            const Model saved = model;
            const auto value = ScaledFunctionPatchDetail::evaluate_physical_unchecked(model, domain, point);
            ARIADNE_TESTING_EXPECT_SAME(value, B(-0.25_x, 0u, pr));
            const auto gradient_value = ScaledFunctionPatchDetail::scaled_polynomial_gradient(model, domain, normalized);
            ARIADNE_TESTING_EXPECT_SAME(gradient_value[0u], B(-0.125_x, pr));
            ARIADNE_TESTING_EXPECT_SAME(gradient_value[1u], B(0.25_x, pr));
            const auto exported = ScaledFunctionPatchDetail::physical_polynomial(model, domain);
            ARIADNE_TESTING_EXPECT_SAME(evaluate(exported, point), value);
            const auto normalized_export = MultivariatePolynomial<B>(model.monomial_expansion_enclosure());
            ARIADNE_TESTING_EXPECT_SAME(evaluate(normalized_export, normalized), B(-0.125_x, pr));
            ARIADNE_TESTING_PROVE(same(model, saved));
            ARIADNE_TESTING_EXPECT_SAME((model[MultiIndex{0u, 0u}]), C(1u, pr));
            ARIADNE_TESTING_EXPECT_EQUAL(model.error().raw(), F(0.125_x, pr));

            const auto zeros = Model::zeros(0u, 2u, policy);
            const auto empty_values = ScaledFunctionPatchDetail::evaluate_physical_unchecked(zeros, domain, point);
            ARIADNE_TESTING_EXPECT_EQUAL(empty_values.size(), 0u);
            ARIADNE_TESTING_PROVE(empty_values.zero_element().precision() == pr);
            const auto constants = Model::constants(2u, Vector<B>{B(2u, pr), B(3u, pr)}, policy);
            ARIADNE_TESTING_EXPECT_SAME(evaluate(constants[0u], normalized), B(2u, pr));
            ARIADNE_TESTING_EXPECT_SAME(evaluate(constants[1u], normalized), B(3u, pr));
            const auto nullary = Model::scalings(BoxDomainType(), policy);
            ARIADNE_TESTING_EXPECT_EQUAL(nullary.size(), 0u);
            ARIADNE_TESTING_EXPECT_EQUAL(nullary.zero_element().argument_size(), 0u);
            Model assigned = saved;
            assigned = B(2u, pr);
            ARIADNE_TESTING_EXPECT_SAME(evaluate(assigned, normalized), B(2u, pr));
            assigned.clear();
            ARIADNE_TESTING_PROVE(same(assigned, saved.create()));
            Model ball = Model::unit_ball(2u, policy);
            ARIADNE_TESTING_EXPECT_SAME(evaluate(ball, normalized), B(-1, 1, pr));
            ball.clobber();
            ARIADNE_TESTING_PROVE(same(ball, saved.create_zero()));
            assigned.swap(model);
            ARIADNE_TESTING_PROVE(same(assigned, saved));
            ARIADNE_TESTING_PROVE(same(model, saved.create_zero()));
            ARIADNE_TESTING_PROVE(assigned.precision() == pr);
        };
        check.template operator()<ValidatedBoundsBernsteinModelDP>(dp);
        check.template operator()<ValidatedIntervalBernsteinModelDP>(dp);
        check.template operator()<ValidatedBoundsBernsteinModelMP>(MultiplePrecision(128u));
        check.template operator()<ValidatedIntervalBernsteinModelMP>(MultiplePrecision(128u));
    }
};

int main(int argc, char** argv) {
    ARIADNE_TESTING_SUITE("test_scaled_function_patch");
    ARIADNE_TESTING_ADD_TEST(TestScaledFunctionPatch, test_scaled_patch_values_and_domains);
    ARIADNE_TESTING_ADD_TEST(TestScaledFunctionPatch, test_scaled_patch_construction_contracts);
    ARIADNE_TESTING_ADD_TEST(TestScaledFunctionPatch, test_vector_patch_set_properties);
    ARIADNE_TESTING_ADD_TEST(TestScaledFunctionPatch, test_scaled_patch_numeric_helpers);
    ARIADNE_TESTING_ADD_TEST(TestScaledFunctionPatch, test_bernstein_physical_subbox_range);
    ARIADNE_TESTING_ADD_TEST(TestScaledFunctionPatch, test_bernstein_physical_subdivision_range);
    ARIADNE_TESTING_ADD_TEST(TestScaledFunctionPatch, test_polymorphic_bernstein_range);
    ARIADNE_TESTING_ADD_TEST(TestScaledFunctionPatch, test_taylor_physical_endpoint_section);
    ARIADNE_TESTING_ADD_TEST(TestScaledFunctionPatch, test_native_bernstein_physical_boundaries);
    return ARIADNE_TESTING_RUN_TESTS_WITH_ARGS(argc, argv);
}
