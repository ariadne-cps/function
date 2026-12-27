/***************************************************************************
 *            function/polynomial_model_evaluation.hpp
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

/** @file function/polynomial_model_evaluation.hpp
 *  @brief Common componentwise evaluation of normalized polynomial models.
 */

#ifndef ARIADNE_POLYNOMIAL_MODEL_EVALUATION_HPP
#define ARIADNE_POLYNOMIAL_MODEL_EVALUATION_HPP

#include "algebra/algebra.hpp"
#include "algebra/vector.hpp"

namespace Ariadne::PolynomialModelEvaluationDetail {

//! \brief Apply a scalar evaluator to a native model vector.
//! \details The evaluator determines the domain contract (checked or caller
//! certified) and numerical result type. Evaluate the zero prototype to
//! retain result characteristics and validate empty-output arguments.
template<class M, class Evaluator>
auto vector_evaluate(const Vector<M>& models, const Evaluator& evaluator) {
    const auto prototype = evaluator(models.zero_element());
    using R = decltype(evaluator(models.zero_element()));
    return Vector<R>(models.size(), [&](SizeType i) {
        return evaluator(models[i]);
    }, characteristics(prototype));
}

//! \brief Convert a numerical result to an explicitly requested precision.
template<class To, class From>
    requires requires(const From& value, typename To::PrecisionType precision) { To(value, precision); }
To evaluation_precision(const From& value, typename To::PrecisionType precision) {
    return To(value, precision);
}

//! \brief Convert a numerical vector while preserving empty result characteristics.
template<class To, class From>
Vector<To> evaluation_precision(const Vector<From>& values, typename To::PrecisionType precision) {
    Vector<To> result(values.size(), To(precision));
    for (SizeType i = 0u; i != values.size(); ++i) {
        result.set(i, To(values[i], precision));
    }
    return result;
}

//! \brief Bridge a polymorphic evaluation request to the model's native precision.
//! \details The caller has already certified the actual physical argument.
//! Bounds conversions are outward; the evaluator runs only at native precision.
//! Convert the result back to the requested precision at the interface boundary.
//! No conversion of the stored polynomial, policy or remainder is involved.
template<class Native, class Requested, class Evaluator>
auto evaluate_at_native_precision(const Vector<Requested>& point,
                                  typename Native::PrecisionType native_precision,
                                  const Evaluator& evaluator) {
    const auto requested_precision = point.zero_element().precision();
    if constexpr (Same<Native, Requested>) {
        if (native_precision == requested_precision) {
            return evaluator(point);
        }
    }
    const auto native_point = evaluation_precision<Native>(point, native_precision);
    return evaluation_precision<Requested>(evaluator(native_point), requested_precision);
}

//! \brief Recover a scalar native model after generic function evaluation.
template<class M>
M extract_function_result(const ElementaryAlgebra<typename M::GenericNumericType>& result, const M&) {
    return result.template extract<M>();
}

//! \brief Recover native vector outputs with the argument's model characteristics.
//! \details In particular, do not infer characteristics from a nonexistent first output.
template<class M>
Vector<M> extract_function_result(const Vector<ElementaryAlgebra<typename M::GenericNumericType>>& result,
                                  const M& prototype) {
    return Vector<M>(result.size(), [&](SizeType i) {
        return result[i].template extract<M>();
    }, characteristics(prototype));
}

//! \brief Recover homogeneous native arguments from the elementary algebra.
//! \details Extract the typed zero prototype too: it specifies the source
//! dimension and precision even for a nullary outer function. Extraction
//! rejects a different concrete algebra rather than converting its basis.
template<class M>
Vector<M> extract_function_arguments(const Vector<ElementaryAlgebra<typename M::GenericNumericType>>& arguments) {
    const M prototype = arguments.zero_element().template extract<M>();
    return extract_function_result<M>(arguments, prototype);
}

//! \brief Erase a homogeneous native model vector while retaining its prototype.
template<class M>
auto erase_function_models(const Vector<M>& models) {
    using A = ElementaryAlgebra<typename M::GenericNumericType>;
    return Vector<A>(models.size(), [&](SizeType i) {
        return A(models[i]);
    }, characteristics(A(models.zero_element())));
}

//! \brief Evaluate a generic univariate function in the selected native algebra.
//! \details Keep existing direct virtual calls when available; otherwise
//! use the existing elementary-algebra type erasure, without changing basis.
template<class Function, class M>
auto evaluate_function(const Function& function, const M& argument) {
    if constexpr (requires { function.evaluate(argument); }) {
        return function.evaluate(argument);
    } else {
        using A = ElementaryAlgebra<typename M::GenericNumericType>;
        return extract_function_result<M>(function.evaluate(A(argument)), argument.create_zero());
    }
}

//! \brief Evaluate a generic multivariate function in the selected native algebra.
//! \details Preserve the typed zero prototype even with zero arguments.
//! The caller supplies already constructed native argument models.
template<class Function, class M>
auto evaluate_function(const Function& function, const Vector<M>& arguments) {
    if constexpr (requires { function.evaluate(arguments); }) {
        return function.evaluate(arguments);
    } else {
        const M prototype = arguments.zero_element();
        return extract_function_result<M>(function.evaluate(erase_function_models(arguments)), prototype);
    }
}

} // namespace Ariadne::PolynomialModelEvaluationDetail

#endif // ARIADNE_POLYNOMIAL_MODEL_EVALUATION_HPP
