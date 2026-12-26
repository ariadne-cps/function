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

} // namespace Ariadne::PolynomialModelEvaluationDetail

#endif // ARIADNE_POLYNOMIAL_MODEL_EVALUATION_HPP
