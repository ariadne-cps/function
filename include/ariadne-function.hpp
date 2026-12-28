/***************************************************************************
 *            ariadne-function.hpp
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

/** @file ariadne-function.hpp
 *  @brief Public umbrella header for the Ariadne Function module.
 */

#ifndef ARIADNE_FUNCTION_MODULE_HPP
#define ARIADNE_FUNCTION_MODULE_HPP

#include "function/affine.hpp"
#include "function/affine_model.hpp"
#include "function/bounding_method.hpp"
#include "function/chebyshev_model.hpp"
#include "function/declarations.hpp"
#include "function/domain.hpp"
#include "function/formula.hpp"
#include "function/function.hpp"
#include "function/function_model.hpp"
#include "function/function_patch.hpp"
#include "function/measurable_function.hpp"
#include "function/multifunction.hpp"
#include "function/polynomial_approximation.hpp"
#include "function/polynomial_model_configuration.hpp"
#include "function/polynomial_model_conversion.hpp"
#include "function/polynomial_model_factory.hpp"
#include "function/configured_polynomial_operations.hpp"
#include "function/procedure.hpp"
#include "function/scaling.hpp"
#include "function/taylor_function.hpp"
#include "function/taylor_model.hpp"
#include "function/taylor_multifunction.hpp"
#include "function/taylor_remainder_policy.hpp"

#include "ariadne-geometry.hpp"

#endif // ARIADNE_FUNCTION_MODULE_HPP
