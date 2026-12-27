/***************************************************************************
 *            chebyshev_function_dp_submodule.cpp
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
 *  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the
 *  GNU General Public License for more details.
 *
 *  You should have received a copy of the GNU General Public License
 *  along with Ariadne Function. If not, see <https://www.gnu.org/licenses/>.
 */

/** @file chebyshev_function_dp_submodule.cpp
 *  @brief Physical validated Chebyshev function model bindings (DP).
 */

#include "function/chebyshev_model.hpp"
#include "physical_model_bindings.hpp"

namespace Ariadne {

//! \brief Register physical Chebyshev patch pairs using the common numeric interface.
void export_chebyshev_function_models_dp(pybind11::module& module) {
    PhysicalModelPythonDetail::export_reconditionable_patch_pair<ValidatedBoundsChebyshevModelDP>(
        module, "ValidatedScalarMultivariateBoundsChebyshevFunctionModelDP",
        "ValidatedVectorMultivariateBoundsChebyshevFunctionModelDP");
    PhysicalModelPythonDetail::export_reconditionable_patch_pair<ValidatedIntervalChebyshevModelDP>(
        module, "ValidatedScalarMultivariateIntervalChebyshevFunctionModelDP",
        "ValidatedVectorMultivariateIntervalChebyshevFunctionModelDP");
}

} // namespace Ariadne
