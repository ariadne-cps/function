/***************************************************************************
 *            polynomial_approximation_submodule.cpp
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

/** @file polynomial_approximation_submodule.cpp
 *  @brief Python access to native certified approximation strategy selection.
 */

#include <stdexcept>
#include <string>

#include "function/polynomial_approximation.hpp"
#include "function/taylor_model.hpp"
#include "pybind11.hpp"

namespace Ariadne {

namespace {

//! \brief Resolve an explicit Python operator name to an audited C++ operator.
ValidatedTaylorModelDP approximate_named(const std::string& op, const ValidatedTaylorModelDP& argument,
                                         ApproximationMethod method, DegreeType approximation_degree, SizeType certificate_depth) {
    if (op == "tanh") {
        return approximate(Tanh{}, argument, method, approximation_degree, certificate_depth);
    }
    if (op == "sigmoid") {
        return approximate(Sigmoid{}, argument, method, approximation_degree, certificate_depth);
    }
    if (op == "softplus") {
        return approximate(Softplus{}, argument, method, approximation_degree, certificate_depth);
    }
    if (op == "atan") {
        return approximate(Atan{}, argument, method, approximation_degree, certificate_depth);
    }
    if (op == "exp") {
        return approximate(Exp{}, argument, method, approximation_degree, certificate_depth);
    }
    if (op == "sin") {
        return approximate(Sin{}, argument, method, approximation_degree, certificate_depth);
    }
    if (op == "cos") {
        return approximate(Cos{}, argument, method, approximation_degree, certificate_depth);
    }
    if (op == "sqr") {
        return approximate(Sqr{}, argument, method, approximation_degree, certificate_depth);
    }
    if (op == "rec") {
        return approximate(Rec{}, argument, method, approximation_degree, certificate_depth);
    }
    if (op == "log") {
        return approximate(Log{}, argument, method, approximation_degree, certificate_depth);
    }
    if (op == "sqrt") {
        return approximate(Sqrt{}, argument, method, approximation_degree, certificate_depth);
    }
    if (op == "asin") {
        return approximate(Asin{}, argument, method, approximation_degree, certificate_depth);
    }
    if (op == "acos") {
        return approximate(Acos{}, argument, method, approximation_degree, certificate_depth);
    }
    if (op == "tan") {
        return approximate(Tan{}, argument, method, approximation_degree, certificate_depth);
    }
    if (op == "abs") {
        return approximate(Abs{}, argument, method, approximation_degree, certificate_depth);
    }
    throw std::invalid_argument("Unknown certified approximation operator; expected tanh, sigmoid, softplus, atan, exp, sin, cos, sqr, rec, log, sqrt, asin, acos, tan or abs.");
}

//! \brief Resolve an explicit Python name for a binary certified approximation.
ValidatedTaylorModelDP approximate_binary_named(const std::string& op, const ValidatedTaylorModelDP& left, const ValidatedTaylorModelDP& right,
                                                ApproximationMethod method, DegreeType approximation_degree, SizeType certificate_depth) {
    if (op == "min") {
        return approximate(Min{}, left, right, method, approximation_degree, certificate_depth);
    }
    if (op == "max") {
        return approximate(Max{}, left, right, method, approximation_degree, certificate_depth);
    }
    throw std::invalid_argument("Unknown certified binary approximation operator; expected min or max.");
}

//! \brief Resolve an explicit Python name for an integer-graded certified approximation.
ValidatedTaylorModelDP approximate_graded_named(const std::string& op, const ValidatedTaylorModelDP& argument, Int parameter,
                                                ApproximationMethod method, DegreeType approximation_degree, SizeType certificate_depth) {
    if (op == "pow") {
        return approximate(Pow{}, argument, parameter, method, approximation_degree, certificate_depth);
    }
    if (op == "root") {
        return approximate(Root{}, argument, parameter, method, approximation_degree, certificate_depth);
    }
    throw std::invalid_argument("Unknown certified integer-graded approximation operator; expected pow or root.");
}

} // namespace

//! \brief Export the certified dispatcher for the native normalized Python model.
void export_polynomial_approximation(pybind11::module& module) {
    pybind11::enum_<ApproximationMethod>(module, "ApproximationMethod")
        .value("Taylor", ApproximationMethod::Taylor)
        .value("Chebyshev", ApproximationMethod::Chebyshev);
    module.def("approximate", &approximate_named, pybind11::arg("op"), pybind11::arg("argument"),
               pybind11::arg("method"), pybind11::arg("degree"), pybind11::arg("certificate_depth") = 4u,
               "Certified approximation in the input model's native basis. "
               "Operators: tanh, sigmoid, softplus, atan, exp, sin, cos, sqr, rec, log, sqrt, asin, acos, tan, abs.");
    module.def("approximate", &approximate_binary_named, pybind11::arg("op"), pybind11::arg("left"), pybind11::arg("right"),
               pybind11::arg("method"), pybind11::arg("degree"), pybind11::arg("certificate_depth") = 4u,
               "Certified minimum or maximum of two models. The degree and certificate depth apply to the absolute value of their half-difference.");
    module.def("approximate", &approximate_graded_named, pybind11::arg("op"), pybind11::arg("argument"), pybind11::arg("parameter"),
               pybind11::arg("method"), pybind11::arg("degree"), pybind11::arg("certificate_depth") = 4u,
               "Certified integer power or real integer root. The parameter is the exponent for pow and the order for root.");
}

} // namespace Ariadne
