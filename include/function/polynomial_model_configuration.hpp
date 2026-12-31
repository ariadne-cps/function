/***************************************************************************
 *            function/polynomial_model_configuration.hpp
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

/** @file function/polynomial_model_configuration.hpp
 *  @brief Independent mathematical choices for a validated polynomial model.
 */

#ifndef ARIADNE_POLYNOMIAL_MODEL_CONFIGURATION_HPP
#define ARIADNE_POLYNOMIAL_MODEL_CONFIGURATION_HPP

#include "function/bounding_method.hpp"

namespace Ariadne {

//! \brief Scalar approximation construction, independent of model basis and bounding strategy.
enum class ApproximationMethod {
    Taylor,    //!< Certified Taylor truncation about the midpoint of the inner range.
    Chebyshev, //!< Certified interpolation at Chebyshev roots.
    Bernstein  //!< Certified direct sampling in the Bernstein basis.
};

//! \brief Stored polynomial representation, not the approximation or bounding algorithm.
enum class PolynomialBasis {
    Taylor,    //!< Monomial representation.
    Chebyshev, //!< Tensor Chebyshev representation.
    Bernstein  //!< Tensor Bernstein control representation.
};

//! \brief A validated choice of three independent mathematical axes.
//! \details This value does not select precision, coefficient family, degree,
//! sweeper or certificate depth. Subdivision depth belongs to the bounding
//! selection. All choices are explicit; no unavailable basis is substituted.
class PolynomialModelConfiguration {
    ApproximationMethod _approximation;
    PolynomialBasis _basis;
    BoundingSelection _bounding;
    SizeType _subdivision_depth;

  public:
    //! \brief Construct an explicit configuration, rejecting unavailable choices.
    PolynomialModelConfiguration(ApproximationMethod approximation, PolynomialBasis basis,
                                 BoundingSelection bounding, SizeType subdivision_depth = 0u)
        : _approximation(approximation), _basis(basis), _bounding(std::move(bounding)),
          _subdivision_depth(subdivision_depth) {
        switch (_approximation) {
            case ApproximationMethod::Taylor:
            case ApproximationMethod::Chebyshev:
            case ApproximationMethod::Bernstein:
                break;
            default:
                throw std::invalid_argument("Unavailable polynomial approximation method.");
        }
        switch (_basis) {
            case PolynomialBasis::Taylor:
            case PolynomialBasis::Chebyshev:
            case PolynomialBasis::Bernstein:
                break;
            default:
                throw std::invalid_argument("Unknown polynomial basis.");
        }
        BoundingDetail::check(_bounding, _subdivision_depth);
    }

    //! \brief Homogeneous Taylor configuration; no distinct numerical backend.
    static PolynomialModelConfiguration taylor() {
        return {ApproximationMethod::Taylor, PolynomialBasis::Taylor, BoundingMethod::Taylor};
    }

    //! \brief Homogeneous Chebyshev configuration; no distinct numerical backend.
    static PolynomialModelConfiguration chebyshev() {
        return {ApproximationMethod::Chebyshev, PolynomialBasis::Chebyshev, BoundingMethod::Chebyshev};
    }

    //! \brief Homogeneous Bernstein configuration; direct sampling, native controls and Bernstein bounds.
    static PolynomialModelConfiguration bernstein() {
        return {ApproximationMethod::Bernstein, PolynomialBasis::Bernstein, BoundingMethod::Bernstein};
    }

    //! \brief Scalar approximation algorithm.
    ApproximationMethod approximation_method() const { return _approximation; }
    //! \brief Stored polynomial basis.
    PolynomialBasis polynomial_basis() const { return _basis; }
    //! \brief Explicit bounding method or intersection.
    const BoundingSelection& bounding_selection() const { return _bounding; }
    //! \brief Bernstein subdivision depth, zero for other methods.
    SizeType subdivision_depth() const { return _subdivision_depth; }
};

} // namespace Ariadne

#endif // ARIADNE_POLYNOMIAL_MODEL_CONFIGURATION_HPP
