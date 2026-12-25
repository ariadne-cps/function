/***************************************************************************
 *            function/polynomial_model_reconditioning.hpp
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

/** @file function/polynomial_model_reconditioning.hpp
 *  @brief Shared structural reconditioning for unit-bounded tensor bases.
 */

#ifndef ARIADNE_POLYNOMIAL_MODEL_RECONDITIONING_HPP
#define ARIADNE_POLYNOMIAL_MODEL_RECONDITIONING_HPP

#include <limits>
#include <stdexcept>

#include "algebra/expansion.hpp"
#include "numeric/numeric.hpp"
#include "utility/array.hpp"
#include "utility/container.hpp"

namespace Ariadne::PolynomialModelReconditioningDetail {

//! \brief Validate a strictly increasing list of axes to abstract.
inline void check_discarded_axes(SizeType dimension, const Array<SizeType>& axes) {
    for (SizeType i = 0u; i != axes.size(); ++i) {
        if (axes[i] >= dimension || (i != 0u && axes[i - 1u] >= axes[i])) {
            throw std::invalid_argument("Discarded variables must be valid strictly increasing indices.");
        }
    }
}

//! \brief Insert the error as the linear mode of a new final variable.
//! \details Both the monomial and Chebyshev degree-one basis functions are
//! the identity on [-1,1]. Preserve existing coefficients and their order.
template<class C>
void embed_error_terms(const Expansion<MultiIndex, C>& source, const C& error_coefficient,
                       Expansion<MultiIndex, C>& target) {
    const SizeType dimension = source.argument_size();
    if (dimension == std::numeric_limits<SizeType>::max() || target.argument_size() != dimension + 1u) {
        throw std::invalid_argument("Invalid error embedding dimension.");
    }
    MultiIndex index(dimension + 1u);
    index[dimension] = 1u;
    target.append(index, error_coefficient);
    index[dimension] = 0u;
    for (auto iter = source.begin(); iter != source.end(); ++iter) {
        for (SizeType j = 0u; j != dimension; ++j) {
            index[j] = iter->index()[j];
        }
        target.append(index, C(iter->coefficient()));
    }
}

//! \brief Keep modes independent of the discarded axes and charge all others once.
//! \details Each tensor mode has absolute value at most one on the unit box.
//! This applies to monomial and Chebyshev modes regardless of their degree.
//! Do not substitute zero for a discarded variable (even Chebyshev modes
//! can be nonzero there). The caller supplies the original error in error.
template<class C, class E>
void discard_terms(const Expansion<MultiIndex, C>& source, const Array<SizeType>& axes,
                   Expansion<MultiIndex, C>& target, E& error) {
    const SizeType dimension = source.argument_size();
    check_discarded_axes(dimension, axes);
    const auto kept = complement(dimension, axes);
    if (target.argument_size() != kept.size()) {
        throw std::invalid_argument("Invalid dimension for variable abstraction.");
    }
    MultiIndex index(kept.size());
    target.reserve(source.size() + 1u);
    for (auto iter = source.begin(); iter != source.end(); ++iter) {
        bool keep = true;
        for (SizeType k = 0u; k != axes.size(); ++k) {
            if (iter->index()[axes[k]] != 0u) {
                keep = false;
                break;
            }
        }
        if (keep) {
            for (SizeType k = 0u; k != kept.size(); ++k) {
                index[k] = iter->index()[kept[k]];
            }
            target.append(index, C(iter->coefficient()));
        } else {
            error += mag(C(iter->coefficient()));
        }
    }
}

} // namespace Ariadne::PolynomialModelReconditioningDetail

#endif // ARIADNE_POLYNOMIAL_MODEL_RECONDITIONING_HPP
