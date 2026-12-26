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
#include "algebra/vector.hpp"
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

//! \brief Replace each component remainder by its own independent final coordinate.
//! \details Sharing a single error coordinate would impose a false correlation.
//! Use only the scalar structural kernels; preserve the typed empty prototype.
template<class M>
Vector<M> vector_embed_error(const Vector<M>& models) {
    const SizeType dimension = models.zero_element().argument_size();
    const SizeType count = models.size();
    if (count > std::numeric_limits<SizeType>::max() - dimension) {
        throw std::invalid_argument("Invalid vector error embedding dimension.");
    }
    Vector<M> result(count, M(dimension + count, models.zero_element().properties()));
    for (SizeType i = 0u; i != count; ++i) {
        const M prefix = embed(0u, models[i], i);
        result.set(i, embed(0u, embed_error(prefix), count - i - 1u));
    }
    return result;
}

//! \brief Abstract the same normalized axes from every component.
//! \details Validate indices even when the vector has no outputs.
template<class M>
Vector<M> vector_discard_variables(const Vector<M>& models, const Array<SizeType>& axes) {
    const auto prototype = discard_variables(models.zero_element(), axes);
    Vector<M> result(models.size(), prototype);
    for (SizeType i = 0u; i != models.size(); ++i) {
        result.set(i, discard_variables(models[i], axes));
    }
    return result;
}

} // namespace Ariadne::PolynomialModelReconditioningDetail

#endif // ARIADNE_POLYNOMIAL_MODEL_RECONDITIONING_HPP
