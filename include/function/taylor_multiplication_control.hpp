/***************************************************************************
 *            function/taylor_multiplication_control.hpp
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

/** @file function/taylor_multiplication_control.hpp
 *  @brief Internal experimental control for certified early degree cutoff.
 */
#ifndef ARIADNE_TAYLOR_MULTIPLICATION_CONTROL_HPP
#define ARIADNE_TAYLOR_MULTIPLICATION_CONTROL_HPP

namespace Ariadne::TaylorModelDetail {

//! \brief Production default; no effect on the configured final sweeper.
inline thread_local bool early_degree_cutoff_enabled = true;

//! \brief Temporarily select full aggregation or allow certified early cutoff.
//! \details Internal diagnostic experiment only. Nested scopes restore the
//! previous setting, including on exceptions.
class ScopedEarlyDegreeCutoff {
    bool _previous;

  public:
    explicit ScopedEarlyDegreeCutoff(bool enabled) noexcept
        : _previous(early_degree_cutoff_enabled) { early_degree_cutoff_enabled = enabled; }
    ~ScopedEarlyDegreeCutoff() { early_degree_cutoff_enabled = _previous; }
    ScopedEarlyDegreeCutoff(const ScopedEarlyDegreeCutoff&) = delete;
    ScopedEarlyDegreeCutoff& operator=(const ScopedEarlyDegreeCutoff&) = delete;
};

} // namespace Ariadne::TaylorModelDetail

#endif
