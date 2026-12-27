/***************************************************************************
 *            benchmark_native_model_accuracy_frontier_interval.cpp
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

/** @file benchmark_native_model_accuracy_frontier_interval.cpp
 *  @brief Measure the certified accuracy frontier for Interval coefficients.
 */

#include "native_model_accuracy_frontier_benchmark.hpp"

int main(int argc, const char* argv[]) {
    return Ariadne::NativeModelBenchmarkDetail::run_accuracy_frontier<true>(argc, argv);
}
