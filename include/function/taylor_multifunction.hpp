/***************************************************************************
 *            function/taylor_multifunction.hpp
 *
 *  Copyright 2012-21  Pieter Collins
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

/*
 *  This program is free software; you can redistribute it and/or modify
 *  it under the terms of the GNU General Public License as published by
 *  the Free Software Foundation; either version 2 of the License, or
 *  (at your option) any later version.
 *
 *  This program is distributed in the hope that it will be useful,
 *  but WITHOUT ANY WARRANTY; without even the implied warranty of
 *  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 *  GNU Library General Public License for more details.
 *
 *  You should have received a copy of the GNU General Public License
 *  along with this program; if not, write to the Free Software
 *  Foundation, Inc., 59 Temple Place - Suite 330, Boston, MA 02111-1307, USA.
 */

/*! @file function/taylor_multifunction.hpp
 *  \brief Multivalued functions based on Taylor polynomials
 */

#ifndef ARIADNE_TAYLOR_MULTIFUNCTION_HPP
#define ARIADNE_TAYLOR_MULTIFUNCTION_HPP

#include "algebra/algebra.hpp"
#include "algebra/differential.hpp"
#include "algebra/evaluate.hpp"
#include "algebra/matrix.hpp"
#include "algebra/multi_index.hpp"
#include "algebra/polynomial.hpp"
#include "algebra/vector.hpp"
#include "geometry/box.hpp"
#include "geometry/interval_set.hpp"
#include "geometry/set_wrapper.hpp"
#include "interval/interval.hpp"
#include "multifunction.hpp"
#include "numeric/numeric.hpp"
#include "scaled_function_patch.hpp"
#include "taylor_model.hpp"

namespace Ariadne {

/** @brief Test whether the first operand is less than the second. */
inline ValidatedLowerKleenean operator<(const UpperBound<FloatMP>& x1, const LowerBound<FloatDP>& x2) {
    if (x1.raw() < x2.raw()) {
        return true;
    } else {
        return ValidatedLowerKleenean(ValidatedKleenean(LogicalValue::INDETERMINATE));
    }
}
/** @brief Test whether the first operand is greater than the second. */
inline ValidatedLowerKleenean operator>(const LowerBound<FloatMP>& x1, const UpperBound<FloatDP>& x2) {
    if (x1.raw() > x2.raw()) {
        return true;
    } else {
        return ValidatedLowerKleenean(ValidatedKleenean(LogicalValue::INDETERMINATE));
    }
}

template<class M>
class ScaledFunctionPatchMixin;

/** @brief Factory constructing compatible scaled function patch. */
template<class F>
class ScaledFunctionPatchFactory<ValidatedIntervalTaylorModel<F>> {
    using M = ValidatedIntervalTaylorModel<F>;

  public:
    using Paradigm = typename M::Paradigm;
    using PrecisionType = typename M::PrecisionType;
    using ErrorPrecisionType = typename M::ErrorPrecisionType;
    using PropertiesType = typename M::PropertiesType;

    /** @brief Construct a \c ScaledFunctionPatchFactory from properties. */
    explicit ScaledFunctionPatchFactory(const PropertiesType& properties) : _properties(properties) {}
    /** @brief Return the model configuration properties. */
    PropertiesType properties() const { return _properties; }

  private:
    PropertiesType _properties;
};

/** @brief Reusable implementation of scaled function patch. */
template<class F>
class ScaledFunctionPatchMixin<ValidatedIntervalTaylorModel<F>>
    : public MultifunctionInterface<ValidatedTag, Real(RealVector), CompactSet> {
    using M = ValidatedIntervalTaylorModel<F>;
    using P = ValidatedTag;
    using RES = Real;
    /** @brief Convert to the common interface or value type. */
    const ScaledFunctionPatch<M>& _upcast() const { return static_cast<const ScaledFunctionPatch<M>&>(*this); }

  protected:
    //! \brief Retain the exact DP physical domain across type erasure.
    std::optional<BoxDomainType> _bounded_domain() const override { return this->_upcast().domain(); }
    /** @brief Evaluate with the supplied arguments. */
    virtual CompactSet<P, RES> _call(const Argument<Number<P>>& x) const override;
    // The concrete scaled patch supplies its formatter.
    /** @brief Write the value to the output stream. */
    virtual OutputStream& _write(OutputStream&) const override = 0;
};

/** @brief Reusable implementation of vector scaled function patch. */
template<class F>
class VectorScaledFunctionPatchMixin<ValidatedIntervalTaylorModel<F>>
    : public MultifunctionInterface<ValidatedTag, RealVector(RealVector), CompactSet> {
    using M = ValidatedIntervalTaylorModel<F>;
    using P = ValidatedTag;
    using RES = RealVector;
    /** @brief Convert to the common interface or value type. */
    const VectorScaledFunctionPatch<M>& _upcast() const { return static_cast<const VectorScaledFunctionPatch<M>&>(*this); }

  protected:
    //! \brief Retain the exact DP physical domain across type erasure.
    std::optional<BoxDomainType> _bounded_domain() const override { return this->_upcast().domain(); }
    /** @brief Evaluate with the supplied arguments. */
    virtual CompactSet<P, RES> _call(const Argument<Number<P>>& x) const override;
    // The concrete scaled patch supplies its formatter.
    /** @brief Write the value to the output stream. */
    virtual OutputStream& _write(OutputStream&) const override = 0;
};

/** @brief Validated scalar Taylor model with interval coefficients.
 *  Evaluation gives a validated enclosure of pointwise values. It does not
 *  impose a shared coefficient selection between evaluations at distinct
 *  arguments; such temporal correlations require an explicit model.
 */
template<class F>
class ValidatedIntervalTaylorFunctionModel
    : public ScaledFunctionPatch<ValidatedIntervalTaylorModel<F>> {
    using P = ValidatedTag;
    using M = ValidatedIntervalTaylorModel<F>;
    using RES = Real;

  public:
    /** @brief Construct a \c ValidatedIntervalTaylorFunctionModel from f. */
    ValidatedIntervalTaylorFunctionModel(const ScaledFunctionPatch<M>& f) : ScaledFunctionPatch<M>(f) {}
    using ScaledFunctionPatch<M>::ScaledFunctionPatch;
    /** @brief Apply the callable to the supplied arguments. */
    Interval<UpperBound<F>> operator()(const Vector<Bounds<F>>& x) const {
        return evaluate(static_cast<const ScaledFunctionPatch<M>&>(*this), x);
    }
    /** @brief Apply the callable to the supplied arguments. */
    CompactSet<P, RES> operator()(const Vector<Number<P>>& x) const { return this->_call(x); }
};

/** @brief Vector of validated Taylor models with interval coefficients.
 *  Pointwise evaluation yields a compact box enclosure. The box need not
 *  preserve dependencies between components or coefficient choices.
 */
template<class F>
class ValidatedVectorIntervalTaylorFunctionModel
    : public VectorScaledFunctionPatch<ValidatedIntervalTaylorModel<F>> {
    using P = ValidatedTag;
    using M = ValidatedIntervalTaylorModel<F>;
    using RES = RealVector;

  public:
    /** @brief Construct a \c ValidatedVectorIntervalTaylorFunctionModel from f. */
    ValidatedVectorIntervalTaylorFunctionModel(const VectorScaledFunctionPatch<M>& f) : VectorScaledFunctionPatch<M>(f) {}
    using VectorScaledFunctionPatch<M>::VectorScaledFunctionPatch;
    /** @brief Apply the callable to the supplied arguments. */
    Box<Interval<UpperBound<F>>> operator()(const Vector<Bounds<F>>& x) const {
        return Box<Interval<UpperBound<F>>>(evaluate(static_cast<const VectorScaledFunctionPatch<M>&>(*this), x));
    }
    /** @brief Apply the callable to the supplied arguments. */
    CompactSet<P, RES> operator()(const Vector<Number<P>>& x) const { return this->_call(x); }
};

//! \brief Make an owning snapshot of a physical scalar Interval patch.
//! \details Evaluation retains the original physical domain and native
//! arithmetic precision. The returned compact set's generic bounding_box()
//! is an outward DP enclosure by Geometry's existing interface contract.
//! No single-valued function is constructed.
template<class F>
ValidatedCompactScalarMultivariateMultifunction
    make_interval_taylor_compact_multifunction(const ScaledFunctionPatch<ValidatedIntervalTaylorModel<F>>& patch) {
    return ValidatedCompactScalarMultivariateMultifunction(ValidatedIntervalTaylorFunctionModel<F>(patch));
}

//! \brief Make an owning snapshot of a physical vector Interval patch.
//! \details The compact image is a box, not a certificate of correlations
//! between components. The generic bounding_box() is an outward DP enclosure.
template<class F>
ValidatedCompactVectorMultivariateMultifunction
    make_interval_taylor_compact_multifunction(const VectorScaledFunctionPatch<ValidatedIntervalTaylorModel<F>>& patch) {
    return ValidatedCompactVectorMultivariateMultifunction(ValidatedVectorIntervalTaylorFunctionModel<F>(patch));
}

/** @brief Set of functions enclosed by an interval Taylor model. */
template<class F>
class ValidatedIntervalTaylorFunctionSet
    //    : public FunctionSet<ValidatedTag,Real(RealVector),CompactSet>::Interface
    : public CompactSet<ValidatedTag, Real(RealVector)>::Interface {
    using P = ValidatedTag;
    using M = ValidatedIntervalTaylorModel<F>;
    using RES = Real;
    ValidatedIntervalTaylorFunctionModel<F> _function_model;

  public:
    /** @brief Construct a \c ValidatedIntervalTaylorFunctionSet from f. */
    ValidatedIntervalTaylorFunctionSet(const ScaledFunctionPatch<M>& f) : _function_model(f) {}
    //! \brief Preserve the exact physical domain of the owning scalar model.
    std::optional<BoxDomainType> _bounded_domain() const override { return this->_function_model.domain(); }
    /** @brief Apply the callable to the supplied arguments. */
    CompactSet<P, RES> operator()(const Vector<Number<P>>& x) const { return this->_function_model(x); }
    /** @brief Write the value to the output stream. */
    friend OutputStream& operator<<(OutputStream& os, const ValidatedIntervalTaylorFunctionSet<F>& fs) {
        return os << "FunctionSet(" << fs._function_model << ")";
    }

  private:
    /** @brief Evaluate with the supplied arguments. */
    CompactSet<P, RES> _call(const Vector<Number<P>>& x) const override { return this->operator()(x); }
    /** @brief Write the value to the output stream. */
    OutputStream& _write(OutputStream& os) const override { return os << *this; }
};

/** @brief Set of vector functions enclosed by interval Taylor models. */
template<class F>
class ValidatedVectorIntervalTaylorFunctionSet
    //    : public FunctionSet<ValidatedTag,Real(RealVector),CompactSet>::Interface
    : public CompactSet<ValidatedTag, RealVector(RealVector)>::Interface {
    using P = ValidatedTag;
    using M = ValidatedIntervalTaylorModel<F>;
    using RES = RealVector;
    ValidatedVectorIntervalTaylorFunctionModel<F> _function_model;

  public:
    /** @brief Construct a \c ValidatedVectorIntervalTaylorFunctionSet from f. */
    ValidatedVectorIntervalTaylorFunctionSet(const VectorScaledFunctionPatch<M>& f) : _function_model(f) {}
    //! \brief Preserve the exact physical domain of the owning vector model.
    std::optional<BoxDomainType> _bounded_domain() const override { return this->_function_model.domain(); }
    /** @brief Apply the callable to the supplied arguments. */
    CompactSet<P, RES> operator()(const Vector<Number<P>>& x) const { return this->_function_model(x); }
    /** @brief Write the value to the output stream. */
    friend OutputStream& operator<<(OutputStream& os, const ValidatedVectorIntervalTaylorFunctionSet<F>& fs) {
        return os << "FunctionSet(" << fs._function_model << ")";
    }

  private:
    /** @brief Evaluate with the supplied arguments. */
    CompactSet<P, RES> _call(const Vector<Number<P>>& x) const override { return this->operator()(x); }
    /** @brief Write the value to the output stream. */
    OutputStream& _write(OutputStream& os) const override { return os << *this; }
};

/** @brief Curried interval Taylor representation of a trajectory set.
 *  The underlying model has n+1 arguments (n initial-state coordinates,
 *  followed by time) and n output components. This is a representation
 *  of candidate trajectories, not an integration certificate.
 */
template<class F>
class ValidatedIntervalTaylorCurriedTrajectorySet
    : public CompactSet<ValidatedTag, RealVector(Real)>::Interface {
    using P = ValidatedTag;
    using M = ValidatedIntervalTaylorModel<F>;
    using RES = RealVector;
    ValidatedVectorIntervalTaylorFunctionModel<F> _flow_model;
    Vector<Number<P>> _initial_state;

  public:
    /** @brief Construct a \c ValidatedIntervalTaylorCurriedTrajectorySet from phi, x0. */
    ValidatedIntervalTaylorCurriedTrajectorySet(const ValidatedVectorIntervalTaylorFunctionModel<F>& phi, Vector<Number<P>> x0)
        : _flow_model(phi), _initial_state(x0) {
        ARIADNE_PRECONDITION_MSG(phi.argument_size() == phi.result_size() + 1u,
                                 "The multiflow model requires one time argument after the state coordinates");
        ARIADNE_PRECONDITION_MSG(x0.size() == phi.result_size(),
                                 "The initial-state dimension must match the multiflow result dimension");
    }
    //! \brief Exact time domain, provided the fixed initial-state enclosure is admissible.
    //! \details Use the same native precision and containment predicate as checked
    //! patch evaluation. Absence does not change construction or evaluation semantics.
    std::optional<IntervalDomainType> _bounded_domain() const override {
        const auto physical_box = this->_flow_model.domain();
        const SizeType time_index = this->_initial_state.size();
        const Vector<Bounds<F>> native_state(this->_initial_state, this->_flow_model.precision());
        if (!definitely(contains(remove(physical_box, time_index), native_state))) {
            return std::nullopt;
        }
        return physical_box[time_index];
    }
    /** @brief Apply the callable to the supplied arguments. */
    CompactSet<P, RES> operator()(const Scalar<Number<P>>& t) const { return this->_flow_model(join(this->_initial_state, t)); }
    /** @brief Write the value to the output stream. */
    friend OutputStream& operator<<(OutputStream& os, const ValidatedIntervalTaylorCurriedTrajectorySet<F>& trs) {
        return os << "TrajectorySet(" << trs._flow_model << ", " << trs._initial_state << ")";
    }

  private:
    /** @brief Evaluate with the supplied arguments. */
    virtual CompactSet<P, RES> _call(const Scalar<Number<P>>& t) const override {
        return this->operator()(t);
    }
    /** @brief Write the value to the output stream. */
    virtual OutputStream& _write(OutputStream& os) const override { return os << *this; }
};

/** @brief Interval Taylor representation of a set-valued flow.
 *  Expects n state arguments, one time argument, and n output components.
 *  Constructing this wrapper does not certify that the model encloses
 *  solutions of any differential inclusion; integration must establish that.
 */
template<class F>
class ValidatedIntervalTaylorMultiflow
    : public ValidatedCompactMultiflow::Interface {
    using P = ValidatedTag;
    using M = ValidatedIntervalTaylorModel<F>;
    using RES = Real;
    typedef ValidatedVectorIntervalTaylorFunctionModel<F> FlowModelType;
    typedef ValidatedIntervalTaylorCurriedTrajectorySet<F> TrajectorySetType;
    typedef ValidatedVectorIntervalTaylorFunctionModel<F> ReachMapType;
    FlowModelType _flow_model;

  public:
    /** @brief Construct a \c ValidatedIntervalTaylorMultiflow from f. */
    ValidatedIntervalTaylorMultiflow(const VectorScaledFunctionPatch<M>& f) : _flow_model(f) {
        ARIADNE_PRECONDITION_MSG(f.argument_size() == f.result_size() + 1u,
                                 "A multiflow needs n initial-state arguments and one time argument for n results");
    }
    //! \brief Exact initial-state domain, with the time coordinate removed.
    std::optional<BoxDomainType> _bounded_domain() const override {
        return remove(this->_flow_model.domain(), this->_flow_model.result_size());
    }
    /** @brief Apply the callable to the supplied arguments. */
    TrajectorySetType operator()(const Vector<Number<P>>& x0) const {
        return TrajectorySetType(this->_flow_model, x0);
    }
    /** @brief Fix an argument group and return a function of the remaining arguments. */
    ReachMapType curry() const {
        return ReachMapType(this->_flow_model);
    }
    /** @brief Write the value to the output stream. */
    friend OutputStream& operator<<(OutputStream& os, const ValidatedIntervalTaylorMultiflow<F>& phi) { return phi._write(os); }

  private:

  public:
    /** @brief Evaluate with the supplied arguments. */
    virtual CompactSet<P, RealVector(Real)> _call(const Vector<Number<P>>& x0) const override {
        return CompactSet<P, RealVector(Real)>(std::make_shared<TrajectorySetType>(this->_flow_model, x0));
    }
    /** @brief Fix an argument group and return a function of the remaining arguments. */
    virtual Function<P, CompactSet<P, RealVector>(RealVector)> _curry() const override {
        return Function<P, CompactSet<P, RealVector>(RealVector)>(std::make_shared<ReachMapType>(this->curry()));
    }
    /** @brief Write the value to the output stream. */
    virtual OutputStream& _write(OutputStream& os) const override { return os << "Multiflow(" << this->_flow_model << ")"; }
};

} // namespace Ariadne

#endif

