/***************************************************************************
 *            function/scaled_function_patch.tpl.hpp
 *
 *  Copyright  2008-20  Pieter Collins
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

/** @file function/scaled_function_patch.tpl.hpp
 *  @brief Template operations for scaled function patches.
 */

#ifndef FUNCTION_PATCH_TCC
#define FUNCTION_PATCH_TCC

#include <iomanip>
#include <iostream>

#include "algebra/differential.hpp"
#include "algebra/evaluate.hpp"
#include "algebra/matrix.hpp"
#include "algebra/multi_index.hpp"
#include "algebra/polynomial.hpp"
#include "algebra/sweeper.hpp"
#include "algebra/vector.hpp"
#include "function/function.hpp"
#include "function/function_mixin.hpp"
#include "function/functional.hpp"
#include "function/scaled_function_patch.hpp"
#include "function/scaling.hpp"
#include "numeric/numeric.hpp"
#include "utility/exceptions.hpp"
#include "utility/macros.hpp"

#define VOLATILE ;

namespace Ariadne {

namespace ScaledFunctionPatchDetail {

/** @brief Convert all box coordinates to the requested interval representation. */
template<class PR>
auto convert_box(const BoxDomainType& bx, PR pr) {
    if constexpr (Same<PR, DoublePrecision>) {
        return bx;
    } else {
        static_assert(Same<PR, MultiplePrecision>);
        Box<Interval<FloatMP>> r(bx.dimension(), Interval<FloatMP>(FloatMP(pr), FloatMP(pr)));
        for (SizeType i = 0; i != r.dimension(); ++i) {
            r[i] = convert_interval(bx[i], pr);
        }
        return r;
    }
}

//! \brief Construct native component models from explicitly typed expansions.
//! \details The model constructor interprets the indices in its own basis.
//! Use the physical domain and properties for the zero prototype, including
//! empty output, and do not infer a basis or precision from an untyped array.
template<class M, class C, class ErrorAt>
Vector<M> adopt_expansions(const BoxDomainType& domain,
                           const Vector<Expansion<MultiIndex, C>>& expansions,
                           const typename M::PropertiesType& properties,
                           const ErrorAt& error_at) {
    Vector<M> result(expansions.size(), M(domain.size(), properties));
    for (SizeType i = 0u; i != expansions.size(); ++i) {
        ARIADNE_PRECONDITION(domain.size() == expansions[i].argument_size());
        result.set(i, M(expansions[i], error_at(i), properties));
    }
    return result;
}

//! \brief Export a monomial enclosure in physical coordinates.
//! \details The normalized monomial path is used only for explicit export.
//! Taylor already stores monomials; other bases provide an outward conversion
//! of the polynomial part. The common affine substitution is performed once,
//! and the separate uniform remainder is included only after substitution.
template<class M>
MultivariatePolynomial<typename M::NumericType> physical_polynomial(const M& model, const BoxDomainType& domain) {
    using PhysicalExportNumericType = typename M::NumericType;
    using PolynomialType = MultivariatePolynomial<PhysicalExportNumericType>;
    ARIADNE_PRECONDITION(model.argument_size() == domain.dimension());
    const PhysicalExportNumericType zero(0u, model.precision());
    const auto coordinates = PolynomialType::coordinates(model.argument_size(), zero);
    const auto normalized = unscale(coordinates, domain);
    const auto polynomial = [&]() -> PolynomialType {
        if constexpr (requires { model.monomial_expansion_enclosure(); }) {
            return horner_evaluate(model.monomial_expansion_enclosure(), normalized);
        } else {
            return horner_evaluate(model.expansion(), normalized);
        }
    }();
    return polynomial + PhysicalExportNumericType(-model.error(), +model.error());
}

} // namespace ScaledFunctionPatchDetail

/** @brief Test containment of the supplied value. */
inline decltype(auto) contains(const IntervalDomainType& bx, const Scalar<FloatMPBounds>& x) { return contains(convert_interval(bx, x.precision()), x); }
/** @brief Test containment of the supplied value. */
inline decltype(auto) contains(const IntervalDomainType& bx, const Scalar<FloatMPApproximation>& x) { return contains(convert_interval(bx, x.precision()), x); }
/** @brief Test containment of the supplied value. */
template<class F>
inline decltype(auto) contains(const IntervalDomainType& bx, const UpperInterval<F>& x) {
    return subset(x, convert_interval(bx, x.upper_bound().precision()));
}
/** @brief Test containment of the supplied value. */
inline decltype(auto) contains(const BoxDomainType& bx, const Vector<FloatMPBounds>& x) { return contains(ScaledFunctionPatchDetail::convert_box(bx, x.zero_element().precision()), x); }
/** @brief Test containment of the supplied value. */
inline decltype(auto) contains(const BoxDomainType& bx, const Vector<FloatMPApproximation>& x) { return contains(ScaledFunctionPatchDetail::convert_box(bx, x.zero_element().precision()), x); }
/** @brief Test containment of the supplied value. */
template<class F>
inline decltype(auto) contains(const BoxDomainType& bx, const Vector<UpperInterval<F>>& x) {
    return subset(Box<UpperInterval<F>>(x), ScaledFunctionPatchDetail::convert_box(bx, x.zero_element().upper_bound().precision()));
}

/** @brief Set the scaling. */
template<class M>
Void _set_scaling(ScaledFunctionPatch<M>& x, const IntervalDomainType& ivl, SizeType j) {
    // A scaling of [-1,+1] into [a,b] has the form s->rx+c where c is centre and r radius of ivl
    const FloatDP& l = ivl.lower_bound();
    const FloatDP& u = ivl.upper_bound();
    FloatDPBall c{hlf(l + u)};
    FloatDPBall r{hlf(u - l)};
    FloatDPError e = c.error() + r.error();
    MultiIndex a(x.argument_size());
    x.expansion().append(a, c.value());
    ++a[j];
    x.expansion().append(a, r.value());
    x.set_error(e);
}

/** @brief Write the value to the output stream. */
inline OutputStream& operator<<(OutputStream& os, const Representation<FloatDP>& flt_repr) {
    const FloatDP& flt = *flt_repr.pointer;
    std::streamsize precision = os.precision();
    std::ios_base::fmtflags flags = os.flags();
    os.precision(17);
    os.setf(std::ios_base::showpoint);
    os << "FloatDP(" << flt << ")";
    os.precision(precision);
    os.flags(flags);
    return os;
}

/** @brief Write the value to the output stream. */
inline OutputStream& operator<<(OutputStream& os, const Representation<FloatMP>& flt_repr) {
    return os << *flt_repr.pointer;
}

/** @brief Write the value to the output stream. */
template<class PR>
inline OutputStream& operator<<(OutputStream& os, const Representation<PositiveFloatUpperBound<PR>>& flt_repr) {
    return os << reinterpret_cast<const Representation<RawFloat<PR>>&>(flt_repr);
}

/** @brief Write the value to the output stream. */
template<class PR>
inline OutputStream& operator<<(OutputStream& os, const Representation<FloatError<PR>>& flt_repr) {
    return os << reinterpret_cast<const Representation<RawFloat<PR>>&>(flt_repr);
}

/** @brief Write the value to the output stream. */
template<class PR>
inline OutputStream& operator<<(OutputStream& os, const Representation<IntervalDomainType>& ivl_repr) {
    const IntervalDomainType& ivl = *ivl_repr.pointer;
    std::streamsize precision = os.precision();
    std::ios_base::fmtflags flags = os.flags();
    os.precision(17);
    os.setf(std::ios_base::showpoint);
    os << "IntervalDomainType(" << ivl.lower_bound() << "," << ivl.upper_bound() << ")";
    os.precision(precision);
    os.flags(flags);
    return os;
}

/** @brief Write the value to the output stream. */
template<class PR>
inline OutputStream& operator<<(OutputStream& os, const Representation<Expansion<MultiIndex, RawFloat<PR>>>& exp_repr) {
    const Expansion<MultiIndex, RawFloat<PR>>& exp = *exp_repr.pointer;
    std::streamsize precision = os.precision();
    std::ios_base::fmtflags flags = os.flags();
    os.precision(17);
    os.setf(std::ios_base::showpoint);
    os << "Expansion<MultiIndex,Float<PR>>(" << exp.argument_size() << "," << exp.number_of_nonzeros();
    for (typename Expansion<MultiIndex, RawFloat<PR>>::ConstIterator iter = exp.begin(); iter != exp.end(); ++iter) {
        for (SizeType j = 0; j != iter->index().size(); ++j) {
            os << "," << Nat(iter->index()[j]);
        }
        os << "," << iter->coefficient();
    }
    os << ")";
    os.precision(precision);
    os.flags(flags);
    return os;
}

/** @brief Write the value to the output stream. */
template<class PR>
inline OutputStream& operator<<(OutputStream& os, const Representation<Expansion<MultiIndex, FloatApproximation<PR>>>& exp_repr) {
    return os << reinterpret_cast<const Expansion<MultiIndex, RawFloat<PR>>&>(exp_repr);
}

/** @brief Write the value to the output stream. */
template<class X>
inline OutputStream& operator<<(OutputStream& os, const Representation<Vector<X>>& vec_repr) {
    const Vector<X>& vec = *vec_repr.pointer;
    os << "(";
    for (SizeType i = 0; i != vec.size(); ++i) {
        if (i != 0) {
            os << ",";
        }
        os << representation(vec[i]);
    }
    os << ")";
    return os;
}

/** @brief Write the value to the output stream. */
inline OutputStream& operator<<(OutputStream& os, const Representation<BoxDomainType>& box_repr) {
    const BoxDomainType& vec = *box_repr.pointer;
    os << "(";
    for (SizeType i = 0; i != vec.size(); ++i) {
        if (i != 0) {
            os << ",";
        }
        os << representation(vec[i]);
    }
    os << ")";
    return os;
}

/** @brief Write the value to the output stream. */
template<class F>
inline OutputStream& operator<<(OutputStream& os, const Representation<Sweeper<F>>& swp_repr) {
    const Sweeper<F>& swp = *swp_repr.pointer;
    std::streamsize precision = os.precision();
    std::ios_base::fmtflags flags = os.flags();
    os.precision(17);
    os.setf(std::ios_base::showpoint);
    os << swp;
    os.precision(precision);
    os.flags(flags);
    return os;
}

/** @brief Write the value to the output stream. */
template<class T>
inline OutputStream& operator<<(OutputStream& os, const Representation<List<T>>& lst_repr) {
    const List<T>& lst = *lst_repr.pointer;
    ARIADNE_PRECONDITION(lst.size() != 0);
    os << "(";
    for (SizeType i = 0; i != lst.size(); ++i) {
        if (i != 0) {
            os << ",";
        }
        os << representation(lst[i]);
    }
    os << ")";
    return os;
}

template<class M>
ScaledFunctionPatch<M>::ScaledFunctionPatch(const BoxDomainType& d, PropertiesType prp)
    : _domain(d), _model(d.size(), prp) {
}

template<class M>
ScaledFunctionPatch<M>::ScaledFunctionPatch(const BoxDomainType& d, const Expansion<MultiIndex, ExactDouble>& p, const ExactDouble& e, const Sweeper<RawFloat<PR>>& prp)
    requires ScaledFunctionPatchDetail::CanImportExpansion<M, ExactDouble, ExactDouble>
    : ScaledFunctionPatch(d, M(p, e, prp)) {
}

template<class M>
ScaledFunctionPatch<M>::ScaledFunctionPatch(const BoxDomainType& d, const Expansion<MultiIndex, RawFloat<PR>>& p, const RawFloat<PR>& e, const Sweeper<RawFloat<PR>>& prp)
    requires ScaledFunctionPatchDetail::CanImportExpansion<M, RawFloat<PR>, RawFloat<PR>>
    : ScaledFunctionPatch(d, M(p, e, prp)) {
}

template<class M>
ScaledFunctionPatch<M>::ScaledFunctionPatch(const BoxDomainType& d, const Expansion<MultiIndex, CoefficientType>& p, const ErrorType& e, const Sweeper<RawFloat<PR>>& prp)
    requires ScaledFunctionPatchDetail::CanImportExpansion<M, CoefficientType, ErrorType>
    : ScaledFunctionPatch(d, M(p, e, prp)) {
}

template<class M>
ScaledFunctionPatch<M>::ScaledFunctionPatch(const BoxDomainType& d, const ModelType& m)
    : _domain(d), _model(m) {
    ARIADNE_PRECONDITION(d.size() == m.argument_size());
}

template<class M>
ScaledFunctionPatch<M>::ScaledFunctionPatch(const BoxDomainType& d, const ScalarFunctionType<M>& f, PropertiesType prp)
    : _domain(d), _model(f.argument_size(), prp) {
    if constexpr (AnInterval<typename M::NumericType>) {
        ARIADNE_FAIL_MSG("Cannot convert multivalued IntervalTaylorFunctionModel " << *this << " to a single-valued function.");
    } else {
        ARIADNE_PRECONDITION_MSG(d.size() == f.argument_size(), "d=" << d << " f=" << f);
        Vector<ModelType> x = ModelType::scalings(d, prp);
        this->_model = PolynomialModelEvaluationDetail::evaluate_function(f, x);
        this->_model.simplify();
    }
}

template<class M>
ScaledFunctionPatch<M>::ScaledFunctionPatch(const ScalarFunctionModelType<M>& f)
    : ScaledFunctionPatch(dynamic_cast<const ScaledFunctionPatch<M>&>(f.reference())) {
    ARIADNE_PRECONDITION_MSG(dynamic_cast<const ScaledFunctionPatch<M>*>(f.raw_pointer()), " f=" << f);
}

template<class M>
ScaledFunctionPatch<M>& ScaledFunctionPatch<M>::operator=(const ScalarFunctionModelType<M>& f) {
    return (*this) = ScaledFunctionPatch<M>(this->domain(), f, this->properties());
}

template<class M>
ScaledFunctionPatch<M> ScaledFunctionPatch<M>::zero(const BoxDomainType& d, PropertiesType prp) {
    return ScaledFunctionPatch<M>(d, ModelType::zero(d.size(), prp));
}

template<class M>
ScaledFunctionPatch<M> ScaledFunctionPatch<M>::constant(const BoxDomainType& d, const NumericType& c, PropertiesType prp) {
    return ScaledFunctionPatch<M>(d, ModelType::constant(d.size(), c, prp));
}

template<class M>
ScaledFunctionPatch<M> ScaledFunctionPatch<M>::constant(const BoxDomainType& d, const GenericNumericType& c, PropertiesType prp) {
    return ScaledFunctionPatch<M>(d, ModelType::constant(d.size(), c, prp));
}

template<class M>
ScaledFunctionPatch<M> ScaledFunctionPatch<M>::unit_ball(const BoxDomainType& d, PropertiesType prp) {
    return ScaledFunctionPatch<M>(d, ModelType::unit_ball(d.size(), prp));
}

template<class M>
ScaledFunctionPatch<M> ScaledFunctionPatch<M>::coordinate(const BoxDomainType& d, SizeType j, PropertiesType prp) {
    ARIADNE_PRECONDITION(j < d.size());
    return ScaledFunctionPatch<M>(d, ModelType::scaling(d.size(), j, d[j], prp));
}

template<class M>
ScaledFunctionPatch<M> ScaledFunctionPatch<M>::projection(const BoxDomainType& d, SizeType j, PropertiesType prp) {
    return ScaledFunctionPatch<M>::coordinate(d, j, prp);
}

template<class M>
VectorScaledFunctionPatch<M> ScaledFunctionPatch<M>::projection(const BoxDomainType& d, Range js, PropertiesType prp) {
    VectorScaledFunctionPatch<M> x(js.size(), d, prp);
    for (SizeType i = 0; i != x.size(); ++i) {
        x[i] = ScaledFunctionPatch<M>::coordinate(d, js.start() + i, prp);
    }
    return x;
}

template<class M>
VectorScaledFunctionPatch<M> ScaledFunctionPatch<M>::identity(const BoxDomainType& d, PropertiesType prp) {
    return VectorScaledFunctionPatch<M>(d, ModelType::scalings(d, prp));
}

template<class M>
ScaledFunctionPatch<M> ScaledFunctionPatch<M>::create_zero() const {
    return ScaledFunctionPatch<M>(this->domain(), this->properties());
}

template<class M>
ScaledFunctionPatch<M> ScaledFunctionPatch<M>::create_constant(const NumericType& c) const {
    return ScaledFunctionPatch<M>::constant(this->domain(), c, this->properties());
}

template<class M>
ScaledFunctionPatch<M> ScaledFunctionPatch<M>::create_constant(const GenericNumericType& c) const {
    return this->create_constant(NumericType(c, this->precision()));
}

template<class M>
ScaledFunctionPatchFactory<M>* ScaledFunctionPatch<M>::_factory() const {
    return new ScaledFunctionPatchFactory<M>(this->_model.properties());
}

template<class M>
Void VectorScaledFunctionPatch<M>::adjoin(const ScaledFunctionPatch<M>& sf) {
    ARIADNE_PRECONDITION_MSG(sf.domain() == this->domain(), "sf=" << sf);
    this->_models = join(this->_models, sf.model());
}

template<class M>
Void ScaledFunctionPatch<M>::restrict(const BoxDomainType& dom) {
    (*this) = restriction(*this, dom);
}

/** @brief Test equality of the operands. */
inline Bool operator==(FloatDPBounds x1, Int n2) { return x1.upper_raw() == FloatDP(n2, dp) && x1.lower_raw() == FloatDP(n2, dp); }
/** @brief Test equality of the operands. */
inline Bool operator==(FloatDPApproximation x1, Int n2) { return x1.raw() == FloatDP(n2, dp); }

/** @brief Test inequality of the operands. */
inline Bool operator!=(FloatDPBounds x1, Int n2) { return x1.upper_raw() != FloatDP(n2, dp) || x1.lower_raw() != FloatDP(n2, dp); }
/** @brief Test inequality of the operands. */
inline Bool operator!=(FloatDPApproximation x1, Int n2) { return x1.raw() != FloatDP(n2, dp); }

/** @brief Test whether the first operand is greater than the second. */
inline Bool operator>(FloatDPBounds x1, Int n2) { return x1.lower_raw() > FloatDP(n2, dp); }
/** @brief Test whether the first operand is greater than the second. */
inline Bool operator>(FloatDPApproximation x1, Int n2) { return x1.raw() > FloatDP(n2, dp); }

template<class M>
auto ScaledFunctionPatch<M>::polynomial() const -> MultivariatePolynomial<NumericType> {
    return ScaledFunctionPatchDetail::physical_polynomial(this->model(), this->domain());
}

template<class M>
ScalarFunctionType<M> ScaledFunctionPatch<M>::function() const {
    if constexpr (AnInterval<NumericType>) {
        ARIADNE_FAIL_MSG("IntervalTaylorModel object " << *this << " cannot be converted to a function.");
        abort();
    } else {
        return ScalarFunctionType<M>(new ScaledFunctionPatch<M>(*this));
    }
}

template<class M>
ScalarFunctionType<M> ScaledFunctionPatch<M>::generic() const {
    return this->function();
}

/*
template<class M> Bool ScaledFunctionPatch<M>::operator==(const ScaledFunctionPatch<M>& tv) const
{
    ARIADNE_DEPRECATED("operator==(ScaledFunctionPatch<M>,ScaledFunctionPatch<M>)","Use same(...) instead.");
    return same(*this,tv);
}
*/

template<class M>
auto ScaledFunctionPatch<M>::operator()(const Vector<FloatApproximation<PR>>& x) const
    -> ArithmeticType<CoefficientType, FloatApproximation<PR>> {
    const ScaledFunctionPatch<M>& f = *this;
    if (!decide(contains(f.domain(), x))) {
        ScaledFunctionPatchDetail::throw_domain_error("evaluate", f, x);
    }
    return ScaledFunctionPatchDetail::evaluate_physical_unchecked(f.model(), f.domain(), x);
}

template<class M>
auto ScaledFunctionPatch<M>::operator()(const Vector<FloatBounds<PR>>& x) const
    -> ScaledFunctionPatchDetail::EvaluationResult<M, FloatBounds<PR>> {
    const ScaledFunctionPatch<M>& f = *this;
    if constexpr (Same<NumericType, ValidatedNumericType> || AnInterval<NumericType>) {
        return evaluate(f, x);
    } else {
        if (!definitely(contains(f.domain(), x))) {
            ScaledFunctionPatchDetail::throw_domain_error("evaluate", f, x);
        }
        return unchecked_evaluate(f, x);
    }
}

template<class M>
auto ScaledFunctionPatch<M>::operator()(const Vector<Float<PR>>& x) const -> ScaledFunctionPatchDetail::EvaluationResult<M, FloatBounds<PR>> {
    return evaluate(*this, Vector<FloatBounds<PR>>(x));
}

template<class M>
auto ScaledFunctionPatch<M>::operator()(const Vector<ValidatedNumber>& y) const -> ValidatedNumber {
    if constexpr (AnInterval<NumericType>) {
        ARIADNE_FAIL_MSG("Cannot evaluate an IntervalTaylorModel on a generic Number");
    } else {
        return this->operator()(Vector<FloatBounds<PR>>(y, this->precision()));
    }
}

template<class M>
ScaledFunctionPatch<M> VectorScaledFunctionPatch<M>::_unchecked_compose_scaled_patches(const ScaledFunctionPatch<M>& g, const VectorScaledFunctionPatch<M>& f) {
    return ScaledFunctionPatch<M>(f.domain(), ScaledFunctionPatchDetail::compose_physical_models(g.model(), g.domain(), f.models()));
}

template<class M>
VectorScaledFunctionPatch<M> VectorScaledFunctionPatch<M>::_unchecked_compose_scaled_patches(const VectorScaledFunctionPatch<M>& g, const VectorScaledFunctionPatch<M>& f) {
    return VectorScaledFunctionPatch<M>(f.domain(), ScaledFunctionPatchDetail::compose_physical_models(g.models(), g.domain(), f.models()));
}

/*
template<class M, class V> decltype(auto) model_gradient(const M& f, const V& s) {
    return gradient(f,s); }

template<class M> auto ScaledFunctionPatch<M>::gradient(const Vector<NumericType>& x) const -> Covector<NumericType>
{
    Vector<NumericType> s=unscale(x,this->_domain);
    Covector<NumericType> g=model_gradient(this->_model,s);
//    Covector<NumericType> g=this->_model.gradient(s);
    for(SizeType j=0; j!=g.size(); ++j) {
        NumericType rad=convert_interval(this->_domain[j],this->model().precision()).radius();
        g[j]/=rad;
    }
    return g;
}
*/

/** @brief Write the polynomial using the supplied argument names. */
template<class M>
OutputStream& write_polynomial(OutputStream& os, const ScaledFunctionPatch<M>& fp) {
    typedef typename ScaledFunctionPatch<M>::CoefficientType CoefficientType;
    typedef typename ScaledFunctionPatch<M>::PrecisionType PR;

    os << "{";
    if constexpr (requires { fp.model().monomial_expansion_enclosure(); }) {
        // Diagnostic output need not construct a monomial enclosure. Label
        // the normalized native representation and print its remainder once.
        os << "normalized=" << fp.model();
    } else {
        // Preserve the existing Taylor diagnostic format.
        if constexpr (AnInterval<CoefficientType>) {
            os << fp.polynomial();
        } else {
            os << MultivariatePolynomial<FloatApproximation<PR>>(fp.polynomial());
        }

        if (fp.error().raw() > 0.0_x) {
            os << "+/-" << fp.error();
        }
    }

    os << "}";
    return os;
}

template<class M>
OutputStream& ScaledFunctionPatch<M>::_write(OutputStream& os) const {
    os << "ScaledFunctionPatch( dom=" << this->domain() << ", rng=" << this->range() << ", f=";
    write_polynomial(os, *this);
    return os << " )";
}

template<class M>
OutputStream& ScaledFunctionPatch<M>::repr(OutputStream& os) const {
    return os << "ScaledFunctionPatch<M>(" << representation(this->domain()) << ", " << representation(this->model()) << ")";
}

/*
static double TAYLOR_FUNCTION_WRITING_ACCURACY = 1e-8;

template<class M> OutputStream& operator<<(OutputStream& os, const Representation<ScaledFunctionPatch<M>>& frepr)
{
    ScaledFunctionPatch<M> const& function=*frepr.pointer;
    ScaledFunctionPatch<M> truncated_function=function;
    truncated_function.set_error(0.0);
    truncated_function.simplify(ThresholdSweeper(TAYLOR_FUNCTION_WRITING_ACCURACY));

    os << midpoint(truncated_function.polynomial());
        if(truncated_function.error()>0.0) { os << "+/-" << truncated_function.error(); }
    if(function.error()>0.0) { os << "+/-" << function.error(); }
    // TODO: Use Unicode +/- literal when this becomes avaialable in C++0x
    return os;
}
*/
/*
template<class M> OutputStream& operator<<(OutputStream& os, const ModelRepresentation<ScaledFunctionPatch<M>>& frepr)
{
    ScaledFunctionPatch<M> const& f=*frepr.pointer;
    FloatDP truncatation_error = 0.0;
    os << "<"<<f.domain()<<"\n";
    for(ModelType::ConstIterator iter=f.begin(); iter!=f.end(); ++iter) {
        if(abs(iter->coefficient())>frepr.threshold) { truncatation_error+=abs(iter->coefficient()); }
        else { os << iter->index() << ":" << iter->coefficient() << ","; }
    }
    os << "+/-" << truncatation_error << "+/-" << f.error();
    return os;
}
*/

/** @brief Write the value to the output stream. */
template<class M>
OutputStream& operator<<(OutputStream& os, const ModelRepresentation<ScaledFunctionPatch<M>>& frepr) {
    typedef typename M::PropertiesType Prp;
    const ScaledFunctionPatch<M>& f = *frepr.pointer;
    ScaledFunctionPatch<M> tf = f;
    tf.clobber();
    tf.simplify(Prp(frepr.precision(), frepr.threshold));
    os << "(" << tf.model() << "+/-" << f.error();
    return os;
}

/** @brief Write the value to the output stream. */
template<class M>
OutputStream& operator<<(OutputStream& os, const PolynomialRepresentation<ScaledFunctionPatch<M>>& frepr) {
    typedef typename M::RawFloatType F;
    typedef typename F::PrecisionType PR;
    const ScaledFunctionPatch<M>& function = *frepr.pointer;
    ScaledFunctionPatch<M> truncated_function = function;
    truncated_function.clobber();
    truncated_function.simplify(ThresholdSweeper<F>(frepr.precision(), frepr.threshold));
    FloatError<PR> truncatation_error = truncated_function.error();
    truncated_function.clobber();
    MultivariatePolynomial<FloatBounds<PR>> validated_polynomial_function = polynomial(truncated_function);
    MultivariatePolynomial<Float<PR>> polynomial_function = midpoint(validated_polynomial_function);
    if (frepr.names.empty()) {
        os << polynomial_function;
    } else {
        os << named_argument_repr(polynomial_function, frepr.names);
    }
    os << "+/-" << truncatation_error << "+/-" << function.error();
    return os;
}

template<class M>
VectorScaledFunctionPatch<M>::VectorScaledFunctionPatch(SizeType m, const BoxDomainType& d, PropertiesType prp)
    : _domain(d), _models(m, ModelType(d.size(), prp)) {
}

template<class M>
VectorScaledFunctionPatch<M>::VectorScaledFunctionPatch(SizeType k, const ScaledFunctionPatch<M>& f)
    : _domain(f.domain()), _models(k, f.model()) {
}

template<class M>
VectorScaledFunctionPatch<M>::VectorScaledFunctionPatch(const VectorFunctionModelType<M>& f)
    : _domain(), _models() {
    ARIADNE_PRECONDITION(dynamic_cast<const VectorScaledFunctionPatch<M>*>(&f.reference()));
    *this = dynamic_cast<const VectorScaledFunctionPatch<M>&>(f.reference());
}

template<class M>
VectorScaledFunctionPatch<M>& VectorScaledFunctionPatch<M>::operator=(const VectorFunctionModelType<M>& f) {
    ARIADNE_PRECONDITION(dynamic_cast<const VectorScaledFunctionPatch<M>*>(&f.reference()));
    *this = dynamic_cast<const VectorScaledFunctionPatch<M>&>(f.reference());
    return *this;
}

template<class M>
VectorScaledFunctionPatch<M>::VectorScaledFunctionPatch(const BoxDomainType& d,
                                                        const Vector<ModelType>& f)
    : _domain(d), _models(f) {
    for (SizeType i = 0; i != f.size(); ++i) {
        ARIADNE_PRECONDITION_MSG(d.size() == f[i].argument_size(), "d=" << d << ", f=" << f << ", i=" << i << ", f[i]=" << f[i] << ", f[i].argument_size()=" << f[i].argument_size());
    }
}

template<class M>
VectorScaledFunctionPatch<M>::VectorScaledFunctionPatch(const BoxDomainType& d,
                                                        const Vector<Expansion<MultiIndex, CoefficientType>>& f,
                                                        const Vector<ErrorType>& e,
                                                        PropertiesType prp)
    requires ScaledFunctionPatchDetail::CanImportExpansion<M, CoefficientType, ErrorType>
    : _domain(d), _models([&]() {
          ARIADNE_PRECONDITION(f.size() == e.size());
          return ScaledFunctionPatchDetail::adopt_expansions<M>(d, f, prp, [&](SizeType i) { return e[i]; });
      }()) {
}

template<class M>
VectorScaledFunctionPatch<M>::VectorScaledFunctionPatch(const BoxDomainType& d,
                                                        const Vector<Expansion<MultiIndex, CoefficientType>>& f,
                                                        PropertiesType prp)
    requires ScaledFunctionPatchDetail::CanImportExpansion<M, CoefficientType, ErrorType>
    : VectorScaledFunctionPatch<M>(d, f, Vector<ErrorType>(f.size(), prp.precision()), prp) {
}

template<class M>
VectorScaledFunctionPatch<M>::VectorScaledFunctionPatch(const BoxDomainType& d,
                                                        const Vector<Expansion<MultiIndex, RawFloat<PR>>>& f,
                                                        const Vector<RawFloat<PR>>& e,
                                                        PropertiesType prp)
    requires ScaledFunctionPatchDetail::CanImportExpansion<M, RawFloat<PR>, RawFloat<PR>>
    : _domain(d), _models([&]() {
          ARIADNE_PRECONDITION(f.size() == e.size());
          return ScaledFunctionPatchDetail::adopt_expansions<M>(d, f, prp, [&](SizeType i) { return e[i]; });
      }()) {
}

/** @brief Return the common scaling or representation of the operands. */
template<class C, class F>
decltype(auto) common(const C& c, const F& f) {
    ARIADNE_PRECONDITION(c.size() > 0);
    auto r = f(c[0]);
    for (SizeType i = 1; i != c.size(); ++i) {
        ARIADNE_PRECONDITION(f(c[i]) == r);
    }
    return r;
}

template<class M>
VectorScaledFunctionPatch<M>::VectorScaledFunctionPatch(const BoxDomainType& d,
                                                        const Vector<Expansion<MultiIndex, ExactDouble>>& f,
                                                        PropertiesType prp)
    requires ScaledFunctionPatchDetail::CanImportExpansion<M, ExactDouble, ExactDouble>
    : _domain(d), _models(ScaledFunctionPatchDetail::adopt_expansions<M>(d, f, prp, [](SizeType) { return 0.0_x; })) {
}

template<class M>
VectorScaledFunctionPatch<M>::VectorScaledFunctionPatch(const BoxDomainType& d,
                                                        const VectorFunctionType<M>& f,
                                                        const PropertiesType& prp)
    : _domain(d), _models() {
    // ARIADNE_PRECONDITION_MSG(f.result_size()>0, "d="<<d<<", f="<<f<<", prp="<<prp);
    ARIADNE_PRECONDITION(d.size() == f.argument_size());
    Vector<ModelType> x = ModelType::scalings(d, prp);
    this->_models = PolynomialModelEvaluationDetail::evaluate_function(f, x);
    // scalings supplies exactly the checked argument dimension; evaluation
    // returns one model per component of the source function.
    this->simplify();
}

template<class M>
VectorScaledFunctionPatch<M>::VectorScaledFunctionPatch(const Vector<ScaledFunctionPatch<M>>& v)
    : _domain(v.zero_element().domain()), _models(v.size(), [&v](SizeType i) { return v[i].model(); }) {
    for (SizeType i = 0; i != v.size(); ++i) {
        ARIADNE_PRECONDITION(v[i].domain() == v.zero_element().domain());
    }
}

template<class M>
VectorScaledFunctionPatch<M>::VectorScaledFunctionPatch(const List<ScaledFunctionPatch<M>>& v)
    : _domain(common(v, [](auto sf) { return sf.domain(); })), _models(v.size(), [&v](SizeType i) { return v[i].model(); }) {
}

template<class M>
VectorScaledFunctionPatch<M>::VectorScaledFunctionPatch(InitializerList<ScaledFunctionPatch<M>> lst)
    : VectorScaledFunctionPatch<M>(List<ScaledFunctionPatch<M>>(lst)) {}

template<class M>
ScaledFunctionPatchFactory<M>* VectorScaledFunctionPatch<M>::_factory() const {
    return new ScaledFunctionPatchFactory<M>(this->_models.zero_element().properties());
}

template<class M>
VectorScaledFunctionPatch<M> VectorScaledFunctionPatch<M>::constant(const BoxDomainType& d, const Vector<NumericType>& c, PropertiesType prp) {
    return VectorScaledFunctionPatch<M>(d, ModelType::constants(d.size(), c, prp));
}

template<class M>
VectorScaledFunctionPatch<M> VectorScaledFunctionPatch<M>::projection(const BoxDomainType& d, Range js, PropertiesType prp) {
    return ScaledFunctionPatch<M>::projection(d, js, prp);
}

template<class M>
VectorScaledFunctionPatch<M> VectorScaledFunctionPatch<M>::identity(const BoxDomainType& d, PropertiesType prp) {
    return VectorScaledFunctionPatch<M>(d, ModelType::scalings(d, prp));
}

template<class M>
auto VectorScaledFunctionPatch<M>::polynomials() const -> Vector<MultivariatePolynomial<NumericType>> {
    Vector<MultivariatePolynomial<NumericType>> p(this->result_size(), MultivariatePolynomial<NumericType>(this->argument_size(), this->precision()));
    for (SizeType i = 0; i != this->result_size(); ++i) {
        p[i] = ScaledFunctionPatchDetail::physical_polynomial(this->model(i), this->domain());
    }
    return p;
}

template<class M>
auto VectorScaledFunctionPatch<M>::expansions() const -> const Vector<Expansion<MultiIndex, CoefficientType>>
    requires ScaledFunctionPatchDetail::HasReadableExpansion<M>
{
    Vector<Expansion<MultiIndex, CoefficientType>> e(this->result_size(), Expansion<MultiIndex, CoefficientType>(this->argument_size(), this->precision()));
    for (SizeType i = 0; i != this->result_size(); ++i) {
        e[i] = this->models()[i].expansion();
    }
    return e;
}

template<class M>
auto VectorScaledFunctionPatch<M>::values() const -> const Vector<ValueType> {
    return elementwise([&](auto x) { return x.value(); }, this->models());
}

template<class M>
auto VectorScaledFunctionPatch<M>::errors() const -> const Vector<ErrorType> {
    return Vector<FloatError<PR>>(this->result_size(), [&](SizeType i) { return this->models()[i].error(); }, this->zero_element().error().precision());
}

template<class M>
auto VectorScaledFunctionPatch<M>::error() const -> const ErrorType {
    FloatError<PR> e(0u, this->precision());
    for (SizeType i = 0; i != this->result_size(); ++i) {
        e = max(e, this->models()[i].error());
    }
    return e;
}

template<class M>
VectorFunctionType<M> VectorScaledFunctionPatch<M>::function() const {
    if constexpr (AnInterval<NumericType>) {
        ARIADNE_FAIL_MSG("Cannot convert multivalued IntervalTaylorFunctionModel " << *this << " to a single-valued function.");
    } else {
        return VectorFunctionType<M>(new VectorScaledFunctionPatch<M>(*this));
    }
}

template<class M>
VectorFunctionType<M> VectorScaledFunctionPatch<M>::generic() const {
    return this->function();
}

template<class M>
auto VectorScaledFunctionPatch<M>::properties() const -> PropertiesType {
    return this->_models.zero_element().properties();
}

template<class M>
auto VectorScaledFunctionPatch<M>::precision() const -> PrecisionType {
    return this->_models.zero_element().precision();
}

template<class M>
Void VectorScaledFunctionPatch<M>::set_properties(PropertiesType prp) {
    // Update the UniformArray characteristics as well as the actual models.
    auto zero = this->_models.zero_element();
    zero.set_properties(prp);
    Vector<ModelType> updated(this->result_size(), zero);
    for (SizeType i = 0; i != this->result_size(); ++i) {
        auto model = this->_models.get(i);
        model.set_properties(prp);
        updated.set(i, model);
    }
    this->_models = std::move(updated);
}

template<class M>
const BoxDomainType VectorScaledFunctionPatch<M>::domain() const {
    return this->_domain;
}

template<class M>
const BoxDomainType VectorScaledFunctionPatch<M>::codomain() const {
    BoxDomainType result(this->result_size());
    for (SizeType i = 0; i != result.size(); ++i) {
        result[i] = this->_models[i].codomain();
    }
    return result;
}

template<class M>
const typename VectorScaledFunctionPatch<M>::RangeType VectorScaledFunctionPatch<M>::range() const {
    RangeType result(this->result_size(), this->_models.zero_element().range());
    for (SizeType i = 0; i != result.size(); ++i) {
        result[i] = this->_models[i].range();
    }
    return result;
}

template<class M>
const Vector<typename VectorScaledFunctionPatch<M>::CoefficientType> VectorScaledFunctionPatch<M>::centre() const {
    Vector<CoefficientType> result(this->result_size(), this->precision());
    for (SizeType i = 0; i != result.size(); ++i) {
        result[i] = this->_models[i].value();
    }
    return result;
}

template<class M>
const Vector<typename VectorScaledFunctionPatch<M>::ModelType>& VectorScaledFunctionPatch<M>::models() const {
    return this->_models;
}

template<class M>
Vector<typename VectorScaledFunctionPatch<M>::ModelType>& VectorScaledFunctionPatch<M>::models() {
    return this->_models;
}

template<class M>
const typename VectorScaledFunctionPatch<M>::ModelType& VectorScaledFunctionPatch<M>::model(SizeType i) const {
    return this->_models[i];
}

template<class M>
typename VectorScaledFunctionPatch<M>::ModelType& VectorScaledFunctionPatch<M>::model(SizeType i) {
    return this->_models[i];
}

template<class M>
SizeType VectorScaledFunctionPatch<M>::argument_size() const {
    return this->_domain.size();
}

template<class M>
SizeType VectorScaledFunctionPatch<M>::result_size() const {
    return this->_models.size();
}

template<class M>
SizeType VectorScaledFunctionPatch<M>::size() const {
    return this->_models.size();
}

template<class M>
ScaledFunctionPatch<M> VectorScaledFunctionPatch<M>::zero_element() const {
    return ScaledFunctionPatch<M>(this->_domain, this->_models.zero_element());
}

template<class M>
const ScaledFunctionPatch<M> VectorScaledFunctionPatch<M>::operator[](SizeType i) const {
    return this->get(i);
}

template<class M>
VectorScaledFunctionPatchElementReference<M> VectorScaledFunctionPatch<M>::operator[](SizeType i) {
    return VectorScaledFunctionPatchElementReference<M>(*this, i);
}

template<class M>
ScaledFunctionPatch<M> VectorScaledFunctionPatch<M>::get(SizeType i) const {
    return ScaledFunctionPatch<M>(this->_domain, this->_models[i]);
}

template<class M>
Void VectorScaledFunctionPatch<M>::set(SizeType i, const ScaledFunctionPatch<M>& e) {
    ARIADNE_PRECONDITION_MSG(this->size() > i, "Cannot set " << i << "th element of VectorScaledFunctionPatch<M> " << (*this));
    if (this->domain().size() != 0) {
        ARIADNE_PRECONDITION_MSG(e.domain() == this->domain(), "Domain of " << e << " conflicts with existing domain " << this->domain());
    } else {
        this->_domain = e.domain();
    }
    this->_models[i] = e.model();
}

template<class M>
VectorScaledFunctionPatch<M>& VectorScaledFunctionPatch<M>::simplify() {
    for (SizeType i = 0; i != this->size(); ++i) {
        this->_models[i].simplify();
    }
    return *this;
}

template<class M>
VectorScaledFunctionPatch<M>& VectorScaledFunctionPatch<M>::simplify(const PropertiesType& properties) {
    for (SizeType i = 0; i != this->size(); ++i) {
        this->_models[i].simplify(properties);
    }
    return *this;
}

template<class M>
Void VectorScaledFunctionPatch<M>::clobber() {
    for (SizeType i = 0; i != this->size(); ++i) {
        this->_models[i].clobber();
    }
}

/** @brief Apply the callable to the supplied arguments. */
template<class M>
auto VectorScaledFunctionPatch<M>::operator()(const Vector<FloatApproximation<PR>>& x) const
    -> Vector<ArithmeticType<CoefficientType, FloatApproximation<PR>>> {
    const VectorScaledFunctionPatch<M>& f = *this;
    if (!decide(contains(f.domain(), x))) {
        ScaledFunctionPatchDetail::throw_domain_error("evaluate", f, x);
    }
    return ScaledFunctionPatchDetail::evaluate_physical_unchecked(f.models(), f.domain(), x);
}

/** @brief Apply the callable to the supplied arguments. */
template<class M>
auto VectorScaledFunctionPatch<M>::operator()(const Vector<FloatBounds<PR>>& x) const
    -> Vector<ScaledFunctionPatchDetail::EvaluationResult<M, FloatBounds<PR>>> {
    const VectorScaledFunctionPatch<M>& f = *this;
    if constexpr (Same<NumericType, ValidatedNumericType> || AnInterval<NumericType>) {
        return evaluate(f, x);
    } else {
        if (!definitely(contains(f.domain(), x))) {
            ScaledFunctionPatchDetail::throw_domain_error("evaluate", f, x);
        }
        Vector<FloatBounds<PR>> sx = Ariadne::unscale(x, f._domain);
        return Ariadne::evaluate(f._models, sx);
    }
}

template<class M>
auto VectorScaledFunctionPatch<M>::operator()(const Vector<ValidatedNumber>& y) const
    -> Vector<ScaledFunctionPatchDetail::EvaluationResult<M, ValidatedNumber>> {
    if constexpr (AnInterval<NumericType>) {
        ARIADNE_FAIL_MSG("Cannot evaluate an IntervalTaylorModel on a generic Number");
    } else {
        return this->operator()(Vector<FloatBounds<PR>>(y, this->precision()));
    }
}

template<class M>
auto VectorScaledFunctionPatch<M>::jacobian(const Vector<NumericType>& x) const -> Matrix<NumericType> {
    // The legacy gradient kernel differentiates the stored polynomial.
    // No derivative information about the uniform remainder is available.
    Vector<NumericType> y = unscale(x, this->_domain);
    Matrix<NumericType> J(this->size(), x.size(), x.zero_element());
    for (SizeType i = 0; i != J.row_size(); ++i) {
        J[i] = gradient(this->_models[i], y);
    }
    for (SizeType j = 0; j != J.column_size(); ++j) {
        auto r = rad(this->_domain[j]);
        for (SizeType i = 0; i != J.row_size(); ++i) {
            J[i][j] /= r;
        }
    }
    return J;
}

template<class M>
Void VectorScaledFunctionPatch<M>::restrict(const BoxDomainType& x) {
    *this = restriction(*this, x);
}

template<class M>
OutputStream& VectorScaledFunctionPatch<M>::_write(OutputStream& os) const {
    os << "VectorFunctionPatch";
    os << "( result_size=" << this->result_size() << ", dom=" << this->domain() << ", rng=" << this->range() << ", f=";
    os << "[ ";
    for (SizeType i = 0; i != this->result_size(); ++i) {
        if (i != 0) {
            os << ", ";
        }
        write_polynomial(os, (*this)[i]);
    }
    os << " ] )";
    return os;
}

template<class M>
OutputStream& VectorScaledFunctionPatch<M>::repr(OutputStream& os) const {
    if constexpr (ScaledFunctionPatchDetail::HasReadableExpansion<M>) {
        return os << "VectorScaledFunctionPatch<M>("
                  << representation(this->domain()) << ", " << representation(this->expansions()) << ", "
                  << representation(this->errors()) << ", " << representation(this->properties()) << ")";
    } else {
        // Dense models have no sparse expansion to serialize. Retain the
        // existing native-model diagnostic output instead of inventing one.
        return this->_write(os);
    }
}

template<class M>
auto ScaledFunctionPatchFactory<M>::create(const Number<P>& number) const -> CanonicalNumericType<P, PR, PRE> {
    return CanonicalNumericType<P, PR>(number, this->_properties.precision());
}
template<class M>
ScaledFunctionPatch<M> ScaledFunctionPatchFactory<M>::create(const DomainType& domain, const ScalarMultivariateFunctionInterface<P>& function) const {
    return ScaledFunctionPatch<M>(domain, function, this->_properties);
}
template<class M>
VectorScaledFunctionPatch<M> ScaledFunctionPatchFactory<M>::create(const DomainType& domain, const VectorMultivariateFunctionInterface<P>& function) const {
    return VectorScaledFunctionPatch<M>(domain, function, this->_properties);
}
template<class M>
ScaledFunctionPatch<M> ScaledFunctionPatchFactory<M>::create_zero(const DomainType& domain) const {
    return ScaledFunctionPatch<M>(domain, this->_properties);
}
template<class M>
ScaledFunctionPatch<M> ScaledFunctionPatchFactory<M>::create_constant(const DomainType& domain, const GenericNumericType& value) const {
    auto concrete_value = this->create(value);
    return ScaledFunctionPatch<M>::constant(domain, concrete_value, this->_properties);
}
template<class M>
ScaledFunctionPatch<M> ScaledFunctionPatchFactory<M>::create_coordinate(const DomainType& domain, SizeType index) const {
    return ScaledFunctionPatch<M>::coordinate(domain, index, this->_properties);
}
template<class M>
VectorScaledFunctionPatch<M> ScaledFunctionPatchFactory<M>::create_zeros(SizeType rsize, const DomainType& domain) const {
    return VectorScaledFunctionPatch<M>(rsize, domain, this->_properties);
}
template<class M>
VectorScaledFunctionPatch<M> ScaledFunctionPatchFactory<M>::create_constants(const DomainType& domain, const Vector<Number<P>>& values) const {
    Vector<NumericType> concrete_values(values.size(), this->_properties.precision());
    for (SizeType i = 0; i != values.size(); ++i) {
        concrete_values[i] = values[i];
    }
    return VectorScaledFunctionPatch<M>::constant(domain, concrete_values, this->_properties);
}
template<class M>
VectorScaledFunctionPatch<M> ScaledFunctionPatchFactory<M>::create_projection(const DomainType& domain, Range indices) const {
    return VectorScaledFunctionPatch<M>::projection(domain, indices, this->_properties);
}
template<class M>
VectorScaledFunctionPatch<M> ScaledFunctionPatchFactory<M>::create_identity(const DomainType& domain) const {
    return VectorScaledFunctionPatch<M>::identity(domain, this->_properties);
}

} // namespace Ariadne

#endif
