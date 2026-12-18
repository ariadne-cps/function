/***************************************************************************
 *            function/procedure.tpl.hpp
 *
 *  Copyright  2010-20  Pieter Collins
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

/** @file function/procedure.tpl.hpp
 *  @brief Template implementations of function procedures.
 */

#include <iostream>
#include <type_traits>

#include "algebra/evaluate.tpl.hpp"
#include "algebra/expansion.hpp"
#include "algebra/vector.hpp"
#include "function/formula.hpp"
#include "function/formula.tpl.hpp"
#include "geometry/box.hpp"
#include "numeric/operators.hpp"
#include "utility/container.hpp"

// FIXME: Added to prevent compilation error in Clang++-5.0. Should not be necessary.
#include "algebra/algebra.hpp"
#include "function/taylor_model.hpp"

namespace Ariadne {

template<class X>
class UnivariateSecondDifferential;

extern template class Procedure<ApproximateNumber>;
extern template class Procedure<ValidatedNumber>;

template<class Y>
SizeType Procedure<Y>::argument_size() const { return this->_argument_size; }

/** @brief Construct procedure from the supplied arguments. */
template<class P>
Procedure<Number<P>> make_procedure(const ScalarMultivariateFunction<P>& f) {
    typedef Number<P> Y;
    Formula<Y> e = f(Formula<Y>::identity(f.argument_size()));
    return Procedure<Y>(f.argument_size(), e);
}

namespace ProcedureDetail {

/** @brief Convert the stored operation alternative to the requested representation. */
template<class Y>
Void _convert_impl(List<ProcedureInstruction>& p, List<Y>& c, const FormulaNode<Y>& f, Map<const Void*, SizeType>& cache) {
    struct Visitor {
        List<ProcedureInstruction>& p;
        List<Y>& c;
        Map<const Void*, SizeType>& cache;
        Void operator()(const ConstantFormulaNode<Y>& f) {
            c.append(f._val);
            p.append(ProcedureInstruction(Cnst(), c.size() - 1));
        }
        Void operator()(const IndexFormulaNode<Y>& f) {
            p.append(ProcedureInstruction(Var(), f._ind));
        }
        Void operator()(const UnaryFormulaNode<Y>& f) {
            p.append(ProcedureInstruction(f._op, _convert(p, c, f._arg, cache)));
        }
        Void operator()(const BinaryFormulaNode<Y>& f) {
            p.append(ProcedureInstruction(f._op, _convert(p, c, f._arg1, cache), _convert(p, c, f._arg2, cache)));
        }
        Void operator()(const GradedFormulaNode<Y>& f) {
            p.append(ProcedureInstruction(f._op, _convert(p, c, f._arg, cache), f._num));
        }
        Void operator()(const ScalarFormulaNode<Y>& f) {
            const SizeType constant_index = c.size();
            c.append(f._cnst);
            const SizeType argument_index = _convert(p, c, f._arg, cache);
            p.append(ProcedureInstruction(ProcedureInstructionVariant(
                ScalarProcedureInstruction(f._op, constant_index, argument_index))));
        }
    };
    f.accept(Visitor{p, c, cache});
}

} // namespace ProcedureDetail

/** @brief Convert the supplied value to the requested representation. */
template<class Y>
SizeType _convert(List<ProcedureInstruction>& p, List<Y>& c, const Formula<Y>& f, Map<const Void*, SizeType>& cache) {
    if (cache.has_key(f.node_ptr())) {
        return cache[f.node_ptr()];
    }
    ProcedureDetail::_convert_impl(p, c, f.node_ref(), cache);
    const SizeType num = p.size() - 1;
    cache.insert(f.node_ptr(), num);
    return num;
}

/** @brief Write the value to the output stream. */
inline OutputStream& operator<<(OutputStream& os, const ConstantProcedureInstruction& s) { return os << "c[" << s._val << "]"; }
/** @brief Write the value to the output stream. */
inline OutputStream& operator<<(OutputStream& os, const IndexProcedureInstruction& s) { return os << "x[" << s._ind << "]"; }
/** @brief Write the value to the output stream. */
inline OutputStream& operator<<(OutputStream& os, const UnaryProcedureInstruction& s) { return os << s._op << "(v[" << s._arg << "])"; }
/** @brief Write the value to the output stream. */
inline OutputStream& operator<<(OutputStream& os, const BinaryProcedureInstruction& s) { return os << s._op << "(v[" << s._arg1 << "],v[" << s._arg2 << "])"; }
/** @brief Write the value to the output stream. */
inline OutputStream& operator<<(OutputStream& os, const GradedProcedureInstruction& s) { return os << s._op << "(v[" << s._arg << "]," << s._num << ")"; }
/** @brief Write the value to the output stream. */
inline OutputStream& operator<<(OutputStream& os, const ScalarProcedureInstruction& s) { return os << s._op << "(c[" << s._arg1 << "],v[" << s._arg2 << "])"; }

/** @brief Write the value to the output stream. */
inline OutputStream& operator<<(OutputStream& os, const ProcedureInstruction& pri) {
    pri.accept([&os](auto s) { os << s; });
    return os;
}

/** @brief Write the value to the output stream. */
template<class Y>
Void _write(OutputStream& os, const List<ProcedureInstruction>& p, const List<Y>&) {
    for (SizeType i = 0; i != p.size(); ++i) {
        os << "v[" << i << "]=" << p[i] << "; ";
    }
}

// template<class Y, class X> Formula<Y> to_formula(const Expansion<MultiIndex,X>& e) {
//     return horner_evaluate(e,Formula<Y>::identity(e.argument_size()));
// }

template<class Y>
Procedure<Y>::Procedure(SizeType as) : _argument_size(as) {
}

template<class Y>
Procedure<Y>::Procedure(SizeType as, const Formula<Y>& f) : _argument_size(as) {
    Map<const Void*, SizeType> ind;
    _convert(this->_instructions, this->_constants, f, ind);
}

template<class Y>
Procedure<Y>::Procedure(const ScalarMultivariateFunction<P>& f)
    : Procedure<Y>(f.argument_size(), f(Formula<Y>::identity(f.argument_size()))) {
}

template<class Y>
template<ConvertibleTo<Y> X>
Procedure<Y>::Procedure(const Expansion<MultiIndex, X>& e)
    : Procedure(e.argument_size(), horner_evaluate(e, Formula<Y>::identity(e.argument_size()))) {
}

template<class Y>
OutputStream& Procedure<Y>::_write(OutputStream& os) const {
    os << "Procedure( ";
    Ariadne::_write(os, this->_instructions, this->_constants);
    os << "r=v[" << this->_instructions.size() - 1u << "] )";
    return os;
}

/** @brief Add the operand in place. */
template<class Y>
Procedure<Y>& operator+=(Procedure<Y>& f, const Y& c) {
    f._constants.append(c);
    f.new_unary_instruction(OperatorCode::CNST, f._constants.size() - 1);
    f.new_binary_instruction(OperatorCode::ADD, f._instructions.size() - 1, f._instructions.size() - 2);
    return f;
}

template<class Y>
Vector<Procedure<Y>>::Vector(SizeType as, const Vector<Formula<Y>>& f)
    : _argument_size(as), _results(f.size(), 0u) {
    Map<const Void*, SizeType> ind;
    for (SizeType i = 0; i != f.size(); ++i) {
        _convert(this->_instructions, this->_constants, f[i], ind);
    }

    for (SizeType i = 0; i != f.size(); ++i) {
        this->_results[i] = ind[f[i].node_ptr()];
    }
}

template<class Y>
Vector<Procedure<Y>>::Vector(const VectorMultivariateFunction<P>& f)
    : Vector<Procedure<Y>>(f.argument_size(), f(Formula<Y>::identity(f.argument_size()))) {
}

template<class Y>
Vector<Procedure<Y>>::Vector(const Procedure<Y>& f)
    : _argument_size(f.argument_size()), _constants(f._constants), _instructions(f._instructions), _results(1u, f._instructions.size() - 1u) {
}

template<class Y>
OutputStream& Vector<Procedure<Y>>::_write(OutputStream& os) const {
    os << "Procedure( ";
    Ariadne::_write(os, this->_instructions, this->_constants);
    os << "r=v" << this->_results << " )";
    return os;
}

/** @brief Scalar operand representation for algebra operations. */
template<class OP>
struct AlgebraScalar {};

namespace ProcedureDetail {

// Some Graded operations intentionally throw rather than produce a value.
// Keep those cases out of the value-assignment branch: MSVC ARM64 correctly
// diagnoses an assignment following a guaranteed throw as unreachable.
/** @brief Compile-time predicate testing whether a type is graded procedure value. */
template<class X>
struct IsGradedProcedureValue : std::false_type {};
/** @brief Compile-time predicate testing whether a type is graded procedure value. */
template<class A>
struct IsGradedProcedureValue<Graded<A>> : std::true_type {};

/** @brief Propagate values or constraints through the operation. */
template<class X, class OP>
Void propagate(X& r, OP op, const X& x1, const X& x2) {
    if constexpr (IsGradedProcedureValue<X>::value &&
                  (Same<OP, Max> || Same<OP, Min>)) {
        // A Graded max/min is non-analytic. Its implementation always throws,
        // so avoid calling it here (MSVC ARM64 reports C4702).
        static_cast<void>(r);
        static_cast<void>(op);
        static_cast<void>(x1);
        static_cast<void>(x2);
        ARIADNE_THROW(std::runtime_error, "propagate(Graded)",
                      "Cannot apply non-analytic operation to Graded.");
    } else {
        r = op(x1, x2);
    }
}
/** @brief Propagate values or constraints through the operation. */
template<class X, class OP>
Void propagate(X& r, OP op, const X& x) {
    if constexpr (IsGradedProcedureValue<X>::value && Same<OP, Abs>) {
        // Graded abs is non-analytic and always throws. Do not invoke the
        // guaranteed-throw function here (MSVC ARM64 reports C4702).
        static_cast<void>(r);
        static_cast<void>(op);
        static_cast<void>(x);
        ARIADNE_THROW(std::runtime_error, "propagate(Graded)",
                      "Cannot apply non-analytic operation to Graded.");
    } else if constexpr (IsGradedProcedureValue<X>::value &&
                         (Same<OP, Tan> || Same<OP, Asin> ||
                          Same<OP, Acos> || Same<OP, Atan>)) {
        // The matching Graded compute implementations are not implemented.
        ARIADNE_NOT_IMPLEMENTED;
    } else {
        r = op(x);
    }
}
/** @brief Propagate values or constraints through the operation. */
template<class X, class OP, class Y>
    requires(not Same<X, Y>)
Void propagate(X& r, OP op, const Y& y1, const X& x2) {
    if constexpr (IsGradedProcedureValue<X>::value &&
                  (Same<OP, Max> || Same<OP, Min>)) {
        // The non-analytic scalar/Graded operation always fails. Do not
        // instantiate op(y1,x2): not every scalar type admits this overload.
        static_cast<void>(r);
        static_cast<void>(op);
        static_cast<void>(y1);
        static_cast<void>(x2);
        ARIADNE_THROW(std::runtime_error, "propagate(Graded)",
                      "Cannot apply non-analytic operation to Graded.");
    } else if constexpr (IsGradedProcedureValue<X>::value &&
                         (Same<OP, Sub> || Same<OP, Div>)) {
        // Scalar-left subtraction and division are not implemented for Graded.
        // Do not instantiate an assignment around a guaranteed exception.
        ARIADNE_NOT_IMPLEMENTED;
    } else {
        r = op(y1, x2);
    }
}

/** @brief Propagate values or constraints through the operation. */
template<class X>
Void propagate(UnivariateSecondDifferential<X>& r, Asin op, const UnivariateSecondDifferential<X>& x) {
    const X one = nul(x.value()) + 1;
    const X q = one - sqr(x.value());
    const X inv_sqrt_q = rec(sqrt(q));
    const X half_second = hlf(x.value() * inv_sqrt_q / q);
    r = UnivariateSecondDifferential<X>(
        op(x.value()),
        inv_sqrt_q * x.gradient(),
        inv_sqrt_q * x.half_hessian() + half_second * sqr(x.gradient()));
}
/** @brief Propagate values or constraints through the operation. */
template<class X>
Void propagate(UnivariateSecondDifferential<X>& r, Acos op, const UnivariateSecondDifferential<X>& x) {
    const X one = nul(x.value()) + 1;
    const X q = one - sqr(x.value());
    const X inv_sqrt_q = rec(sqrt(q));
    const X first = -inv_sqrt_q;
    const X half_second = -hlf(x.value() * inv_sqrt_q / q);
    r = UnivariateSecondDifferential<X>(
        op(x.value()),
        first * x.gradient(),
        first * x.half_hessian() + half_second * sqr(x.gradient()));
}

/** @brief Propagate values or constraints through the operation. */
template<class X>
Void propagate(X& r, BinaryElementaryOperator eop, const X& x1, const X& x2) {
    eop.accept([&](auto op) { propagate(r, op, x1, x2); });
}
/** @brief Propagate values or constraints through the operation. */
template<class X>
Void propagate(X& r, UnaryElementaryOperator eop, const X& x) {
    eop.accept([&](auto op) { propagate(r, op, x); });
}
/** @brief Propagate values or constraints through the operation. */
template<class X, class N>
Void propagate(X& r, GradedElementaryOperator eop, const X& x, N n) {
    eop.accept([&](auto op) { r = op(x, n); });
}
/** @brief Propagate values or constraints through the operation. */
template<class Y, class X>
    requires(not Same<Y, UnivariateSecondDifferential<X>>)
Void propagate(UnivariateSecondDifferential<X>& r, BinaryElementaryOperator eop, const Y& y1, const UnivariateSecondDifferential<X>& x2) {
    eop.accept([&](auto op) {
        if constexpr (Same<decltype(op), Max> || Same<decltype(op), Min>) {
            ARIADNE_FAIL_MSG("Scalar max/min is not supported for UnivariateSecondDifferential.");
        } else {
            r = op(y1, x2);
        }
    });
}
/** @brief Propagate values or constraints through the operation. */
template<class Y, class X>
Void propagate(X& r, BinaryElementaryOperator eop, const Y& y1, const X& x2) {
    eop.accept([&](auto op) { propagate(r, op, y1, x2); });
}

/** @brief Execute the procedure using the supplied arguments and workspace using the concrete implementation. */
template<class X, class Y>
Void _execute_impl(SizeType r, List<X>& v, const ProcedureInstruction& pri, const List<Y>& c, const Vector<X>& x) {
    struct Visitor {
        SizeType r;
        List<X>& v;
        const List<Y>& c;
        const Vector<X>& x;
        Void operator()(const ConstantProcedureInstruction& pri) { v[r] = c[pri._val]; }
        Void operator()(const IndexProcedureInstruction& pri) { v[r] = x[pri._ind]; }
        Void operator()(const UnaryProcedureInstruction& pri) { propagate(v[r], pri._op, v[pri._arg]); }
        Void operator()(const BinaryProcedureInstruction& pri) { propagate(v[r], pri._op, v[pri._arg1], v[pri._arg2]); }
        Void operator()(const GradedProcedureInstruction& pri) { propagate(v[r], pri._op, v[pri._arg], pri._num); }
        Void operator()(const ScalarProcedureInstruction& pri) { propagate(v[r], pri._op, c[pri._arg1], v[pri._arg2]); }
    };
    pri.accept(Visitor{r, v, c, x});
}

} // namespace ProcedureDetail

// \related Procedure \brief Evaluate a function \a f defined by an algorithmic procedure
/** @brief Execute the procedure using the supplied arguments and workspace. */
template<class X, class Y>
Void _execute(List<X>& v, const List<ProcedureInstruction>& p, const List<Y>& c, const Vector<X>& x) {
    ARIADNE_PRECONDITION(v.size() == p.size());
    for (SizeType i = 0; i != p.size(); ++i) {
        ProcedureDetail::_execute_impl(i, v, p[i], c, x);
    }
}

/** @brief Propagate output constraints backward through the operation. */
template<class X>
Void backpropagate(const X& r, Add, X& a1, X& a2) {
    restrict(a1, r - a2);
    restrict(a2, r - a1);
}
/** @brief Propagate output constraints backward through the operation. */
template<class X>
Void backpropagate(const X& r, Sub, X& a1, X& a2) {
    restrict(a1, a2 + r);
    restrict(a2, a1 - r);
}
/** @brief Propagate output constraints backward through the operation. */
template<class X>
Void backpropagate(const X& r, Mul, X& a1, X& a2) {
    restrict(a1, r / a2);
    restrict(a2, r / a1);
}
/** @brief Propagate output constraints backward through the operation. */
template<class X>
Void backpropagate(const X& r, Div, X& a1, X& a2) {
    restrict(a1, a2 * r);
    restrict(a2, a1 / r);
}
/** @brief Propagate output constraints backward through the operation. */
template<class X>
Void backpropagate(const X& r, Max, X& a1, X& a2) {
    if (definitely(r.is_empty())) {
        restrict(a1, r);
        restrict(a2, r);
        return;
    }
    // max(a1,a2) in r implies that neither argument can exceed r.
    restrict(a1, X(-inf, r.upper_bound()));
    restrict(a2, X(-inf, r.upper_bound()));
}
/** @brief Propagate output constraints backward through the operation. */
template<class X>
Void backpropagate(const X& r, Min, X& a1, X& a2) {
    if (definitely(r.is_empty())) {
        restrict(a1, r);
        restrict(a2, r);
        return;
    }
    // min(a1,a2) in r implies that neither argument can be below r.
    restrict(a1, X(r.lower_bound(), +inf));
    restrict(a2, X(r.lower_bound(), +inf));
}

/** @brief Propagate output constraints backward through the operation. */
template<class X, class Y>
Void backpropagate(const X& r, Add, const Y& c1, X& a2) { restrict(a2, r - c1); }
/** @brief Propagate output constraints backward through the operation. */
template<class X, class Y>
Void backpropagate(const X& r, Sub, const Y& c1, X& a2) { restrict(a2, c1 - r); }
/** @brief Propagate output constraints backward through the operation. */
template<class X, class Y>
Void backpropagate(const X& r, Mul, const Y& c1, X& a2) { restrict(a2, r / c1); }
/** @brief Propagate output constraints backward through the operation. */
template<class X, class Y>
Void backpropagate(const X& r, Div, const Y& c1, X& a2) { restrict(a2, c1 / r); }
/** @brief Propagate output constraints backward through the operation. */
template<class X, class Y>
Void backpropagate(const X& r, Max, const Y&, X& a2) {
    if (definitely(r.is_empty())) {
        restrict(a2, r);
        return;
    }
    restrict(a2, X(-inf, r.upper_bound()));
}
/** @brief Propagate output constraints backward through the operation. */
template<class X, class Y>
Void backpropagate(const X& r, Min, const Y&, X& a2) {
    if (definitely(r.is_empty())) {
        restrict(a2, r);
        return;
    }
    restrict(a2, X(r.lower_bound(), +inf));
}

/** @brief Propagate output constraints backward through the operation. */
template<class X, class Y>
Void backpropagate(const X& r, Add, X& a1, const Y& c2) { restrict(a1, r - c2); }
/** @brief Propagate output constraints backward through the operation. */
template<class X, class Y>
Void backpropagate(const X& r, Sub, X& a1, const Y& c2) { restrict(a1, c2 + r); }
/** @brief Propagate output constraints backward through the operation. */
template<class X, class Y>
Void backpropagate(const X& r, Mul, X& a1, const Y& c2) { restrict(a1, r / c2); }
/** @brief Propagate output constraints backward through the operation. */
template<class X, class Y>
Void backpropagate(const X& r, Div, X& a1, const Y& c2) { restrict(a1, c2 * r); }
/** @brief Propagate output constraints backward through the operation. */
template<class X, class Y>
Void backpropagate(const X& r, Max, X& a1, const Y&) {
    if (definitely(r.is_empty())) {
        restrict(a1, r);
        return;
    }
    restrict(a1, X(-inf, r.upper_bound()));
}
/** @brief Propagate output constraints backward through the operation. */
template<class X, class Y>
Void backpropagate(const X& r, Min, X& a1, const Y&) {
    if (definitely(r.is_empty())) {
        restrict(a1, r);
        return;
    }
    restrict(a1, X(r.lower_bound(), +inf));
}

/** @brief Propagate output constraints backward through the operation. */
template<class X>
Void backpropagate(const X& r, Nul, X& a) {
    if (definitely(r.is_empty()) || definitely(r.upper_bound() < 0) || definitely(r.lower_bound() > 0)) {
        restrict(a, X::empty_interval());
    }
}
/** @brief Propagate output constraints backward through the operation. */
template<class X>
Void backpropagate(const X& r, Pos, X& a) { restrict(a, r); }
/** @brief Propagate output constraints backward through the operation. */
template<class X>
Void backpropagate(const X& r, Neg, X& a) { restrict(a, neg(r)); }
/** @brief Propagate output constraints backward through the operation. */
template<class X>
Void backpropagate(const X& r, Hlf, X& a) {
    if (definitely(r.is_empty())) {
        restrict(a, r);
        return;
    }
    restrict(a, r + r);
}
/** @brief Propagate output constraints backward through the operation. */
template<class X>
Void backpropagate(const X& r, Rec, X& a) { restrict(a, rec(r)); }
/** @brief Propagate output constraints backward through the operation. */
template<class X>
Void backpropagate(const X& r, Sqr, X& a) {
    // sqrt(UpperIntervalType) is defined as the hull of the inverse image
    // {x : x^2 in r}, so it already preserves both square-root branches.
    restrict(a, sqrt(r));
}
/** @brief Propagate output constraints backward through the operation. */
template<class X>
Void backpropagate(const X& r, Pow, X& a, Int) {
    if (definitely(r.is_empty())) {
        restrict(a, r);
    }
    // Integer powers can have disconnected and sign-dependent inverse images.
    // Defer pruning until a sound multi-branch contractor is available.
}
/** @brief Propagate output constraints backward through the operation. */
template<class X>
Void backpropagate(const X& r, Sqrt, X& a) {
    if (definitely(r.is_empty())) {
        restrict(a, r);
        return;
    }
    restrict(a, sqr(r));
}
/** @brief Propagate output constraints backward through the operation. */
template<class X>
Void backpropagate(const X& r, Exp, X& a) {
    if (definitely(r.is_empty())) {
        restrict(a, r);
        return;
    }
    restrict(a, log(r));
}
/** @brief Propagate output constraints backward through the operation. */
template<class X>
Void backpropagate(const X& r, Log, X& a) {
    if (definitely(r.is_empty())) {
        restrict(a, r);
        return;
    }
    restrict(a, exp(r));
}
// Periodic inverse images are generally disconnected. A single interval cannot
// represent them without a hull, so defer periodic backward pruning until a
// multi-branch contractor is available. Empty forward images are still
// propagated to preserve inconsistency detection.
/** @brief Propagate output constraints backward through the operation. */
template<class X>
Void backpropagate(const X& r, Sin, X& a) {
    if (definitely(r.is_empty())) {
        restrict(a, r);
    }
}
/** @brief Propagate output constraints backward through the operation. */
template<class X>
Void backpropagate(const X& r, Cos, X& a) {
    if (definitely(r.is_empty())) {
        restrict(a, r);
    }
}
/** @brief Propagate output constraints backward through the operation. */
template<class X>
Void backpropagate(const X& r, Tan, X& a) {
    if (definitely(r.is_empty())) {
        restrict(a, r);
    }
}
/** @brief Propagate output constraints backward through the operation. */
template<class X>
Void backpropagate(const X& r, Tanh, X& a) {
    if (definitely(r.is_empty())) {
        restrict(a, r);
    }
}
// As for tanh, preserve the full input for nonempty output constraints until
// a certified inverse contractor (including asymptotic endpoints) is available.
/** @brief Propagate an empty sigmoid output constraint backward. */
template<class X>
Void backpropagate(const X& r, Sigmoid, X& a) {
    if (definitely(r.is_empty())) {
        restrict(a, r);
    }
}
/** @brief Propagate an empty softplus output constraint backward. */
template<class X>
Void backpropagate(const X& r, Softplus, X& a) {
    if (definitely(r.is_empty())) {
        restrict(a, r);
    }
}
/** @brief Propagate output constraints backward through the operation. */
template<class X>
Void backpropagate(const X& r, Asin, X& a) {
    if (definitely(r.is_empty())) {
        restrict(a, r);
        return;
    }
    restrict(a, sin(r));
}
/** @brief Propagate output constraints backward through the operation. */
template<class X>
Void backpropagate(const X& r, Acos, X& a) {
    if (definitely(r.is_empty())) {
        restrict(a, r);
        return;
    }
    restrict(a, cos(r));
}
/** @brief Propagate output constraints backward through the operation. */
template<class X>
Void backpropagate(const X& r, Atan, X& a) {
    if (definitely(r.is_empty())) {
        restrict(a, r);
        return;
    }
    restrict(a, tan(r));
}

/** @brief Propagate output constraints backward through the operation. */
template<class X>
Void backpropagate(const X& r, Abs, X& a) {
    if (definitely(r.is_empty())) {
        restrict(a, r);
        return;
    }
    if (definitely(r.upper_bound() < 0)) {
        restrict(a, X::empty_interval());
        return;
    }
    auto upper = r.upper_bound();
    restrict(a, X(-upper, +upper));
}

/** @brief Propagate output constraints backward through the operation. */
template<class X>
Void backpropagate(const X& r, Equal, X& a1, X& a2) {
    restrict(a1, r);
    restrict(a2, r);
}
/** @brief Propagate output constraints backward through the operation. */
template<class X>
Void backpropagate(const X& r, Leq, X& a1, X& a2) {
    static_cast<void>(r);
    restrict(a1, X(-inf, a2.upper()));
    restrict(a2, X(a1.lower(), +inf));
}

/** @brief Propagate output constraints backward through the operation. */
template<class X>
Void backpropagate(const X& r, UnaryElementaryOperator eop, X& a) {
    return eop.accept([&r, &a](auto op) { backpropagate(r, op, a); });
}
/** @brief Propagate output constraints backward through the operation. */
template<class X>
Void backpropagate(const X& r, BinaryElementaryOperator eop, X& a1, X& a2) {
    return eop.accept([&r, &a1, &a2](auto op) { backpropagate(r, op, a1, a2); });
}
/** @brief Propagate output constraints backward through the operation. */
template<class X>
Void backpropagate(const X& r, GradedElementaryOperator eop, X& a1, Int n2) {
    return eop.accept([&r, &a1, n2](auto op) { backpropagate(r, op, a1, n2); });
}
/** @brief Propagate output constraints backward through the operation. */
template<class X, class Y>
Void backpropagate(const X& r, BinaryElementaryOperator eop, const Y& c1, X& a2) {
    return eop.accept([&r, &c1, &a2](auto op) { backpropagate(r, op, c1, a2); });
}
/** @brief Propagate output constraints backward through the operation. */
template<class X, class Y>
Void backpropagate(const X& r, BinaryElementaryOperator eop, X& a1, const Y& c2) {
    return eop.accept([&r, &a1, &c2](auto op) { backpropagate(r, op, a1, c2); });
}

/** @brief Propagate output constraints backward through the operation. */
template<class X, class Y>
Void _backpropagate(SizeType r, Vector<X>& x, List<X>& v, ProcedureInstruction pri, const List<Y>& c) {
    struct Visitor {
        SizeType r;
        Vector<X>& x;
        List<X>& v;
        const List<Y>& c;
        Void operator()(ConstantProcedureInstruction) {}
        Void operator()(IndexProcedureInstruction s) { restrict(x[s._ind], v[r]); }
        Void operator()(UnaryProcedureInstruction s) { backpropagate(v[r], s._op, v[s._arg]); }
        Void operator()(BinaryProcedureInstruction s) { backpropagate(v[r], s._op, v[s._arg1], v[s._arg2]); }
        Void operator()(GradedProcedureInstruction s) { backpropagate(v[r], s._op, v[s._arg], s._num); }
        Void operator()(ScalarProcedureInstruction s) { backpropagate(v[r], s._op, c[s._arg1], v[s._arg2]); }
    };
    pri.accept(Visitor{r, x, v, c});
}

/** @brief Propagate output constraints backward through the operation. */
template<class X, class Y>
Void _backpropagate(Vector<X>& x, List<X>& v, const List<ProcedureInstruction>& p, const List<Y>& c) {
    ARIADNE_PRECONDITION(v.size() == p.size());
    SizeType r = p.size();
    while (r != 0u) {
        --r;
        _backpropagate(r, x, v, p[r], c);
        // p[r].accept([r,&x,&v,&c](auto s){_backpropagate(r,x,v,s,c);}
    }
    // POSTCONDITION: No nan's get propagated to x
}

/** @brief Accumulate derivatives backward through the operation. */
template<class X, class D>
void back_gradient(const D& dr, Add, const X&, D& da1, const X&, D& da2) {
    da1 += dr;
    da2 += dr;
}
/** @brief Accumulate derivatives backward through the operation. */
template<class X, class D>
void back_gradient(const D& dr, Sub, const X&, D& da1, const X&, D& da2) {
    da1 += dr;
    da2 -= dr;
}
/** @brief Accumulate derivatives backward through the operation. */
template<class X, class D>
void back_gradient(const D& dr, Mul, const X& a1, D& da1, const X& a2, D& da2) {
    da1 += dr * a2;
    da2 += a1 * dr;
}
/** @brief Accumulate derivatives backward through the operation. */
template<class X, class D>
void back_gradient(const D& dr, Div, const X& a1, D& da1, const X& a2, D& da2) {
    da1 += dr / a2;
    da2 -= dr / a2 * (a1 / a2);
}
/** @brief Accumulate derivatives backward through the operation. */
template<class X, class D>
void back_gradient(const D&, Max, const X&, D&, const X&, D&) { ARIADNE_FAIL_MSG("Cannot take derivative of a non-smooth procedure operator."); }
/** @brief Accumulate derivatives backward through the operation. */
template<class X, class D>
void back_gradient(const D&, Min, const X&, D&, const X&, D&) { ARIADNE_FAIL_MSG("Cannot take derivative of a non-smooth procedure operator."); }

/** @brief Accumulate derivatives backward through the operation. */
template<class Y, class X, class D>
void back_gradient(const D& dr, Add, const Y&, const X&, D& da2) { da2 += dr; }
/** @brief Accumulate derivatives backward through the operation. */
template<class Y, class X, class D>
void back_gradient(const D& dr, Sub, const Y&, const X&, D& da2) { da2 -= dr; }
/** @brief Accumulate derivatives backward through the operation. */
template<class Y, class X, class D>
void back_gradient(const D& dr, Mul, const Y& c1, const X&, D& da2) { da2 += c1 * dr; }
/** @brief Accumulate derivatives backward through the operation. */
template<class Y, class X, class D>
void back_gradient(const D& dr, Div, const Y& c1, const X& a2, D& da2) { da2 -= (dr / a2) * (c1 / a2); }
/** @brief Accumulate derivatives backward through the operation. */
template<class Y, class X, class D>
void back_gradient(const D&, Max, const Y&, const X&, D&) { ARIADNE_FAIL_MSG("Cannot take derivative of a non-smooth procedure operator."); }
/** @brief Accumulate derivatives backward through the operation. */
template<class Y, class X, class D>
void back_gradient(const D&, Min, const Y&, const X&, D&) { ARIADNE_FAIL_MSG("Cannot take derivative of a non-smooth procedure operator."); }

/** @brief Accumulate derivatives backward through the operation. */
template<class OP, class X, class D>
void back_gradient(const D& dr, OP op, const X& a, D& da) { da += op.derivative(a, dr); }
/** @brief Accumulate derivatives backward through the operation. */
template<class X, class D>
void back_gradient(const D&, Abs, const X&, D&) { ARIADNE_FAIL_MSG("Cannot take derivative of a non-smooth procedure operator."); }

/** @brief Accumulate derivatives backward through the operation. */
template<class N, class X, class D>
void back_gradient(const D& dr, Pow op, const X& a, D& da, N n) { da += op.derivative(a, dr, n); }

/** @brief Accumulate derivatives backward through the operation. */
template<class X, class D>
void back_gradient(const D& dr, BinaryElementaryOperator eop, const X& a1, D& da1, const X& a2, D& da2) {
    eop.accept([&dr, &a1, &da1, &a2, &da2](auto op) { return back_gradient(dr, op, a1, da1, a2, da2); });
}
/** @brief Accumulate derivatives backward through the operation. */
template<class X, class D>
void back_gradient(const D& dr, UnaryElementaryOperator eop, const X& a, D& da) {
    eop.accept([&dr, &a, &da](auto op) { return back_gradient(dr, op, a, da); });
}
/** @brief Accumulate derivatives backward through the operation. */
template<class Y, class X, class D>
void back_gradient(const D& dr, BinaryElementaryOperator eop, const Y& c1, const X& a2, D& da2) {
    eop.accept([&dr, &c1, &a2, &da2](auto op) { return back_gradient(dr, op, c1, a2, da2); });
}
/** @brief Accumulate derivatives backward through the operation. */
template<class N, class X, class D>
void back_gradient(const D& dr, GradedElementaryOperator eop, const X& a, D& da, N n) {
    eop.accept([&dr, &a, &da, n](auto op) { return back_gradient(dr, op, a, da, n); });
}

namespace ProcedureDetail {
/** @brief Accumulate derivatives backward through the operation using the concrete implementation. */
template<class X, class Y>
void _back_gradient_impl(SizeType r, const ProcedureInstruction& pri, const Vector<X>& x, const List<Y>& c, List<X>& v, List<X>& dv, Covector<X>& dfx) {
    struct Visitor {
        SizeType r;
        const Vector<X>& x;
        const List<Y>& c;
        List<X>& v;
        List<X>& dv;
        Covector<X>& dfx;
        void operator()(const ConstantProcedureInstruction&) {}
        void operator()(const IndexProcedureInstruction& s) { dfx[s._ind] += dv[r]; }
        void operator()(const UnaryProcedureInstruction& s) { back_gradient(dv[r], s._op, v[s._arg], dv[s._arg]); }
        void operator()(const BinaryProcedureInstruction& s) { back_gradient(dv[r], s._op, v[s._arg1], dv[s._arg1], v[s._arg2], dv[s._arg2]); }
        void operator()(const ScalarProcedureInstruction& s) { back_gradient(dv[r], s._op, c[s._arg1], v[s._arg2], dv[s._arg2]); }
        void operator()(const GradedProcedureInstruction& s) { back_gradient(dv[r], s._op, v[s._arg], dv[s._arg], s._num); }
    };
    pri.accept(Visitor{r, x, c, v, dv, dfx});
}
} // namespace ProcedureDetail

/** @brief Return the vector of first partial derivatives. */
template<class X, class Y>
Covector<X> gradient(const Procedure<Y>& f, const Vector<X>& x) {
    ARIADNE_PRECONDITION(f.argument_size() == x.size());
    ARIADNE_PRECONDITION(!f._instructions.empty());
    X z = x.zero_element();
    auto& p = f._instructions;
    auto& c = f._constants;

    List<X> v(p.size(), z);
    List<X> dv(v.size(), z);
    Covector<X> dfx(x.size(), z);

    execute(v, f, x);

    SizeType r = p.size();
    dv[r - 1] = 1;
    while (r != 0u) {
        --r;
        ProcedureDetail::_back_gradient_impl(r, p[r], x, c, v, dv, dfx);
    }
    return dfx;
}

} // namespace Ariadne

#include "algebra/fixed_univariate_differential.hpp"

namespace Ariadne {

/** @brief Return the matrix of second partial derivatives. */
template<class X, class Y>
X hessian(const Procedure<Y>& f, const Vector<X>& x, const Vector<X>& s) {
    ARIADNE_PRECONDITION(f.argument_size() == x.size());
    ARIADNE_PRECONDITION(s.size() == x.size());
    auto da = UnivariateSecondDifferential<X>::variable(s.zero_element());
    Vector<UnivariateSecondDifferential<X>> dxpas = x + da * s;
    UnivariateSecondDifferential<X> dfxpas = evaluate(f, dxpas);
    return dfxpas.hessian();
}

} // namespace Ariadne

