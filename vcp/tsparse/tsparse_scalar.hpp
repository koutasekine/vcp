// VCP Library
// http ://verified.computation.jp
//
// VCP Library is licensed under the BSD 3 - clause "New" or "Revised" License

#pragma once

#ifndef VCP_TSPARSE_SCALAR_HPP
#define VCP_TSPARSE_SCALAR_HPP

// ---------------------------------------------------------------------------
// Module scalar contract
//
// The tsparse / spmats_base generic code requires of T exactly the mats<T>
// operator set: arithmetic (+,-,*,/), comparisons, and ADL-resolved
// abs/log/sqrt/exp.  T/R-dependent values are never converted to double and
// no branch depends on what T is.
//
// Precision-guaranteed scalars: float / double / long double / kv::dd /
// kv::mpfr<N>.  kv::interval<TT> compiles and runs, but numerical success of
// the LU factorization is NOT guaranteed: gates are certified-only
// (!(x > tol) = "cannot certify x > tol"), so a pivot containing 0 is
// rejected BEFORE division and reported as numerical_singularity /
// zero_pivot.  On classes where interval Gaussian elimination succeeds
// (e.g. M-matrices) an enclosure is returned.
// ---------------------------------------------------------------------------

#include <cmath>
#include <complex>
#include <cstddef>
#include <limits>
#include <type_traits>
#include <vector>

#include <vcp/error.hpp>

namespace vcp {
	namespace tsparse_scalar {
		template <typename T> struct is_complex : std::false_type {};
		template <typename T> struct is_complex<std::complex<T> > : std::true_type {};

		template <typename T> struct real_type {
			typedef T type;
		};
		template <typename T> struct real_type<std::complex<T> > {
			typedef T type;
		};

		template <typename T>
		inline typename std::enable_if<!is_complex<T>::value, typename real_type<T>::type>::type real_part(const T& x) {
			return x;
		}

		template <typename T>
		inline typename std::enable_if<is_complex<T>::value, typename real_type<T>::type>::type real_part(const T& x) {
			return x.real();
		}

		template <typename T>
		inline typename real_type<T>::type abs_value(const T& x) {
			using std::abs;
			return abs(x);
		}

		template <typename T>
		inline T sqrt_value(const T& x) {
			using std::sqrt;
			return sqrt(x);
		}

		template <typename T>
		inline T hypot_value(const T& x, const T& y) {
			return sqrt_value(x * x + y * y);
		}

		// Absolute value of std::complex<R> for a real type R that is not a
		// built-in floating-point type (kv::interval, kv::dd, kv::mpfr, ...):
		// sqrt(pow(re, 2) + pow(im, 2)) with R's own pow (integer exponent) and
		// sqrt.  The squares are left to pow so that the square of an interval
		// containing zero has lower bound zero.
		// std::abs(std::complex<R>) is not called for such R (the standard
		// leaves it unspecified; libc++ implements it with std::hypot, which
		// does not accept R).  No scaling: re^2 + im^2 may overflow where a
		// scaled formula would not.  std::complex<float / double / long double>
		// and non-complex types keep using the abs_value above.
		template <typename R>
		inline typename std::enable_if<!std::is_floating_point<R>::value, R>::type abs_value(const std::complex<R>& x) {
			using std::pow;
			return sqrt_value(pow(x.real(), 2) + pow(x.imag(), 2));
		}

		// Detects whether std::numeric_limits<T> is the primary template (unspecialized).
		// The primary template always defines is_specialized (= false).
		// On the other hand, a user specialization that omits is_specialized (kv::dd and
		// kv::mpfr<N> define only functions such as epsilon()/infinity()) is by definition
		// "specialized", and the missing member falls to the test_(...) side through SFINAE.
		// This looks only at the shape of numeric_limits; it is not a type-family test such as is_interval.
		template <typename T>
		class numeric_limits_is_unspecialized {
			template <typename U>
			static typename std::enable_if<
				!std::numeric_limits<U>::is_specialized, char>::type test_(int);
			template <typename U>
			static long test_(...);
		public:
			static const bool value = (sizeof(test_<T>(0)) == sizeof(char));
		};

		template <typename T>
		inline T epsilon() {
			// Returns T(0) for a type with no numeric_limits specialization (e.g. kv::interval).
			// The gate side then has certified-only semantics (!(x > eps) = "x cannot be verified to be positive").
			// This is a design decision, not an implicit dependence on the primary template.
			return numeric_limits_is_unspecialized<T>::value
				? T(0)
				: std::numeric_limits<T>::epsilon();
		}

		// There is no infinity<T>(): +infinity is not expressible
		// in the module scalar requirement set (arithmetic, certainly
		// comparisons, ADL abs/log/sqrt/exp), and for numeric_limits-
		// unspecialized types (e.g. kv::interval) the primary template would
		// silently return [0,0].  Field validity is expressed by bool flags
		// (converged / *_checked), never by numeric sentinels.

		template <typename T>
		inline typename std::enable_if<!std::is_floating_point<T>::value, bool>::type is_finite(const T&) {
			return true;
		}

		template <typename T>
		inline typename std::enable_if<std::is_floating_point<T>::value, bool>::type is_finite(const T& x) {
			return std::isfinite(x);
		}

		template <typename T>
		inline T decimal_power_negative(const unsigned int exponent) {
			T value(1);
			for (unsigned int i = 0; i < exponent; i++) value /= T(10);
			return value;
		}

		template <typename T>
		inline typename std::enable_if<!is_complex<T>::value, T>::type conjugate_if_needed(const T& x) {
			return x;
		}

		template <typename T>
		inline typename std::enable_if<is_complex<T>::value, T>::type conjugate_if_needed(const T& x) {
			using std::conj;
			return conj(x);
		}

		template <typename T>
		T real_dot(const std::vector<T>& x, const std::vector<T>& y) {
			if (x.size() != y.size()) {
				vcp::throw_error<vcp::dimension_error>("tsparse_scalar::real_dot: dimension mismatch");
			}
			T sum = T(0);
			for (std::size_t i = 0; i < x.size(); i++) sum += x[i] * y[i];
			return sum;
		}

		template <typename T>
		T hermitian_dot(const std::vector<T>& x, const std::vector<T>& y) {
			if (x.size() != y.size()) {
				vcp::throw_error<vcp::dimension_error>("tsparse_scalar::hermitian_dot: dimension mismatch");
			}
			T sum = T(0);
			for (std::size_t i = 0; i < x.size(); i++) sum += conjugate_if_needed(x[i]) * y[i];
			return sum;
		}

		template <typename T>
		typename real_type<T>::type real_dot_value(const std::vector<T>& x, const std::vector<T>& y) {
			return real_part(real_dot(x, y));
		}

		template <typename T>
		typename real_type<T>::type hermitian_norm_value(const std::vector<T>& x) {
			const T v = hermitian_dot(x, x);
			const typename real_type<T>::type r = real_part(v);
			return sqrt_value(r > typename real_type<T>::type(0) ? r : typename real_type<T>::type(0));
		}

		template <typename T>
		typename real_type<T>::type real_norm_value(const std::vector<T>& x) {
			const typename real_type<T>::type v = real_dot_value(x, x);
			return sqrt_value(v > typename real_type<T>::type(0) ? v : typename real_type<T>::type(0));
		}
	}
}

#endif
