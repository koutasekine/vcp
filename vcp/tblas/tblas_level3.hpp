// VCP Library
// http ://verified.computation.jp
//
// VCP Library is licensed under the BSD 3 - clause "New" or "Revised" License
// Copyright(c) 2017, Kouta Sekine <k.sekine@computation.jp>
// All rights reserved.
//
// Redistribution and use in source and binary forms, with or without
// modification, are permitted provided that the following conditions are met :
// * Redistributions of source code must retain the above copyright notice,
//   this list of conditions and the following disclaimer.
// * Redistributions in binary form must reproduce the above copyright notice,
//   this list of conditions and the following disclaimer in the documentation
//   and / or other materials provided with the distribution.
// * Neither the name of the Kouta Sekine nor the names of its contributors
//   may be used to endorse or promote products derived from this software
//   without specific prior written permission.
//
// THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS" AND
// ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE IMPLIED
// WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE ARE
// DISCLAIMED.IN NO EVENT SHALL KOUTA SEKINE BE LIABLE FOR ANY
// DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL DAMAGES
// (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES;
// LOSS OF USE, DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER CAUSED AND
// ON ANY THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY, OR TORT
// (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE OF THIS
// SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.

//
// ----------------------------------------------------------------------------
// This file contains code derived from the reference BLAS contained in the
// reference LAPACK 3.12.1 distribution (https://www.netlib.org/lapack/),
// Copyright (c) 1992-2023 The University of Tennessee and The University
//                         of Tennessee Research Foundation,
// Copyright (c) 2000-2023 The University of California Berkeley,
// Copyright (c) 2006-2023 The University of Colorado Denver.
// All rights reserved.
// Distributed under the modified BSD license; see vlapack/LICENSE_LAPACK.txt
// for the full license text, the list of conditions and the disclaimer.
// Modified by Kouta Sekine (2026): translated to C++ templates over a generic
// element type T (no rounding-mode control, no fma, no SIMD kernels).
// ----------------------------------------------------------------------------

#pragma once

#ifndef TBLAS_TBLAS_LEVEL3_HPP
#define TBLAS_TBLAS_LEVEL3_HPP

// Level 3 BLAS (template version). Matrices are column-major.
// Arguments are in the same order as reference BLAS (no rounding_mode), scalars are passed as const T&.
//
// Implementation policy:
// - tgemm is the same column-oriented algorithm as reference dgemm (each column j is independent, so it is parallelized)
// - tsymm / ttrmm expand the symmetric / triangular storage into full dense (copy only,
//   unit diag is 1, outside the triangle is exact zero) and reduce to tgemm (the same method as rdblas)
// - tsyrk / tsyr2k / tgemmtr compute only the triangular part directly in dot form
// - ttrsm is a non-recursive port of the leaf solver (column sweep) of vblas/rdblas
// - Only the O(N^3) loops that are independent in the column direction are parallelized with OpenMP

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <vector>
#include <atomic>
#include <exception>

#include "tblas_common.hpp"

namespace vcp {

// C := alpha*op(A)*op(B) + beta*C
// op(A): m x k, op(B): k x n, C: m x n
template <typename T>
inline void tgemm(
	const char transa, const char transb,
	const int m, const int n, const int k,
	const T& alpha, const T* A, const int lda,
	const T* B, const int ldb,
	const T& beta, T* C, const int ldc
) {
	if (tblas_detail::double_route<T>::on) {
		tblas_detail::double_route<T>::gemm(transa, transb, m, n, k, alpha, A, lda, B, ldb, beta, C, ldc);
		return;
	}
	namespace det = tblas_detail;
	const bool ta = !det::option_is(transa, 'N');
	const bool tb = !det::option_is(transb, 'N');
	if (ta && !det::option_is(transa, 'T') && !det::option_is(transa, 'C')) {
		det::tblas_error("tgemm: invalid transa");
	}
	if (tb && !det::option_is(transb, 'T') && !det::option_is(transb, 'C')) {
		det::tblas_error("tgemm: invalid transb");
	}
	const int nrowa = ta ? k : m;
	const int nrowb = tb ? n : k;
	if (m < 0 || n < 0 || k < 0 || lda < std::max(1, nrowa) || ldb < std::max(1, nrowb) || ldc < std::max(1, m)) {
		det::tblas_error("tgemm: invalid argument");
	}
	if (m == 0 || n == 0 || (k == 0 && beta == T(1)) || (alpha == T(0) && beta == T(1))) {
		return;
	}
	if (alpha == T(0) || k == 0) {
		det::scale_matrix(m, n, beta, C, ldc);
		return;
	}
	const bool zero_beta = (beta == T(0));
	const bool one_beta = (beta == T(1));
	const bool par = det::use_parallel(2.0 * m * n * k);

	if (!ta) {
		// C(:,j) := beta*C(:,j) + sum_l (alpha*opB(l,j)) * A(:,l)
		{ // capture exceptions thrown inside the OpenMP region
		std::atomic<bool> omp_caught(false);
		std::exception_ptr omp_eptr;
#if VCP_TBLAS_USE_OPENMP
#pragma omp parallel for schedule(static) if (par)
#endif
		for (int j = 0; j < n; j++) {
			try {
			T* c = C + static_cast<std::size_t>(ldc) * j;
			if (zero_beta) {
				for (int i = 0; i < m; i++) {
					c[i] = T(0);
				}
			}
			else if (!one_beta) {
				for (int i = 0; i < m; i++) {
					c[i] = beta * c[i];
				}
			}
			for (int l = 0; l < k; l++) {
				const T blj = tb ? B[j + static_cast<std::size_t>(ldb) * l] : B[l + static_cast<std::size_t>(ldb) * j];
				if (blj == T(0)) {
					continue;
				}
				const T temp = alpha * blj;
				const T* a = A + static_cast<std::size_t>(lda) * l;
				for (int i = 0; i < m; i++) {
					c[i] = temp * a[i] + c[i];
				}
			}
			}
			catch (...) {
				bool omp_expected = false;
				if (omp_caught.compare_exchange_strong(omp_expected, true)) omp_eptr = std::current_exception();
			}
		}
		if (omp_caught.load()) std::rethrow_exception(omp_eptr);
		} // end of the exception-capturing block
	}
	else {
		// C(i,j) := alpha * (A(:,i)^T . opB(:,j)) + beta*C(i,j)
		{ // capture exceptions thrown inside the OpenMP region
		std::atomic<bool> omp_caught(false);
		std::exception_ptr omp_eptr;
#if VCP_TBLAS_USE_OPENMP
#pragma omp parallel for schedule(static) if (par)
#endif
		for (int j = 0; j < n; j++) {
			try {
			T* c = C + static_cast<std::size_t>(ldc) * j;
			for (int i = 0; i < m; i++) {
				const T* ai = A + static_cast<std::size_t>(lda) * i;
				T temp = T(0);
				if (!tb) {
					const T* b = B + static_cast<std::size_t>(ldb) * j;
					for (int l = 0; l < k; l++) {
						temp = ai[l] * b[l] + temp;
					}
				}
				else {
					for (int l = 0; l < k; l++) {
						temp = ai[l] * B[j + static_cast<std::size_t>(ldb) * l] + temp;
					}
				}
				if (zero_beta) {
					c[i] = alpha * temp;
				}
				else {
					c[i] = beta * c[i] + alpha * temp;
				}
			}
			}
			catch (...) {
				bool omp_expected = false;
				if (omp_caught.compare_exchange_strong(omp_expected, true)) omp_eptr = std::current_exception();
			}
		}
		if (omp_caught.load()) std::rethrow_exception(omp_eptr);
		} // end of the exception-capturing block
	}
}

// C := alpha*A*B + beta*C (side 'L') or C := alpha*B*A + beta*C (side 'R')
// A is a symmetric matrix (only the uplo triangle is referenced), C: m x n
template <typename T>
inline void tsymm(
	const char side, const char uplo,
	const int m, const int n,
	const T& alpha, const T* A, const int lda,
	const T* B, const int ldb,
	const T& beta, T* C, const int ldc
) {
	if (tblas_detail::double_route<T>::on) {
		tblas_detail::double_route<T>::symm(side, uplo, m, n, alpha, A, lda, B, ldb, beta, C, ldc);
		return;
	}
	namespace det = tblas_detail;
	const bool lside = det::option_is(side, 'L');
	const bool upper = det::option_is(uplo, 'U');
	if (!lside && !det::option_is(side, 'R')) {
		det::tblas_error("tsymm: invalid side");
	}
	if (!upper && !det::option_is(uplo, 'L')) {
		det::tblas_error("tsymm: invalid uplo");
	}
	const int ka = lside ? m : n;
	if (m < 0 || n < 0 || lda < std::max(1, ka) || ldb < std::max(1, m) || ldc < std::max(1, m)) {
		det::tblas_error("tsymm: invalid argument");
	}
	if (m == 0 || n == 0 || (alpha == T(0) && beta == T(1))) {
		return;
	}
	if (alpha == T(0)) {
		det::scale_matrix(m, n, beta, C, ldc);
		return;
	}

	// Expand the symmetric triangular storage into full dense (copy only) and reduce to tgemm.
	std::vector<T> Afull(static_cast<std::size_t>(ka) * ka, T(0));
	det::expand_symmetric(upper, ka, A, lda, Afull.data());
	if (lside) {
		tgemm('N', 'N', m, n, m, alpha, Afull.data(), m, B, ldb, beta, C, ldc);
	}
	else {
		tgemm('N', 'N', m, n, n, alpha, B, ldb, Afull.data(), n, beta, C, ldc);
	}
}

// C := alpha*op(A)*op(A)^T + beta*C (only the uplo triangle is updated)
// trans 'N': op(A) = A (n x k), trans 'T'/'C': op(A) = A^T (A is k x n)
template <typename T>
inline void tsyrk(
	const char uplo, const char trans,
	const int n, const int k,
	const T& alpha, const T* A, const int lda,
	const T& beta, T* C, const int ldc
) {
	if (tblas_detail::double_route<T>::on) {
		tblas_detail::double_route<T>::syrk(uplo, trans, n, k, alpha, A, lda, beta, C, ldc);
		return;
	}
	namespace det = tblas_detail;
	const bool upper = det::option_is(uplo, 'U');
	const bool ntrans = det::option_is(trans, 'N');
	if (!upper && !det::option_is(uplo, 'L')) {
		det::tblas_error("tsyrk: invalid uplo");
	}
	if (!ntrans && !det::option_is(trans, 'T') && !det::option_is(trans, 'C')) {
		det::tblas_error("tsyrk: invalid trans");
	}
	const int nrowa = ntrans ? n : k;
	if (n < 0 || k < 0 || lda < std::max(1, nrowa) || ldc < std::max(1, n)) {
		det::tblas_error("tsyrk: invalid argument");
	}
	if (n == 0 || (alpha == T(0) && beta == T(1)) || (k == 0 && beta == T(1))) {
		return;
	}
	if (alpha == T(0) || k == 0) {
		det::scale_triangle(upper, n, beta, C, ldc);
		return;
	}
	const bool zero_beta = (beta == T(0));

	// dot form on the triangular part only: C(i,j) = alpha * sum_l opA(i,l)*opA(j,l) + beta*C(i,j)
	{ // capture exceptions thrown inside the OpenMP region
	std::atomic<bool> omp_caught(false);
	std::exception_ptr omp_eptr;
#if VCP_TBLAS_USE_OPENMP
#pragma omp parallel for schedule(static) if (det::use_parallel(1.0 * n * n * k))
#endif
	for (int j = 0; j < n; j++) {
		try {
		T* c = C + static_cast<std::size_t>(ldc) * j;
		const int i0 = upper ? 0 : j;
		const int i1 = upper ? j + 1 : n;
		for (int i = i0; i < i1; i++) {
			T temp = T(0);
			if (ntrans) {
				for (int l = 0; l < k; l++) {
					temp = A[i + static_cast<std::size_t>(lda) * l] * A[j + static_cast<std::size_t>(lda) * l] + temp;
				}
			}
			else {
				const T* ai = A + static_cast<std::size_t>(lda) * i;
				const T* aj = A + static_cast<std::size_t>(lda) * j;
				for (int l = 0; l < k; l++) {
					temp = ai[l] * aj[l] + temp;
				}
			}
			if (zero_beta) {
				c[i] = alpha * temp;
			}
			else {
				c[i] = beta * c[i] + alpha * temp;
			}
		}
		}
		catch (...) {
			bool omp_expected = false;
			if (omp_caught.compare_exchange_strong(omp_expected, true)) omp_eptr = std::current_exception();
		}
	}
	if (omp_caught.load()) std::rethrow_exception(omp_eptr);
	} // end of the exception-capturing block
}

// C := alpha*op(A)*op(B)^T + alpha*op(B)*op(A)^T + beta*C (only the uplo triangle is updated)
template <typename T>
inline void tsyr2k(
	const char uplo, const char trans,
	const int n, const int k,
	const T& alpha, const T* A, const int lda,
	const T* B, const int ldb,
	const T& beta, T* C, const int ldc
) {
	if (tblas_detail::double_route<T>::on) {
		tblas_detail::double_route<T>::syr2k(uplo, trans, n, k, alpha, A, lda, B, ldb, beta, C, ldc);
		return;
	}
	namespace det = tblas_detail;
	const bool upper = det::option_is(uplo, 'U');
	const bool ntrans = det::option_is(trans, 'N');
	if (!upper && !det::option_is(uplo, 'L')) {
		det::tblas_error("tsyr2k: invalid uplo");
	}
	if (!ntrans && !det::option_is(trans, 'T') && !det::option_is(trans, 'C')) {
		det::tblas_error("tsyr2k: invalid trans");
	}
	const int nrowa = ntrans ? n : k;
	if (n < 0 || k < 0 || lda < std::max(1, nrowa) || ldb < std::max(1, nrowa) || ldc < std::max(1, n)) {
		det::tblas_error("tsyr2k: invalid argument");
	}
	if (n == 0 || (alpha == T(0) && beta == T(1)) || (k == 0 && beta == T(1))) {
		return;
	}
	if (alpha == T(0) || k == 0) {
		det::scale_triangle(upper, n, beta, C, ldc);
		return;
	}
	const bool zero_beta = (beta == T(0));

	// dot form on the triangular part only:
	// C(i,j) = alpha*sum_l opA(i,l)*opB(j,l) + alpha*sum_l opB(i,l)*opA(j,l) + beta*C(i,j)
	{ // capture exceptions thrown inside the OpenMP region
	std::atomic<bool> omp_caught(false);
	std::exception_ptr omp_eptr;
#if VCP_TBLAS_USE_OPENMP
#pragma omp parallel for schedule(static) if (det::use_parallel(2.0 * n * n * k))
#endif
	for (int j = 0; j < n; j++) {
		try {
		T* c = C + static_cast<std::size_t>(ldc) * j;
		const int i0 = upper ? 0 : j;
		const int i1 = upper ? j + 1 : n;
		for (int i = i0; i < i1; i++) {
			T temp1 = T(0);
			T temp2 = T(0);
			if (ntrans) {
				for (int l = 0; l < k; l++) {
					const T ail = A[i + static_cast<std::size_t>(lda) * l];
					const T ajl = A[j + static_cast<std::size_t>(lda) * l];
					const T bil = B[i + static_cast<std::size_t>(ldb) * l];
					const T bjl = B[j + static_cast<std::size_t>(ldb) * l];
					temp1 = ail * bjl + temp1;
					temp2 = bil * ajl + temp2;
				}
			}
			else {
				const T* ai = A + static_cast<std::size_t>(lda) * i;
				const T* aj = A + static_cast<std::size_t>(lda) * j;
				const T* bi = B + static_cast<std::size_t>(ldb) * i;
				const T* bj = B + static_cast<std::size_t>(ldb) * j;
				for (int l = 0; l < k; l++) {
					temp1 = ai[l] * bj[l] + temp1;
					temp2 = bi[l] * aj[l] + temp2;
				}
			}
			if (zero_beta) {
				c[i] = alpha * temp1 + alpha * temp2;
			}
			else {
				c[i] = beta * c[i] + (alpha * temp1 + alpha * temp2);
			}
		}
		}
		catch (...) {
			bool omp_expected = false;
			if (omp_caught.compare_exchange_strong(omp_expected, true)) omp_eptr = std::current_exception();
		}
	}
	if (omp_caught.load()) std::rethrow_exception(omp_eptr);
	} // end of the exception-capturing block
}

// B := alpha*op(A)*B (side 'L') or B := alpha*B*op(A) (side 'R')
// A is a triangular matrix, B: m x n
template <typename T>
inline void ttrmm(
	const char side, const char uplo, const char transa, const char diag,
	const int m, const int n,
	const T& alpha, const T* A, const int lda,
	T* B, const int ldb
) {
	if (tblas_detail::double_route<T>::on) {
		tblas_detail::double_route<T>::trmm(side, uplo, transa, diag, m, n, alpha, A, lda, B, ldb);
		return;
	}
	namespace det = tblas_detail;
	const bool lside = det::option_is(side, 'L');
	const bool upper = det::option_is(uplo, 'U');
	const bool ntrans = det::option_is(transa, 'N');
	const bool nounit = det::option_is(diag, 'N');
	if (!lside && !det::option_is(side, 'R')) {
		det::tblas_error("ttrmm: invalid side");
	}
	if (!upper && !det::option_is(uplo, 'L')) {
		det::tblas_error("ttrmm: invalid uplo");
	}
	if (!ntrans && !det::option_is(transa, 'T') && !det::option_is(transa, 'C')) {
		det::tblas_error("ttrmm: invalid transa");
	}
	if (!nounit && !det::option_is(diag, 'U')) {
		det::tblas_error("ttrmm: invalid diag");
	}
	const int nrowa = lside ? m : n;
	if (m < 0 || n < 0 || lda < std::max(1, nrowa) || ldb < std::max(1, m)) {
		det::tblas_error("ttrmm: invalid argument");
	}
	if (m == 0 || n == 0) {
		return;
	}
	if (alpha == T(0)) {
		det::scale_matrix(m, n, T(0), B, ldb);
		return;
	}

	// Expand the triangular matrix into zero-padded dense (copy only), compute temp := op(A)*B (or B*op(A))
	// by tgemm, and write back with B := alpha*temp.
	// Outside the triangle the sums of products are with exact zero, so the result is not affected (the width does not grow even for interval types)
	const int nb = lside ? m : n;
	std::vector<T> Adense(static_cast<std::size_t>(nb) * nb, T(0));
	det::expand_triangular(upper, nounit, nb, A, lda, Adense.data());
	std::vector<T> temp(static_cast<std::size_t>(m) * n, T(0));
	if (lside) {
		tgemm(ntrans ? 'N' : 'T', 'N', m, n, m, T(1), Adense.data(), m, B, ldb, T(0), temp.data(), m);
	}
	else {
		tgemm('N', ntrans ? 'N' : 'T', m, n, n, T(1), B, ldb, Adense.data(), n, T(0), temp.data(), m);
	}
	const bool one_alpha = (alpha == T(1));
	{ // capture exceptions thrown inside the OpenMP region
	std::atomic<bool> omp_caught(false);
	std::exception_ptr omp_eptr;
#if VCP_TBLAS_USE_OPENMP
#pragma omp parallel for schedule(static) if (det::use_parallel(static_cast<double>(m) * n))
#endif
	for (int j = 0; j < n; j++) {
		try {
		const T* t = temp.data() + static_cast<std::size_t>(m) * j;
		T* b = B + static_cast<std::size_t>(ldb) * j;
		if (one_alpha) {
			for (int i = 0; i < m; i++) {
				b[i] = t[i];
			}
		}
		else {
			for (int i = 0; i < m; i++) {
				b[i] = alpha * t[i];
			}
		}
		}
		catch (...) {
			bool omp_expected = false;
			if (omp_caught.compare_exchange_strong(omp_expected, true)) omp_eptr = std::current_exception();
		}
	}
	if (omp_caught.load()) std::rethrow_exception(omp_eptr);
	} // end of the exception-capturing block
}

// Solve op(A)*X = alpha*B (side 'L') or X*op(A) = alpha*B (side 'R'), and
// overwrite B with the solution X. A is a triangular matrix (assumed nonsingular for non-unit diag), B: m x n
template <typename T>
inline void ttrsm(
	const char side, const char uplo, const char transa, const char diag,
	const int m, const int n,
	const T& alpha, const T* A, const int lda,
	T* B, const int ldb
) {
	if (tblas_detail::double_route<T>::on) {
		tblas_detail::double_route<T>::trsm(side, uplo, transa, diag, m, n, alpha, A, lda, B, ldb);
		return;
	}
	namespace det = tblas_detail;
	const bool lside = det::option_is(side, 'L');
	const bool upper = det::option_is(uplo, 'U');
	const bool ntrans = det::option_is(transa, 'N');
	const bool nounit = det::option_is(diag, 'N');
	if (!lside && !det::option_is(side, 'R')) {
		det::tblas_error("ttrsm: invalid side");
	}
	if (!upper && !det::option_is(uplo, 'L')) {
		det::tblas_error("ttrsm: invalid uplo");
	}
	if (!ntrans && !det::option_is(transa, 'T') && !det::option_is(transa, 'C')) {
		det::tblas_error("ttrsm: invalid transa");
	}
	if (!nounit && !det::option_is(diag, 'U')) {
		det::tblas_error("ttrsm: invalid diag");
	}
	const int nrowa = lside ? m : n;
	if (m < 0 || n < 0 || lda < std::max(1, nrowa) || ldb < std::max(1, m)) {
		det::tblas_error("ttrsm: invalid argument");
	}
	if (m == 0 || n == 0) {
		return;
	}
	if (alpha == T(0)) {
		det::scale_matrix(m, n, T(0), B, ldb);
		return;
	}
	const bool one_alpha = (alpha == T(1));

	if (lside) {
		// Triangular solve of each column of B independently (the columns are independent, so this can be parallelized)
		{ // capture exceptions thrown inside the OpenMP region
		std::atomic<bool> omp_caught(false);
		std::exception_ptr omp_eptr;
#if VCP_TBLAS_USE_OPENMP
#pragma omp parallel for schedule(static) if (det::use_parallel(static_cast<double>(m) * m * n))
#endif
		for (int j = 0; j < n; j++) {
			try {
			T* b = B + static_cast<std::size_t>(ldb) * j;
			if (!one_alpha) {
				for (int i = 0; i < m; i++) {
					b[i] = alpha * b[i];
				}
			}
			if (ntrans) {
				if (upper) {
					for (int jj = m - 1; jj >= 0; jj--) {
						const T* a = A + static_cast<std::size_t>(lda) * jj;
						if (b[jj] != T(0)) {
							if (nounit) {
								b[jj] = b[jj] / a[jj];
							}
							const T temp = b[jj];
							for (int i = 0; i < jj; i++) {
								b[i] = b[i] - temp * a[i];
							}
						}
					}
				}
				else {
					for (int jj = 0; jj < m; jj++) {
						const T* a = A + static_cast<std::size_t>(lda) * jj;
						if (b[jj] != T(0)) {
							if (nounit) {
								b[jj] = b[jj] / a[jj];
							}
							const T temp = b[jj];
							for (int i = jj + 1; i < m; i++) {
								b[i] = b[i] - temp * a[i];
							}
						}
					}
				}
			}
			else {
				if (upper) {
					// A^T is lower: forward substitution (dot form)
					for (int jj = 0; jj < m; jj++) {
						const T* a = A + static_cast<std::size_t>(lda) * jj;
						T temp = b[jj];
						for (int i = 0; i < jj; i++) {
							temp = temp - a[i] * b[i];
						}
						if (nounit) {
							temp = temp / a[jj];
						}
						b[jj] = temp;
					}
				}
				else {
					// A^T is upper: back substitution (dot form)
					for (int jj = m - 1; jj >= 0; jj--) {
						const T* a = A + static_cast<std::size_t>(lda) * jj;
						T temp = b[jj];
						for (int i = jj + 1; i < m; i++) {
							temp = temp - a[i] * b[i];
						}
						if (nounit) {
							temp = temp / a[jj];
						}
						b[jj] = temp;
					}
				}
			}
			}
			catch (...) {
				bool omp_expected = false;
				if (omp_caught.compare_exchange_strong(omp_expected, true)) omp_eptr = std::current_exception();
			}
		}
		if (omp_caught.load()) std::rethrow_exception(omp_eptr);
		} // end of the exception-capturing block
	}
	else {
		// Column-sweep solve: X_j = (alpha*B_j - sum_{preceding i} X_i * coef(i,j)) / diag(j)
		// The processing order of the columns is chosen so that each column depends only on the preceding columns (sequential, because the columns depend on each other)
		const bool ascending = (upper == ntrans);
		for (int jj = 0; jj < n; jj++) {
			const int j = ascending ? jj : n - 1 - jj;
			T* bj = B + static_cast<std::size_t>(ldb) * j;
			if (!one_alpha) {
				for (int r = 0; r < m; r++) {
					bj[r] = alpha * bj[r];
				}
			}
			const int i0 = ascending ? 0 : j + 1;
			const int i1 = ascending ? j : n;
			for (int i = i0; i < i1; i++) {
				// coef(i,j): op(A)(i,j), A(i,j) for ntrans, A(j,i) for trans
				const T aij = ntrans ? A[i + static_cast<std::size_t>(lda) * j] : A[j + static_cast<std::size_t>(lda) * i];
				if (aij == T(0)) {
					continue;
				}
				const T* bi = B + static_cast<std::size_t>(ldb) * i;
				for (int r = 0; r < m; r++) {
					bj[r] = bj[r] - aij * bi[r];
				}
			}
			if (nounit) {
				const T ajj = A[j + static_cast<std::size_t>(lda) * j];
				for (int r = 0; r < m; r++) {
					bj[r] = bj[r] / ajj;
				}
			}
		}
	}
}

// Only the uplo triangular part of C := alpha*op(A)*op(B) + beta*C (C: n x n, op(A): n x k,
// op(B): k x n). Corresponds to GEMMTR of reference BLAS (added in LAPACK 3.12.1).
template <typename T>
inline void tgemmtr(
	const char uplo, const char transa, const char transb,
	const int n, const int k,
	const T& alpha, const T* A, const int lda,
	const T* B, const int ldb,
	const T& beta, T* C, const int ldc
) {
	if (tblas_detail::double_route<T>::on) {
		tblas_detail::double_route<T>::gemmtr(uplo, transa, transb, n, k, alpha, A, lda, B, ldb, beta, C, ldc);
		return;
	}
	namespace det = tblas_detail;
	const bool upper = det::option_is(uplo, 'U');
	if (!upper && !det::option_is(uplo, 'L')) {
		det::tblas_error("tgemmtr: invalid uplo");
	}
	const bool ta = !det::option_is(transa, 'N');
	const bool tb = !det::option_is(transb, 'N');
	if (ta && !det::option_is(transa, 'T') && !det::option_is(transa, 'C')) {
		det::tblas_error("tgemmtr: invalid transa");
	}
	if (tb && !det::option_is(transb, 'T') && !det::option_is(transb, 'C')) {
		det::tblas_error("tgemmtr: invalid transb");
	}
	const int nrowa = ta ? k : n;
	const int nrowb = tb ? n : k;
	if (n < 0 || k < 0 || lda < std::max(1, nrowa) || ldb < std::max(1, nrowb) || ldc < std::max(1, n)) {
		det::tblas_error("tgemmtr: invalid argument");
	}
	if (n == 0 || ((alpha == T(0) || k == 0) && beta == T(1))) {
		return;
	}
	if (alpha == T(0) || k == 0) {
		det::scale_triangle(upper, n, beta, C, ldc);
		return;
	}
	const bool zero_beta = (beta == T(0));

	// dot form on the triangular part only: C(i,j) = alpha * sum_l opA(i,l)*opB(l,j) + beta*C(i,j)
	{ // capture exceptions thrown inside the OpenMP region
	std::atomic<bool> omp_caught(false);
	std::exception_ptr omp_eptr;
#if VCP_TBLAS_USE_OPENMP
#pragma omp parallel for schedule(static) if (det::use_parallel(1.0 * n * n * k))
#endif
	for (int j = 0; j < n; j++) {
		try {
		T* c = C + static_cast<std::size_t>(ldc) * j;
		const int i0 = upper ? 0 : j;
		const int i1 = upper ? j + 1 : n;
		for (int i = i0; i < i1; i++) {
			T temp = T(0);
			for (int l = 0; l < k; l++) {
				const T ail = ta ? A[l + static_cast<std::size_t>(lda) * i] : A[i + static_cast<std::size_t>(lda) * l];
				const T blj = tb ? B[j + static_cast<std::size_t>(ldb) * l] : B[l + static_cast<std::size_t>(ldb) * j];
				temp = ail * blj + temp;
			}
			if (zero_beta) {
				c[i] = alpha * temp;
			}
			else {
				c[i] = beta * c[i] + alpha * temp;
			}
		}
		}
		catch (...) {
			bool omp_expected = false;
			if (omp_caught.compare_exchange_strong(omp_expected, true)) omp_eptr = std::current_exception();
		}
	}
	if (omp_caught.load()) std::rethrow_exception(omp_eptr);
	} // end of the exception-capturing block
}

} // namespace vcp

#endif // TBLAS_TBLAS_LEVEL3_HPP
