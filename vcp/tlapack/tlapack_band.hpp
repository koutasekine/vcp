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
// This file contains code derived from reference LAPACK 3.12.1
// (https://www.netlib.org/lapack/),
// Copyright (c) 1992-2023 The University of Tennessee and The University
//                         of Tennessee Research Foundation,
// Copyright (c) 2000-2023 The University of California Berkeley,
// Copyright (c) 2006-2023 The University of Colorado Denver.
// All rights reserved.
// Distributed under the modified BSD license; see vlapack/LICENSE_LAPACK.txt
// for the full license text, the list of conditions and the disclaimer.
// Modified by Kouta Sekine (2026): translated to C++, BLAS calls replaced by
// tblas, no rounding-mode control, workspace arguments removed.
// ----------------------------------------------------------------------------

#pragma once

#ifndef TLAPACK_TLAPACK_BAND_HPP
#define TLAPACK_TLAPACK_BAND_HPP

// Systems of linear equations with band matrices (template version).
// Ported from dgbtf2/dgbtrf/dgbtrs/dgbsv/
// dpbtf2/dpbtrf/dpbtrs/dpbsv of reference LAPACK 3.12.1.
// AB is in LAPACK band storage (dgb family: storage for LU with ldab >= 2*kl+ku+1).
// ipiv is 0-based.

#include "tlapack_sy.hpp"

namespace vcp {

// LU factorization of a band matrix (unblocked). ipiv is 0-based
template <typename T>
inline int tgbtf2(const int m, const int n, const int kl, const int ku,
	T* AB, const int ldab, int* ipiv) {
	if (tlapack_detail::double_route<T>::on) {
		return tlapack_detail::double_route<T>::gbtf2(m, n, kl, ku, AB, ldab, ipiv);
	}
	namespace detail = tlapack_detail;
	const int kv = ku + kl;
	if (m < 0 || n < 0 || kl < 0 || ku < 0 || ldab < kl + kv + 1) {
		detail::tlapack_error("tgbtf2: invalid argument");
	}
	if (m == 0 || n == 0) {
		return 0;
	}
	const std::size_t L = static_cast<std::size_t>(ldab);
	int info = 0;
	// Initialize the fill-in part to 0
	for (int j = ku + 2; j <= std::min(kv, n); j++) {
		for (int i = kv - j + 2; i <= kl; i++) {
			AB[(i - 1) + L * (j - 1)] = T(0);
		}
	}
	int ju = 1;
	for (int j = 1; j <= std::min(m, n); j++) {
		if (j + kv <= n) {
			for (int i = 1; i <= kl; i++) {
				AB[(i - 1) + L * (j + kv - 1)] = T(0);
			}
		}
		const int km = std::min(kl, m - j);
		const int jp = itamax(km + 1, AB + kv + L * (j - 1), 1) + 1;
		ipiv[j - 1] = (jp + j - 1) - 1; // 0-based
		if (AB[(kv + jp - 1) + L * (j - 1)] != T(0)) {
			ju = std::max(ju, std::min(j + ku + jp - 1, n));
			if (jp != 1) {
				tswap(ju - j + 1, AB + (kv + jp - 1) + L * (j - 1), ldab - 1,
					AB + kv + L * (j - 1), ldab - 1);
			}
			if (km > 0) {
				tscal(km, T(1) / AB[kv + L * (j - 1)], AB + (kv + 1) + L * (j - 1), 1);
				if (ju > j) {
					tger(km, ju - j, -T(1), AB + (kv + 1) + L * (j - 1), 1,
						AB + (kv - 1) + L * j, ldab - 1, AB + kv + L * j, ldab - 1);
				}
			}
		}
		else {
			if (info == 0) {
				info = j;
			}
		}
	}
	return info;
}

// LU factorization of a band matrix (blocked). ipiv is 0-based
template <typename T>
inline int tgbtrf(const int m, const int n, const int kl, const int ku,
	T* AB, const int ldab, int* ipiv) {
	if (tlapack_detail::double_route<T>::on) {
		return tlapack_detail::double_route<T>::gbtrf(m, n, kl, ku, AB, ldab, ipiv);
	}
	namespace detail = tlapack_detail;
	const int kv = ku + kl;
	if (m < 0 || n < 0 || kl < 0 || ku < 0 || ldab < kl + kv + 1) {
		detail::tlapack_error("tgbtrf: invalid argument");
	}
	if (m == 0 || n == 0) {
		return 0;
	}
	const std::size_t L = static_cast<std::size_t>(ldab);
	const int nbmax = 64;
	const int ldwork = nbmax + 1;
	int nb = std::min(detail::ilaenv(1, "GBTRF", m, n, kl, ku), nbmax);
	if (nb <= 1 || nb > kl) {
		return tgbtf2(m, n, kl, ku, AB, ldab, ipiv);
	}
	std::vector<T> work13(static_cast<std::size_t>(ldwork) * nbmax, T(0));
	std::vector<T> work31(static_cast<std::size_t>(ldwork) * nbmax, T(0));
	T* W13 = work13.data();
	T* W31 = work31.data();
	const std::size_t LW = static_cast<std::size_t>(ldwork);
	int info = 0;
	for (int j = ku + 2; j <= std::min(kv, n); j++) {
		for (int i = kv - j + 2; i <= kl; i++) {
			AB[(i - 1) + L * (j - 1)] = T(0);
		}
	}
	int ju = 1;
	for (int j = 1; j <= std::min(m, n); j += nb) {
		const int jb = std::min(nb, std::min(m, n) - j + 1);
		const int i2 = std::min(kl - jb, m - j - jb + 1);
		const int i3 = std::min(jb, m - j - kl + 1);
		// Factorization of the panel (pivots are applied separately within the band and to work31)
		for (int jj = j; jj <= j + jb - 1; jj++) {
			if (jj + kv <= n) {
				for (int i = 1; i <= kl; i++) {
					AB[(i - 1) + L * (jj + kv - 1)] = T(0);
				}
			}
			const int km = std::min(kl, m - jj);
			const int jp = itamax(km + 1, AB + kv + L * (jj - 1), 1) + 1;
			ipiv[jj - 1] = jp + jj - j; // temporarily 1-based within the block
			if (AB[(kv + jp - 1) + L * (jj - 1)] != T(0)) {
				ju = std::max(ju, std::min(jj + ku + jp - 1, n));
				if (jp != 1) {
					if (jp + jj - 1 < j + kl) {
						tswap(jb, AB + (kv + jj - j) + L * (j - 1), ldab - 1,
							AB + (kv + jp + jj - j - 1) + L * (j - 1), ldab - 1);
					}
					else {
						tswap(jj - j, AB + (kv + jj - j) + L * (j - 1), ldab - 1,
							W31 + (jp + jj - j - kl - 1), ldwork);
						tswap(j + jb - jj, AB + kv + L * (jj - 1), ldab - 1,
							AB + (kv + jp - 1) + L * (jj - 1), ldab - 1);
					}
				}
				tscal(km, T(1) / AB[kv + L * (jj - 1)], AB + (kv + 1) + L * (jj - 1), 1);
				const int jm = std::min(ju, j + jb - 1);
				if (jm > jj) {
					tger(km, jm - jj, -T(1), AB + (kv + 1) + L * (jj - 1), 1,
						AB + (kv - 1) + L * jj, ldab - 1, AB + kv + L * jj, ldab - 1);
				}
			}
			else {
				if (info == 0) {
					info = jj;
				}
			}
			const int nw = std::min(jj - j + 1, i3);
			if (nw > 0) {
				tcopy(nw, AB + (kv + kl - jj + j) + L * (jj - 1), 1, W31 + LW * (jj - j), 1);
			}
		}
		if (j + jb <= n) {
			const int j2 = std::min(ju - j + 1, kv) - jb;
			const int j3 = std::max(0, ju - j - kv + 1);
			// Apply the pivots within the block to A12 (within the band) (ipiv becomes 0-based relative to the block)
			{
				std::vector<int> piv0(static_cast<std::size_t>(jb));
				for (int i = 0; i < jb; i++) {
					piv0[i] = ipiv[j - 1 + i] - 1;
				}
				tlaswp(j2, AB + (kv - jb) + L * (j + jb - 1), ldab - 1, 0, jb, piv0.data(), 1);
			}
			for (int i = j; i <= j + jb - 1; i++) {
				ipiv[i - 1] = (ipiv[i - 1] + j - 1) - 1; // to 0-based global
			}
			const int k2 = j - 1 + jb + j2;
			for (int i = 1; i <= j3; i++) {
				const int jj = k2 + i;
				for (int ii = j + i - 1; ii <= j + jb - 1; ii++) {
					const int ip = ipiv[ii - 1] + 1; // 1-based
					if (ip != ii) {
						const T temp = AB[(kv + ii - jj) + L * (jj - 1)];
						AB[(kv + ii - jj) + L * (jj - 1)] = AB[(kv + ip - jj) + L * (jj - 1)];
						AB[(kv + ip - jj) + L * (jj - 1)] = temp;
					}
				}
			}
			if (j2 > 0) {
				ttrsm('L', 'L', 'N', 'U', jb, j2, T(1), AB + kv + L * (j - 1), ldab - 1,
					AB + (kv - jb) + L * (j + jb - 1), ldab - 1);
				if (i2 > 0) {
					tgemm('N', 'N', i2, j2, jb, -T(1), AB + (kv + jb) + L * (j - 1), ldab - 1,
						AB + (kv - jb) + L * (j + jb - 1), ldab - 1, T(1),
						AB + kv + L * (j + jb - 1), ldab - 1);
				}
				if (i3 > 0) {
					tgemm('N', 'N', i3, j2, jb, -T(1), W31, ldwork,
						AB + (kv - jb) + L * (j + jb - 1), ldab - 1, T(1),
						AB + (kv + kl - jb) + L * (j + jb - 1), ldab - 1);
				}
			}
			if (j3 > 0) {
				for (int jj = 1; jj <= j3; jj++) {
					for (int ii = jj; ii <= jb; ii++) {
						W13[(ii - 1) + LW * (jj - 1)] = AB[(ii - jj) + L * (jj + j + kv - 2)];
					}
				}
				ttrsm('L', 'L', 'N', 'U', jb, j3, T(1), AB + kv + L * (j - 1), ldab - 1,
					W13, ldwork);
				if (i2 > 0) {
					tgemm('N', 'N', i2, j3, jb, -T(1), AB + (kv + jb) + L * (j - 1), ldab - 1,
						W13, ldwork, T(1), AB + jb + L * (j + kv - 1), ldab - 1);
				}
				if (i3 > 0) {
					tgemm('N', 'N', i3, j3, jb, -T(1), W31, ldwork, W13, ldwork, T(1),
						AB + kl + L * (j + kv - 1), ldab - 1);
				}
				for (int jj = 1; jj <= j3; jj++) {
					for (int ii = jj; ii <= jb; ii++) {
						AB[(ii - jj) + L * (jj + j + kv - 2)] = W13[(ii - 1) + LW * (jj - 1)];
					}
				}
			}
		}
		else {
			for (int i = j; i <= j + jb - 1; i++) {
				ipiv[i - 1] = (ipiv[i - 1] + j - 1) - 1; // to 0-based global
			}
		}
		// Undo the swaps of the part saved to work31 within the panel so that they fit the band structure
		for (int jj = j + jb - 1; jj >= j; jj--) {
			const int jp = (ipiv[jj - 1] + 1) - jj + 1; // 1-based relative
			if (jp != 1) {
				if (jp + jj - 1 < j + kl) {
					tswap(jj - j, AB + (kv + jj - j) + L * (j - 1), ldab - 1,
						AB + (kv + jp + jj - j - 1) + L * (j - 1), ldab - 1);
				}
				else {
					tswap(jj - j, AB + (kv + jj - j) + L * (j - 1), ldab - 1,
						W31 + (jp + jj - j - kl - 1), ldwork);
				}
			}
			const int nw = std::min(i3, jj - j + 1);
			if (nw > 0) {
				tcopy(nw, W31 + LW * (jj - j), 1, AB + (kv + kl - jj + j) + L * (jj - 1), 1);
			}
		}
	}
	return info;
}

// Solve a system of linear equations using the LU factorization of a band matrix (ipiv is 0-based)
template <typename T>
inline int tgbtrs(const char trans, const int n, const int kl, const int ku, const int nrhs,
	const T* AB, const int ldab, const int* ipiv, T* B, const int ldb) {
	if (tlapack_detail::double_route<T>::on) {
		return tlapack_detail::double_route<T>::gbtrs(trans, n, kl, ku, nrhs, AB, ldab, ipiv, B, ldb);
	}
	namespace detail = tlapack_detail;
	const bool notran = detail::option_is(trans, 'N');
	if (!notran && !detail::option_is(trans, 'T') && !detail::option_is(trans, 'C')) {
		detail::tlapack_error("tgbtrs: invalid trans");
	}
	if (n < 0 || kl < 0 || ku < 0 || nrhs < 0 || ldab < 2 * kl + ku + 1 || ldb < std::max(1, n)) {
		detail::tlapack_error("tgbtrs: invalid argument");
	}
	if (n == 0 || nrhs == 0) {
		return 0;
	}
	const std::size_t L = static_cast<std::size_t>(ldab);
	const std::size_t LB = static_cast<std::size_t>(ldb);
	const int kd = ku + kl + 1;
	const bool lnoti = kl > 0;
	if (notran) {
		if (lnoti) {
			for (int j = 1; j <= n - 1; j++) {
				const int lm = std::min(kl, n - j);
				const int l = ipiv[j - 1] + 1; // 1-based
				if (l != j) {
					tswap(nrhs, B + (l - 1), ldb, B + (j - 1), ldb);
				}
				tger(lm, nrhs, -T(1), AB + kd + L * (j - 1), 1, B + (j - 1), ldb, B + j, ldb);
			}
		}
		for (int i = 1; i <= nrhs; i++) {
			ttbsv('U', 'N', 'N', n, kl + ku, AB, ldab, B + LB * (i - 1), 1);
		}
	}
	else {
		for (int i = 1; i <= nrhs; i++) {
			ttbsv('U', 'T', 'N', n, kl + ku, AB, ldab, B + LB * (i - 1), 1);
		}
		if (lnoti) {
			for (int j = n - 1; j >= 1; j--) {
				const int lm = std::min(kl, n - j);
				tgemv('T', lm, nrhs, -T(1), B + j, ldb, AB + kd + L * (j - 1), 1,
					T(1), B + (j - 1), ldb);
				const int l = ipiv[j - 1] + 1;
				if (l != j) {
					tswap(nrhs, B + (l - 1), ldb, B + (j - 1), ldb);
				}
			}
		}
	}
	return 0;
}

// Solve the band system of linear equations A*X = B (driver). ipiv is 0-based
template <typename T>
inline int tgbsv(const int n, const int kl, const int ku, const int nrhs,
	T* AB, const int ldab, int* ipiv, T* B, const int ldb) {
	if (tlapack_detail::double_route<T>::on) {
		return tlapack_detail::double_route<T>::gbsv(n, kl, ku, nrhs, AB, ldab, ipiv, B, ldb);
	}
	namespace detail = tlapack_detail;
	if (n < 0 || kl < 0 || ku < 0 || nrhs < 0 || ldab < 2 * kl + ku + 1 || ldb < std::max(1, n)) {
		detail::tlapack_error("tgbsv: invalid argument");
	}
	const int info = tgbtrf(n, n, kl, ku, AB, ldab, ipiv);
	if (info == 0) {
		tgbtrs('N', n, kl, ku, nrhs, AB, ldab, ipiv, B, ldb);
	}
	return info;
}

// Cholesky factorization of a symmetric positive definite band matrix (unblocked)
template <typename T>
inline int tpbtf2(const char uplo, const int n, const int kd, T* AB, const int ldab) {
	if (tlapack_detail::double_route<T>::on) {
		return tlapack_detail::double_route<T>::pbtf2(uplo, n, kd, AB, ldab);
	}
	namespace detail = tlapack_detail;
	const bool upper = detail::option_is(uplo, 'U');
	if (!upper && !detail::option_is(uplo, 'L')) {
		detail::tlapack_error("tpbtf2: invalid uplo");
	}
	if (n < 0 || kd < 0 || ldab < kd + 1) {
		detail::tlapack_error("tpbtf2: invalid argument");
	}
	if (n == 0) {
		return 0;
	}
	const std::size_t L = static_cast<std::size_t>(ldab);
	const int kld = std::max(1, ldab - 1);
	if (upper) {
		for (int j = 1; j <= n; j++) {
			T ajj = AB[kd + L * (j - 1)];
			if (ajj <= T(0)) {
				return j;
			}
			ajj = tlapack_detail::tsqrt(ajj);
			AB[kd + L * (j - 1)] = ajj;
			const int kn = std::min(kd, n - j);
			if (kn > 0) {
				tscal(kn, T(1) / ajj, AB + (kd - 1) + L * j, kld);
				tsyr('U', kn, -T(1), AB + (kd - 1) + L * j, kld, AB + kd + L * j, kld);
			}
		}
	}
	else {
		for (int j = 1; j <= n; j++) {
			T ajj = AB[L * (j - 1)];
			if (ajj <= T(0)) {
				return j;
			}
			ajj = tlapack_detail::tsqrt(ajj);
			AB[L * (j - 1)] = ajj;
			const int kn = std::min(kd, n - j);
			if (kn > 0) {
				tscal(kn, T(1) / ajj, AB + 1 + L * (j - 1), 1);
				tsyr('L', kn, -T(1), AB + 1 + L * (j - 1), 1, AB + L * j, kld);
			}
		}
	}
	return 0;
}

// Cholesky factorization of a symmetric positive definite band matrix (blocked)
template <typename T>
inline int tpbtrf(const char uplo, const int n, const int kd, T* AB, const int ldab) {
	if (tlapack_detail::double_route<T>::on) {
		return tlapack_detail::double_route<T>::pbtrf(uplo, n, kd, AB, ldab);
	}
	namespace detail = tlapack_detail;
	const bool upper = detail::option_is(uplo, 'U');
	if (!upper && !detail::option_is(uplo, 'L')) {
		detail::tlapack_error("tpbtrf: invalid uplo");
	}
	if (n < 0 || kd < 0 || ldab < kd + 1) {
		detail::tlapack_error("tpbtrf: invalid argument");
	}
	if (n == 0) {
		return 0;
	}
	const std::size_t L = static_cast<std::size_t>(ldab);
	const int nbmax = 32;
	const int ldwork = nbmax + 1;
	int nb = std::min(detail::ilaenv(1, "PBTRF", n, kd, -1, -1), nbmax);
	if (nb <= 1 || nb > kd) {
		return tpbtf2(uplo, n, kd, AB, ldab);
	}
	std::vector<T> work(static_cast<std::size_t>(ldwork) * nbmax, T(0));
	T* W = work.data();
	const std::size_t LW = static_cast<std::size_t>(ldwork);
	if (upper) {
		for (int i = 1; i <= n; i += nb) {
			const int ib = std::min(nb, n - i + 1);
			const int ii = tpotf2('U', ib, AB + kd + L * (i - 1), ldab - 1);
			if (ii != 0) {
				return i + ii - 1;
			}
			if (i + ib <= n) {
				const int i2 = std::min(kd - ib, n - i - ib + 1);
				const int i3 = std::min(ib, n - i - kd + 1);
				if (i2 > 0) {
					ttrsm('L', 'U', 'T', 'N', ib, i2, T(1), AB + kd + L * (i - 1), ldab - 1,
						AB + (kd - ib) + L * (i + ib - 1), ldab - 1);
					tsyrk('U', 'T', i2, ib, -T(1), AB + (kd - ib) + L * (i + ib - 1), ldab - 1,
						T(1), AB + kd + L * (i + ib - 1), ldab - 1);
				}
				if (i3 > 0) {
					for (int jj = 1; jj <= i3; jj++) {
						for (int iii = jj; iii <= ib; iii++) {
							W[(iii - 1) + LW * (jj - 1)] = AB[(iii - jj) + L * (jj + i + kd - 2)];
						}
					}
					ttrsm('L', 'U', 'T', 'N', ib, i3, T(1), AB + kd + L * (i - 1), ldab - 1,
						W, ldwork);
					if (i2 > 0) {
						tgemm('T', 'N', i2, i3, ib, -T(1), AB + (kd - ib) + L * (i + ib - 1), ldab - 1,
							W, ldwork, T(1), AB + ib + L * (i + kd - 1), ldab - 1);
					}
					tsyrk('U', 'T', i3, ib, -T(1), W, ldwork, T(1), AB + kd + L * (i + kd - 1), ldab - 1);
					for (int jj = 1; jj <= i3; jj++) {
						for (int iii = jj; iii <= ib; iii++) {
							AB[(iii - jj) + L * (jj + i + kd - 2)] = W[(iii - 1) + LW * (jj - 1)];
						}
					}
				}
			}
		}
	}
	else {
		for (int i = 1; i <= n; i += nb) {
			const int ib = std::min(nb, n - i + 1);
			const int ii = tpotf2('L', ib, AB + L * (i - 1), ldab - 1);
			if (ii != 0) {
				return i + ii - 1;
			}
			if (i + ib <= n) {
				const int i2 = std::min(kd - ib, n - i - ib + 1);
				const int i3 = std::min(ib, n - i - kd + 1);
				if (i2 > 0) {
					ttrsm('R', 'L', 'T', 'N', i2, ib, T(1), AB + L * (i - 1), ldab - 1,
						AB + ib + L * (i - 1), ldab - 1);
					tsyrk('L', 'N', i2, ib, -T(1), AB + ib + L * (i - 1), ldab - 1,
						T(1), AB + L * (i + ib - 1), ldab - 1);
				}
				if (i3 > 0) {
					for (int jj = 1; jj <= ib; jj++) {
						for (int iii = 1; iii <= std::min(jj, i3); iii++) {
							W[(iii - 1) + LW * (jj - 1)] = AB[(kd - jj + iii) + L * (jj + i - 2)];
						}
					}
					ttrsm('R', 'L', 'T', 'N', i3, ib, T(1), AB + L * (i - 1), ldab - 1,
						W, ldwork);
					if (i2 > 0) {
						tgemm('N', 'T', i3, i2, ib, -T(1), W, ldwork, AB + ib + L * (i - 1), ldab - 1,
							T(1), AB + (kd - ib) + L * (i + ib - 1), ldab - 1);
					}
					tsyrk('L', 'N', i3, ib, -T(1), W, ldwork, T(1), AB + L * (i + kd - 1), ldab - 1);
					for (int jj = 1; jj <= ib; jj++) {
						for (int iii = 1; iii <= std::min(jj, i3); iii++) {
							AB[(kd - jj + iii) + L * (jj + i - 2)] = W[(iii - 1) + LW * (jj - 1)];
						}
					}
				}
			}
		}
	}
	return 0;
}

// Solve using the Cholesky factorization of a symmetric positive definite band matrix
template <typename T>
inline int tpbtrs(const char uplo, const int n, const int kd, const int nrhs,
	const T* AB, const int ldab, T* B, const int ldb) {
	if (tlapack_detail::double_route<T>::on) {
		return tlapack_detail::double_route<T>::pbtrs(uplo, n, kd, nrhs, AB, ldab, B, ldb);
	}
	namespace detail = tlapack_detail;
	const bool upper = detail::option_is(uplo, 'U');
	if (!upper && !detail::option_is(uplo, 'L')) {
		detail::tlapack_error("tpbtrs: invalid uplo");
	}
	if (n < 0 || kd < 0 || nrhs < 0 || ldab < kd + 1 || ldb < std::max(1, n)) {
		detail::tlapack_error("tpbtrs: invalid argument");
	}
	if (n == 0 || nrhs == 0) {
		return 0;
	}
	const std::size_t LB = static_cast<std::size_t>(ldb);
	for (int j = 0; j < nrhs; j++) {
		if (upper) {
			ttbsv('U', 'T', 'N', n, kd, AB, ldab, B + LB * j, 1);
			ttbsv('U', 'N', 'N', n, kd, AB, ldab, B + LB * j, 1);
		}
		else {
			ttbsv('L', 'N', 'N', n, kd, AB, ldab, B + LB * j, 1);
			ttbsv('L', 'T', 'N', n, kd, AB, ldab, B + LB * j, 1);
		}
	}
	return 0;
}

// Solve the symmetric positive definite band system of linear equations A*X = B (driver)
template <typename T>
inline int tpbsv(const char uplo, const int n, const int kd, const int nrhs,
	T* AB, const int ldab, T* B, const int ldb) {
	if (tlapack_detail::double_route<T>::on) {
		return tlapack_detail::double_route<T>::pbsv(uplo, n, kd, nrhs, AB, ldab, B, ldb);
	}
	namespace detail = tlapack_detail;
	if (!detail::option_is(uplo, 'U') && !detail::option_is(uplo, 'L')) {
		detail::tlapack_error("tpbsv: invalid uplo");
	}
	if (n < 0 || kd < 0 || nrhs < 0 || ldab < kd + 1 || ldb < std::max(1, n)) {
		detail::tlapack_error("tpbsv: invalid argument");
	}
	const int info = tpbtrf(uplo, n, kd, AB, ldab);
	if (info == 0) {
		tpbtrs(uplo, n, kd, nrhs, AB, ldab, B, ldb);
	}
	return info;
}

} // namespace vcp

#endif // TLAPACK_TLAPACK_BAND_HPP
