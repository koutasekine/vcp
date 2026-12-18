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

#pragma once

#ifndef VBLAS_RDBLAS_COMMON_HPP
#define VBLAS_RDBLAS_COMMON_HPP

// Common foundation of rdblas (double BLAS with a specified rounding mode).
// - The convention of rounding_mode is the same as in rmatmul: 1 upward, -1 downward, otherwise to nearest
// - The rounding mode is changed in both "the calling thread and each OpenMP worker thread",
//   and after the computation each thread restores the mode it had before the computation
//   (RAII by RoundingGuard)
// - A routine that decides to use one thread does not enter a parallel region: its work runs on
//   the calling thread (vblas_omp_detail::run_team)

#include <algorithm>
#include <cfenv>
#include <cmath>
#include <cstddef>
#include <cstdlib>
#include <stdexcept>
#include <vcp/error.hpp>

#include "rdblas_omp.hpp"

#include "rmatmul_common.hpp"

#pragma STDC FENV_ACCESS ON

namespace vblas_rdblas_detail {

inline void rdblas_error(const char* message) {
#if defined(__cpp_exceptions) || defined(__EXCEPTIONS)
	vcp::throw_error<vcp::invalid_argument>(message);
#else
	(void)message;
	std::abort();
#endif
}

// rounding_mode: 1 upward, -1 downward, otherwise to nearest (the same convention as rmatmul)
inline int fe_rounding(const int rounding_mode) {
	if (rounding_mode == 1) {
		return FE_UPWARD;
	}
	if (rounding_mode == -1) {
		return FE_DOWNWARD;
	}
	return FE_TONEAREST;
}

// Saves the rounding mode of the current thread on construction and changes it to fe_mode, and
// restores the saved mode on destruction.
// The rounding mode is a per-thread state, so it is constructed by every thread that computes
// (in the body given to run_team): the save, change and restore are done for every worker thread.
class RoundingGuard {
public:
	explicit RoundingGuard(const int fe_mode) : previous_(vblas_rmatmul_common_detail::get_rounding_mode()) {
		vblas_rmatmul_common_detail::set_rounding_mode(fe_mode);
	}
	~RoundingGuard() {
		vblas_rmatmul_common_detail::reset_rounding_mode(previous_);
	}

private:
	int previous_;
	RoundingGuard(const RoundingGuard&);
	RoundingGuard& operator=(const RoundingGuard&);
};

// Comparison of a BLAS option character (the equivalent of lsame; target is passed in upper case)
inline bool option_is(const char option, const char target) {
	return option == target || option == target + ('a' - 'A');
}

// Leading index of a vector with increment incx (the BLAS convention for negative increments)
inline int vec_start(const int n, const int inc) {
	return inc > 0 ? 0 : (n - 1) * (-inc);
}

// Number of threads for O(N) ~ O(N^2) operations (limited according to the operation count flops)
inline int threads_for_flops(const double flops) {
	// one thread below 4e5 operations, then one more thread for every 4e5, up to the usable threads
	return vblas_rmatmul_common_detail::threads_for_copy(flops);
}

// The same, but not more than max_threads: the copies and the epilogue of a routine that also calls
// the product kernel use at most as many threads as the kernel, so that the team does not grow and
// shrink between the parallel regions of one call.
inline int threads_for_flops(const double flops, const int max_threads) {
	return std::max(1, std::min(threads_for_flops(flops), max_threads));
}

// C(m x n, with ldc) := beta*C. beta==0 is an exact zero fill (BLAS convention: C is not read),
// beta==1 does nothing. The multiplications are executed with the rounding of fe_mode.
inline void scale_matrix(const int m, const int n, const double beta, double* C, const int ldc, const int fe_mode) {
	if (m <= 0 || n <= 0 || beta == 1.0) {
		return;
	}
	const int threads = threads_for_flops(static_cast<double>(m) * n);
	if (beta == 0.0) {
		vblas_omp_detail::run_team(threads, [=](const int tid, const int nth) VBLAS_TEAM_BODY {
			long long j0, j1;
			vblas_omp_detail::static_range(n, tid, nth, j0, j1);
			for (int j = static_cast<int>(j0); j < static_cast<int>(j1); j++) {
				double* c = C + static_cast<std::size_t>(ldc) * j;
				for (int i = 0; i < m; i++) {
					c[i] = 0.0;
				}
			}
		});
		return;
	}
	vblas_omp_detail::run_team(threads, [=](const int tid, const int nth) VBLAS_TEAM_BODY {
		RoundingGuard guard(fe_mode);
		long long j0, j1;
		vblas_omp_detail::static_range(n, tid, nth, j0, j1);
		for (int j = static_cast<int>(j0); j < static_cast<int>(j1); j++) {
			double* c = C + static_cast<std::size_t>(ldc) * j;
			for (int i = 0; i < m; i++) {
				c[i] = beta * c[i];
			}
		}
	});
}

// C(m x n, with ldc) := alpha*T + beta*C. T is stored contiguously as m x n.
// Each entry is t1 = alpha*T(i,j) (1 rounding), C(i,j) = fma(beta, C(i,j), t1) (1 rounding), and
// all operations are executed with the rounding of fe_mode. When beta==0, C is not read (BLAS convention).
inline void apply_alpha_beta(
	const int m,
	const int n,
	const double alpha,
	const double* T,
	const double beta,
	double* C,
	const int ldc,
	const int fe_mode,
	const int max_threads
) {
	if (m <= 0 || n <= 0) {
		return;
	}
	const int threads = threads_for_flops(2.0 * m * n, max_threads);
	vblas_omp_detail::run_team(threads, [=](const int tid, const int nth) VBLAS_TEAM_BODY {
		RoundingGuard guard(fe_mode);
		long long j0, j1;
		vblas_omp_detail::static_range(n, tid, nth, j0, j1);
		for (int j = static_cast<int>(j0); j < static_cast<int>(j1); j++) {
			const double* t = T + static_cast<std::size_t>(m) * j;
			double* c = C + static_cast<std::size_t>(ldc) * j;
			if (beta == 0.0) {
				if (alpha == 1.0) {
					for (int i = 0; i < m; i++) {
						c[i] = t[i];
					}
				}
				else {
					for (int i = 0; i < m; i++) {
						c[i] = alpha * t[i];
					}
				}
			}
			else if (alpha == 1.0) {
				for (int i = 0; i < m; i++) {
					c[i] = std::fma(beta, c[i], t[i]);
				}
			}
			else {
				for (int i = 0; i < m; i++) {
					c[i] = std::fma(beta, c[i], alpha * t[i]);
				}
			}
		}
	});
}

// dst(m x n contiguous) := src(m x n, with ld). A copy without FP operations.
inline void pack_no_trans(const int m, const int n, const double* src, const int ld, double* dst, const int max_threads) {
	const int threads = threads_for_flops(static_cast<double>(m) * n, max_threads);
	vblas_omp_detail::run_team(threads, [=](const int tid, const int nth) VBLAS_TEAM_BODY {
		long long j0, j1;
		vblas_omp_detail::static_range(n, tid, nth, j0, j1);
		for (int j = static_cast<int>(j0); j < static_cast<int>(j1); j++) {
			const double* s = src + static_cast<std::size_t>(ld) * j;
			double* d = dst + static_cast<std::size_t>(m) * j;
			for (int i = 0; i < m; i++) {
				d[i] = s[i];
			}
		}
	});
}

// dst(m x n contiguous) := src(n x m, with ld)^T. A blocked transpose copy without FP operations.
inline void pack_trans(const int m, const int n, const double* src, const int ld, double* dst, const int max_threads) {
	const int TB = 64;
	const int jblocks = (n + TB - 1) / TB;
	const int iblocks = (m + TB - 1) / TB;
	const int threads = threads_for_flops(static_cast<double>(m) * n, max_threads);
	// The blocks (jb, ib) are numbered jb * iblocks + ib, and each thread takes a contiguous run of them.
	vblas_omp_detail::run_team(threads, [=](const int tid, const int nth) VBLAS_TEAM_BODY {
		long long b0, b1;
		vblas_omp_detail::static_range(static_cast<long long>(jblocks) * iblocks, tid, nth, b0, b1);
		for (long long b = b0; b < b1; b++) {
			const int jb = static_cast<int>(b / iblocks);
			const int ib = static_cast<int>(b % iblocks);
			const int j0 = jb * TB;
			const int i0 = ib * TB;
			const int j1 = std::min(n, j0 + TB);
			const int i1 = std::min(m, i0 + TB);
			for (int j = j0; j < j1; j++) {
				const double* s = src + j;
				double* d = dst + static_cast<std::size_t>(m) * j;
				for (int i = i0; i < i1; i++) {
					d[i] = s[static_cast<std::size_t>(ld) * i];
				}
			}
		}
	});
}

// Convert the current rounding mode to the rounding_mode of rdblas / rdlapack
// (FE_DOWNWARD -> -1, FE_UPWARD -> 1, otherwise -> 0)
inline int current_rounding_mode() {
	const int mode = vblas_rmatmul_common_detail::get_rounding_mode();
	if (mode == FE_DOWNWARD) {
		return -1;
	}
	if (mode == FE_UPWARD) {
		return 1;
	}
	return 0;
}

} // namespace vblas_rdblas_detail

#endif // VBLAS_RDBLAS_COMMON_HPP
