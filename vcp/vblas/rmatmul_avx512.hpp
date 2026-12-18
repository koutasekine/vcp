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

#ifndef VBLAS_RMATMUL_AVX512_HPP
#define VBLAS_RMATMUL_AVX512_HPP

#include <algorithm>
#include <cfenv>
#include <cstddef>
#include <cstdlib>
#include <fstream>
#include <memory>
#include <string>
#include <vector>

#include <immintrin.h>
#include "rdblas_omp.hpp"

#include "rmatmul_common.hpp"

namespace vblas_rmatmul_avx512_detail {

constexpr int VEC = 8;
constexpr int MR = 16;
constexpr int NR = 4;
constexpr int MR_CHUNKS = MR / VEC;

namespace common = vblas_rmatmul_common_detail;

using common::CpuInfo;
using common::Blocking;
using common::ParallelMode;
using common::PARALLEL_2D;
using common::PARALLEL_M_ONLY;
using common::ceil_div;
using common::round_up_to;
using common::round_down_to;
using common::cpu_info;
using common::limited_threads;
using common::set_rounding_mode;
using common::get_rounding_mode;
using common::reset_rounding_mode;

// The blocking decision is delegated to the common implementation in rmatmul_common.hpp.
inline Blocking select_blocking(const int m, const int n, const int k) {
	return common::select_blocking<MR, NR>(m, n, k);
}

inline __mmask8 row_mask(const int rows) {
	if (rows <= 0) {
		return static_cast<__mmask8>(0);
	}
	if (rows >= VEC) {
		return static_cast<__mmask8>(0xff);
	}
	return static_cast<__mmask8>((1u << rows) - 1u);
}

// The micro-panel packing is delegated to the common implementation in rmatmul_common.hpp.
inline void pack_a_micro(const int m, const int mb, const int pb, const double* A, double* packed) {
	common::pack_a_micro<MR>(m, mb, pb, A, packed);
}

inline void pack_b_micro_range(const int n, const int pb, const int nb, const double* B, double* packed, const int jp_begin, const int jp_end) {
	common::pack_b_micro_range<NR>(n, pb, nb, B, packed, jp_begin, jp_end);
}

template<int ROUNDING>
inline void kernel_mrx4(
	const int pb,
	const double* A,
	const int lda,
	const double* B,
	const int ldb,
	double* CU,
	const int ldc,
	const bool init_zero
) {
	const __m512d zero = _mm512_setzero_pd();
	__m512d cu0l = init_zero ? zero : _mm512_loadu_pd(CU + static_cast<std::size_t>(ldc) * 0);
	__m512d cu0h = init_zero ? zero : _mm512_loadu_pd(CU + static_cast<std::size_t>(ldc) * 0 + VEC);
	__m512d cu1l = init_zero ? zero : _mm512_loadu_pd(CU + static_cast<std::size_t>(ldc) * 1);
	__m512d cu1h = init_zero ? zero : _mm512_loadu_pd(CU + static_cast<std::size_t>(ldc) * 1 + VEC);
	__m512d cu2l = init_zero ? zero : _mm512_loadu_pd(CU + static_cast<std::size_t>(ldc) * 2);
	__m512d cu2h = init_zero ? zero : _mm512_loadu_pd(CU + static_cast<std::size_t>(ldc) * 2 + VEC);
	__m512d cu3l = init_zero ? zero : _mm512_loadu_pd(CU + static_cast<std::size_t>(ldc) * 3);
	__m512d cu3h = init_zero ? zero : _mm512_loadu_pd(CU + static_cast<std::size_t>(ldc) * 3 + VEC);

	for (int p = 0; p < pb; p++) {
		const double* ap = A + static_cast<std::size_t>(p) * lda;
		const __m512d a0 = _mm512_loadu_pd(ap);
		const __m512d a1 = _mm512_loadu_pd(ap + VEC);
		const __m512d b0 = _mm512_set1_pd(B[p + static_cast<std::size_t>(ldb) * 0]);
		const __m512d b1 = _mm512_set1_pd(B[p + static_cast<std::size_t>(ldb) * 1]);
		const __m512d b2 = _mm512_set1_pd(B[p + static_cast<std::size_t>(ldb) * 2]);
		const __m512d b3 = _mm512_set1_pd(B[p + static_cast<std::size_t>(ldb) * 3]);

		cu0l = _mm512_fmadd_round_pd(a0, b0, cu0l, ROUNDING);
		cu0h = _mm512_fmadd_round_pd(a1, b0, cu0h, ROUNDING);
		cu1l = _mm512_fmadd_round_pd(a0, b1, cu1l, ROUNDING);
		cu1h = _mm512_fmadd_round_pd(a1, b1, cu1h, ROUNDING);
		cu2l = _mm512_fmadd_round_pd(a0, b2, cu2l, ROUNDING);
		cu2h = _mm512_fmadd_round_pd(a1, b2, cu2h, ROUNDING);
		cu3l = _mm512_fmadd_round_pd(a0, b3, cu3l, ROUNDING);
		cu3h = _mm512_fmadd_round_pd(a1, b3, cu3h, ROUNDING);
	}

	_mm512_storeu_pd(CU + static_cast<std::size_t>(ldc) * 0, cu0l);
	_mm512_storeu_pd(CU + static_cast<std::size_t>(ldc) * 0 + VEC, cu0h);
	_mm512_storeu_pd(CU + static_cast<std::size_t>(ldc) * 1, cu1l);
	_mm512_storeu_pd(CU + static_cast<std::size_t>(ldc) * 1 + VEC, cu1h);
	_mm512_storeu_pd(CU + static_cast<std::size_t>(ldc) * 2, cu2l);
	_mm512_storeu_pd(CU + static_cast<std::size_t>(ldc) * 2 + VEC, cu2h);
	_mm512_storeu_pd(CU + static_cast<std::size_t>(ldc) * 3, cu3l);
	_mm512_storeu_pd(CU + static_cast<std::size_t>(ldc) * 3 + VEC, cu3h);
}

template<int ROUNDING>
inline void kernel_mrx4_masked(
	const int pb,
	const int mr,
	const int nr,
	const double* A,
	const int lda,
	const double* B,
	const int ldb,
	double* CU,
	const int ldc,
	const bool init_zero
) {
	const __m512d zero = _mm512_setzero_pd();
	__m512d cu[NR][MR_CHUNKS];
	__mmask8 mask[MR_CHUNKS];

	for (int r = 0; r < MR_CHUNKS; r++) {
		mask[r] = row_mask(std::min(VEC, std::max(0, mr - VEC * r)));
	}

	for (int j = 0; j < nr; j++) {
		for (int r = 0; r < MR_CHUNKS; r++) {
			cu[j][r] = init_zero ? zero : _mm512_maskz_loadu_pd(mask[r], CU + static_cast<std::size_t>(ldc) * j + VEC * r);
		}
	}

	for (int p = 0; p < pb; p++) {
		const double* ap = A + static_cast<std::size_t>(p) * lda;
		__m512d a[MR_CHUNKS];
		for (int r = 0; r < MR_CHUNKS; r++) {
			a[r] = _mm512_maskz_loadu_pd(mask[r], ap + VEC * r);
		}
		for (int j = 0; j < nr; j++) {
			const __m512d b = _mm512_set1_pd(B[p + static_cast<std::size_t>(ldb) * j]);
			for (int r = 0; r < MR_CHUNKS; r++) {
				cu[j][r] = _mm512_fmadd_round_pd(a[r], b, cu[j][r], ROUNDING);
			}
		}
	}

	for (int j = 0; j < nr; j++) {
		for (int r = 0; r < MR_CHUNKS; r++) {
			_mm512_mask_storeu_pd(CU + static_cast<std::size_t>(ldc) * j + VEC * r, mask[r], cu[j][r]);
		}
	}
}

// kernel for packed micro-panels: fully contiguous access, A with stride MR and B with stride NR
template<int ROUNDING>
inline void kernel_packed_mrx4(
	const int pb,
	const double* A,
	const double* B,
	double* CU,
	const int ldc,
	const bool init_zero
) {
	const __m512d zero = _mm512_setzero_pd();
	__m512d cu0l = init_zero ? zero : _mm512_loadu_pd(CU + static_cast<std::size_t>(ldc) * 0);
	__m512d cu0h = init_zero ? zero : _mm512_loadu_pd(CU + static_cast<std::size_t>(ldc) * 0 + VEC);
	__m512d cu1l = init_zero ? zero : _mm512_loadu_pd(CU + static_cast<std::size_t>(ldc) * 1);
	__m512d cu1h = init_zero ? zero : _mm512_loadu_pd(CU + static_cast<std::size_t>(ldc) * 1 + VEC);
	__m512d cu2l = init_zero ? zero : _mm512_loadu_pd(CU + static_cast<std::size_t>(ldc) * 2);
	__m512d cu2h = init_zero ? zero : _mm512_loadu_pd(CU + static_cast<std::size_t>(ldc) * 2 + VEC);
	__m512d cu3l = init_zero ? zero : _mm512_loadu_pd(CU + static_cast<std::size_t>(ldc) * 3);
	__m512d cu3h = init_zero ? zero : _mm512_loadu_pd(CU + static_cast<std::size_t>(ldc) * 3 + VEC);

	for (int p = 0; p < pb; p++) {
		const __m512d a0 = _mm512_loadu_pd(A);
		const __m512d a1 = _mm512_loadu_pd(A + VEC);
		const __m512d b0 = _mm512_set1_pd(B[0]);
		const __m512d b1 = _mm512_set1_pd(B[1]);
		const __m512d b2 = _mm512_set1_pd(B[2]);
		const __m512d b3 = _mm512_set1_pd(B[3]);

		cu0l = _mm512_fmadd_round_pd(a0, b0, cu0l, ROUNDING);
		cu0h = _mm512_fmadd_round_pd(a1, b0, cu0h, ROUNDING);
		cu1l = _mm512_fmadd_round_pd(a0, b1, cu1l, ROUNDING);
		cu1h = _mm512_fmadd_round_pd(a1, b1, cu1h, ROUNDING);
		cu2l = _mm512_fmadd_round_pd(a0, b2, cu2l, ROUNDING);
		cu2h = _mm512_fmadd_round_pd(a1, b2, cu2h, ROUNDING);
		cu3l = _mm512_fmadd_round_pd(a0, b3, cu3l, ROUNDING);
		cu3h = _mm512_fmadd_round_pd(a1, b3, cu3h, ROUNDING);

		A += MR;
		B += NR;
	}

	_mm512_storeu_pd(CU + static_cast<std::size_t>(ldc) * 0, cu0l);
	_mm512_storeu_pd(CU + static_cast<std::size_t>(ldc) * 0 + VEC, cu0h);
	_mm512_storeu_pd(CU + static_cast<std::size_t>(ldc) * 1, cu1l);
	_mm512_storeu_pd(CU + static_cast<std::size_t>(ldc) * 1 + VEC, cu1h);
	_mm512_storeu_pd(CU + static_cast<std::size_t>(ldc) * 2, cu2l);
	_mm512_storeu_pd(CU + static_cast<std::size_t>(ldc) * 2 + VEC, cu2h);
	_mm512_storeu_pd(CU + static_cast<std::size_t>(ldc) * 3, cu3l);
	_mm512_storeu_pd(CU + static_cast<std::size_t>(ldc) * 3 + VEC, cu3h);
}

// For edge tiles: the leftover rows of A and the leftover columns of B are already zero-padded at pack time, so
// the loads are always done at full width and only the load/store of CU is masked.
// A zero operand of fma does not change the result (it is exactly the identity), so the computed result is unchanged.
template<int ROUNDING>
inline void kernel_packed_mrx4_masked(
	const int pb,
	const int mr,
	const int nr,
	const double* A,
	const double* B,
	double* CU,
	const int ldc,
	const bool init_zero
) {
	const __m512d zero = _mm512_setzero_pd();
	__m512d cu[NR][MR_CHUNKS];
	__mmask8 mask[MR_CHUNKS];

	for (int r = 0; r < MR_CHUNKS; r++) {
		mask[r] = row_mask(std::min(VEC, std::max(0, mr - VEC * r)));
	}

	for (int j = 0; j < NR; j++) {
		for (int r = 0; r < MR_CHUNKS; r++) {
			cu[j][r] = (init_zero || j >= nr) ? zero : _mm512_maskz_loadu_pd(mask[r], CU + static_cast<std::size_t>(ldc) * j + VEC * r);
		}
	}

	for (int p = 0; p < pb; p++) {
		__m512d a[MR_CHUNKS];
		for (int r = 0; r < MR_CHUNKS; r++) {
			a[r] = _mm512_loadu_pd(A + VEC * r);
		}
		for (int j = 0; j < NR; j++) {
			const __m512d b = _mm512_set1_pd(B[j]);
			for (int r = 0; r < MR_CHUNKS; r++) {
				cu[j][r] = _mm512_fmadd_round_pd(a[r], b, cu[j][r], ROUNDING);
			}
		}
		A += MR;
		B += NR;
	}

	for (int j = 0; j < nr; j++) {
		for (int r = 0; r < MR_CHUNKS; r++) {
			_mm512_mask_storeu_pd(CU + static_cast<std::size_t>(ldc) * j + VEC * r, mask[r], cu[j][r]);
		}
	}
}

template<int ROUNDING>
inline void compute_packed_ic_block(
	const int m,
	const int pb,
	const int ng,
	const int ic,
	const int pc,
	const int jcg,
	const Blocking& blocking,
	const double* A,
	const double* packed_b,
	double* packed_a,
	double* CU,
	const bool init_zero
) {
	const int mb = std::min(blocking.mc, m - ic);
	pack_a_micro(m, mb, pb, A + ic + static_cast<std::size_t>(m) * pc, packed_a);

	for (int jc_offset = 0; jc_offset < ng; jc_offset += blocking.column_tile) {
		const int nb = std::min(blocking.column_tile, ng - jc_offset);
		for (int jr = 0; jr < nb; jr += NR) {
			const int nr = std::min(NR, nb - jr);
			const double* bp = packed_b + static_cast<std::size_t>((jc_offset + jr) / NR) * pb * NR;
			for (int ir = 0; ir < mb; ir += MR) {
				const int mr = std::min(MR, mb - ir);
				const double* ap = packed_a + static_cast<std::size_t>(ir / MR) * MR * pb;
				double* cup = CU + (ic + ir) + static_cast<std::size_t>(m) * (jcg + jc_offset + jr);
				if (mr == MR && nr == NR) {
					kernel_packed_mrx4<ROUNDING>(pb, ap, bp, cup, m, init_zero);
				}
				else {
					kernel_packed_mrx4_masked<ROUNDING>(pb, mr, nr, ap, bp, cup, m, init_zero);
				}
			}
		}
	}
}

template<int ROUNDING>
inline void compute_packed_ic_column_tile(
	const int m,
	const int pb,
	const int nb,
	const int ic,
	const int pc,
	const int j_base,
	const Blocking& blocking,
	const double* A,
	const double* packed_b_tile,
	double* packed_a,
	double* CU,
	const bool init_zero
) {
	const int mb = std::min(blocking.mc, m - ic);
	pack_a_micro(m, mb, pb, A + ic + static_cast<std::size_t>(m) * pc, packed_a);

	for (int jr = 0; jr < nb; jr += NR) {
		const int nr = std::min(NR, nb - jr);
		const double* bp = packed_b_tile + static_cast<std::size_t>(jr / NR) * pb * NR;
		for (int ir = 0; ir < mb; ir += MR) {
			const int mr = std::min(MR, mb - ir);
			const double* ap = packed_a + static_cast<std::size_t>(ir / MR) * MR * pb;
			double* cup = CU + (ic + ir) + static_cast<std::size_t>(m) * (j_base + jr);
			if (mr == MR && nr == NR) {
				kernel_packed_mrx4<ROUNDING>(pb, ap, bp, cup, m, init_zero);
			}
			else {
				kernel_packed_mrx4_masked<ROUNDING>(pb, mr, nr, ap, bp, cup, m, init_zero);
			}
		}
	}
}

inline void zero_output(const int m, const int k, double* CU, const int threads) {
	const long long size = static_cast<long long>(m) * k;
	vblas_omp_detail::run_team(threads, [=](const int tid, const int nth) VBLAS_TEAM_BODY {
		long long i0, i1;
		vblas_omp_detail::static_range(size, tid, nth, i0, i1);
		for (long long i = i0; i < i1; i++) {
			CU[i] = 0.0;
		}
	});
}

template<int ROUNDING>
inline void rmatmul_direct_avx512(const int m, const int n, const int k, const double* A, const double* B, double* CU, const Blocking& blocking) {
	// The tiles (jr, ir) are numbered (jr / NR) * m_tiles + ir / MR (jr outer, ir inner), and
	// each thread takes a contiguous run of them.
	const int m_tiles = ceil_div(m, MR);
	const long long tiles = static_cast<long long>(ceil_div(k, NR)) * m_tiles;
	vblas_omp_detail::run_team(blocking.threads, [=](const int tid, const int nth) VBLAS_TEAM_BODY {
		// The rounding mode is not changed because embedded rounding is used, but
		// each thread saves the rounding mode before execution and is guaranteed to restore it after execution.
		const int previous_rounding = get_rounding_mode();
		long long t0, t1;
		vblas_omp_detail::static_range(tiles, tid, nth, t0, t1);
		int jt = static_cast<int>(t0 / m_tiles);
		int it = static_cast<int>(t0 % m_tiles);
		for (long long t = t0; t < t1; t++) {
			const int jr = jt * NR;
			const int ir = it * MR;
			if (++it == m_tiles) {
				it = 0;
				jt++;
			}
			const int nr = std::min(NR, k - jr);
			const int mr = std::min(MR, m - ir);
			const double* ap = A + ir;
			const double* bp = B + static_cast<std::size_t>(n) * jr;
			double* cup = CU + ir + static_cast<std::size_t>(m) * jr;
			if (mr == MR && nr == NR) {
				kernel_mrx4<ROUNDING>(n, ap, m, bp, n, cup, m, true);
			}
			else {
				kernel_mrx4_masked<ROUNDING>(n, mr, nr, ap, m, bp, n, cup, m, true);
			}
		}
		reset_rounding_mode(previous_rounding);
	});
}

// ---- The packed paths.
// The work of one (pc, jcg) step is in the three functions below; each takes the share of thread
// tid of a team of nth threads, and none of them contains an OpenMP construct. The drivers
// after them run the (pc, jcg) loop on one thread, or on every thread of a parallel region.

// Pack B(pb x ng) into packed_b: the micro-panels are shared among the threads.
inline void pack_b_step(const int n, const int pb, const int ng, const double* B, double* packed_b, const int tid, const int nth) {
	long long p0, p1;
	vblas_omp_detail::static_range(ceil_div(ng, NR), tid, nth, p0, p1);
	pack_b_micro_range(n, pb, ng, B, packed_b, static_cast<int>(p0), static_cast<int>(p1));
}

// Parallel in the m direction: the blocks ic = 0, mc, 2 mc, ... are shared among the threads.
template<int ROUNDING>
inline void compute_m_only_step(
	const int m, const int pb, const int ng, const int pc, const int jcg, const Blocking& blocking,
	const double* A, const double* packed_b, double* packed_a, double* CU, const bool init_zero,
	const int tid, const int nth
) {
	long long b0, b1;
	vblas_omp_detail::static_range(ceil_div(m, blocking.mc), tid, nth, b0, b1);
	for (long long b = b0; b < b1; b++) {
		const int ic = static_cast<int>(b) * blocking.mc;
		compute_packed_ic_block<ROUNDING>(m, pb, ng, ic, pc, jcg, blocking, A, packed_b, packed_a, CU, init_zero);
	}
}

// Parallel in two directions: the tasks (jc_offset, ic) are numbered
// (jc_offset / column_tile) * m_blocks + ic / mc (jc_offset outer, ic inner), and each thread takes
// a contiguous run of them.
template<int ROUNDING>
inline void compute_2d_step(
	const int m, const int pb, const int ng, const int pc, const int jcg, const Blocking& blocking,
	const double* A, const double* packed_b, double* packed_a, double* CU, const bool init_zero,
	const int tid, const int nth
) {
	const int m_blocks = ceil_div(m, blocking.mc);
	long long t0, t1;
	vblas_omp_detail::static_range(static_cast<long long>(ceil_div(ng, blocking.column_tile)) * m_blocks, tid, nth, t0, t1);
	for (long long t = t0; t < t1; t++) {
		const int jc_offset = static_cast<int>(t / m_blocks) * blocking.column_tile;
		const int ic = static_cast<int>(t % m_blocks) * blocking.mc;
		const int nb = std::min(blocking.column_tile, ng - jc_offset);
		compute_packed_ic_column_tile<ROUNDING>(
			m, pb, nb, ic, pc, jcg + jc_offset,
			blocking, A, packed_b + static_cast<std::size_t>(jc_offset / NR) * pb * NR, packed_a, CU, init_zero);
	}
}

template<int ROUNDING>
inline void compute_step(
	const bool two_d,
	const int m, const int pb, const int ng, const int pc, const int jcg, const Blocking& blocking,
	const double* A, const double* packed_b, double* packed_a, double* CU, const bool init_zero,
	const int tid, const int nth
) {
	if (two_d) {
		compute_2d_step<ROUNDING>(m, pb, ng, pc, jcg, blocking, A, packed_b, packed_a, CU, init_zero, tid, nth);
	}
	else {
		compute_m_only_step<ROUNDING>(m, pb, ng, pc, jcg, blocking, A, packed_b, packed_a, CU, init_zero, tid, nth);
	}
}

// Driver for one thread: the (pc, jcg) loop on the calling thread, without any OpenMP construct.
template<int ROUNDING>
inline void rmatmul_blocked_one_thread(
	const bool two_d, const int m, const int n, const int k, const double* A, const double* B, double* CU,
	const Blocking& blocking, std::vector<double>& packed_b, double* const packed_a, const std::size_t packed_a_stride
) {
	std::fill(packed_a, packed_a + packed_a_stride, 0.0);
	// The rounding mode is not changed because embedded rounding is used, but
	// each thread saves the rounding mode before execution and is guaranteed to restore it after execution.
	const int previous_rounding = get_rounding_mode();

	for (int pc = 0; pc < n; pc += blocking.kc) {
		const int pb = std::min(blocking.kc, n - pc);
		const bool init_zero = pc == 0;

		for (int jcg = 0; jcg < k; jcg += blocking.nc_group) {
			const int ng = std::min(blocking.nc_group, k - jcg);
			packed_b.resize(static_cast<std::size_t>(pb) * round_up_to(ng, NR));
			pack_b_step(n, pb, ng, B + pc + static_cast<std::size_t>(n) * jcg, packed_b.data(), 0, 1);
			compute_step<ROUNDING>(two_d, m, pb, ng, pc, jcg, blocking, A, packed_b.data(), packed_a, CU, init_zero, 0, 1);
		}
	}
	reset_rounding_mode(previous_rounding);
}

// Driver for several threads: every thread runs the (pc, jcg) loop; in each step one thread
// resizes packed_b, all threads pack B, and after all of them have finished all threads compute.
#if VCP_RDBLAS_USE_OPENMP
template<int ROUNDING>
inline void rmatmul_blocked_team(
	const bool two_d, const int m, const int n, const int k, const double* A, const double* B, double* CU,
	const Blocking& blocking, std::vector<double>& packed_b, double* const packed_a_all, const std::size_t packed_a_stride
) {
#pragma omp parallel num_threads(blocking.threads)
	{
		const int tid = omp_get_thread_num();
		const int nth = omp_get_num_threads();
		double* const packed_a = packed_a_all + packed_a_stride * static_cast<std::size_t>(tid);
		std::fill(packed_a, packed_a + packed_a_stride, 0.0);
		// The rounding mode is not changed because embedded rounding is used, but
		// each thread saves the rounding mode before execution and is guaranteed to restore it after execution.
		const int previous_rounding = get_rounding_mode();

		for (int pc = 0; pc < n; pc += blocking.kc) {
			const int pb = std::min(blocking.kc, n - pc);
			const bool init_zero = pc == 0;

			for (int jcg = 0; jcg < k; jcg += blocking.nc_group) {
				const int ng = std::min(blocking.nc_group, k - jcg);

#pragma omp single
				{
					packed_b.resize(static_cast<std::size_t>(pb) * round_up_to(ng, NR));
				}
				pack_b_step(n, pb, ng, B + pc + static_cast<std::size_t>(n) * jcg, packed_b.data(), tid, nth);
#pragma omp barrier
				compute_step<ROUNDING>(two_d, m, pb, ng, pc, jcg, blocking, A, packed_b.data(), packed_a, CU, init_zero, tid, nth);
#pragma omp barrier
			}
		}
		reset_rounding_mode(previous_rounding);
	}
}
#endif

template<int ROUNDING>
inline void rmatmul_blocked_avx512(const bool two_d, const int m, const int n, const int k, const double* A, const double* B, double* CU, const Blocking& blocking) {
	const int max_mb_padded = round_up_to(std::min(blocking.mc, m), MR);
	const int max_pb = std::min(blocking.kc, n);
	std::vector<double> packed_b;
	packed_b.reserve(static_cast<std::size_t>(max_pb) * round_up_to(std::min(blocking.nc_group, k), NR));
	// Allocate the packed A of every thread at once before the parallel region (an allocation failure inside
	// the region would lead to std::terminate; if it fails here, std::bad_alloc goes out to the caller).
	// Each block is aligned to a multiple of 8 elements (64 bytes), and each thread zero-fills its own block (first touch and the initial values are as before).
	const std::size_t packed_a_stride = (static_cast<std::size_t>(max_mb_padded) * max_pb + 7) / 8 * 8;
	std::unique_ptr<double[]> packed_a_all(new double[packed_a_stride * static_cast<std::size_t>(std::max(1, blocking.threads))]);

#if VCP_RDBLAS_USE_OPENMP
	if (blocking.threads > 1) {
		rmatmul_blocked_team<ROUNDING>(two_d, m, n, k, A, B, CU, blocking, packed_b, packed_a_all.get(), packed_a_stride);
		return;
	}
#endif
	rmatmul_blocked_one_thread<ROUNDING>(two_d, m, n, k, A, B, CU, blocking, packed_b, packed_a_all.get(), packed_a_stride);
}

template<int ROUNDING>
inline void rmatmul_blocked_m_only_avx512(const int m, const int n, const int k, const double* A, const double* B, double* CU, const Blocking& blocking) {
	rmatmul_blocked_avx512<ROUNDING>(false, m, n, k, A, B, CU, blocking);
}

template<int ROUNDING>
inline void rmatmul_blocked_2d_avx512(const int m, const int n, const int k, const double* A, const double* B, double* CU, const Blocking& blocking) {
	rmatmul_blocked_avx512<ROUNDING>(true, m, n, k, A, B, CU, blocking);
}

} // namespace vblas_rmatmul_avx512_detail

template<int ROUNDING>
inline void rmatmul_impl_avx512(int m, int n, int k, const double* A, const double* B, double* CU) {
	using namespace vblas_rmatmul_avx512_detail;

	if (m <= 0 || k <= 0) {
		return;
	}

	if (n <= 0) {
		zero_output(m, k, CU, common::threads_for_copy(static_cast<double>(m) * k));
		return;
	}

	const Blocking blocking = select_blocking(m, n, k);
	if (blocking.direct) {
		rmatmul_direct_avx512<ROUNDING>(m, n, k, A, B, CU, blocking);
	}
	else if (blocking.mode == PARALLEL_M_ONLY) {
		rmatmul_blocked_m_only_avx512<ROUNDING>(m, n, k, A, B, CU, blocking);
	}
	else {
		rmatmul_blocked_2d_avx512<ROUNDING>(m, n, k, A, B, CU, blocking);
	}
}

// A: m*n matrix, B: n*k matrix, all matrices are column-major.
// CU is overwritten with A*B using rounding_mode: 1 upward, 0 nearest, -1 downward.
inline void rmatmul_avx512(int m, int n, int k, const double* A, const double* B, double* CU, const int rounding_mode) {
	// Save the rounding mode of the calling thread and restore it on exit.
	const int previous_rounding = vblas_rmatmul_avx512_detail::get_rounding_mode();
	if (rounding_mode == 1) {
		rmatmul_impl_avx512<_MM_FROUND_TO_POS_INF | _MM_FROUND_NO_EXC>(m, n, k, A, B, CU);
	}
	else if (rounding_mode == -1) {
		rmatmul_impl_avx512<_MM_FROUND_TO_NEG_INF | _MM_FROUND_NO_EXC>(m, n, k, A, B, CU);
	}
	else {
		rmatmul_impl_avx512<_MM_FROUND_TO_NEAREST_INT | _MM_FROUND_NO_EXC>(m, n, k, A, B, CU);
	}
	vblas_rmatmul_avx512_detail::reset_rounding_mode(previous_rounding);
}

#endif // VBLAS_RMATMUL_AVX512_HPP
