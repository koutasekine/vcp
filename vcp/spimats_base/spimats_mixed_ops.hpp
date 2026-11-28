// VCP Library
// http://verified.computation.jp
//
// VCP Library is licensed under the BSD 3-clause "New" or "Revised" License
//
// Numbers such as SPI-R... and SPI-U... are the numbers of the blocks in which the claims about rounding were reviewed.
//
// spimats_mixed_ops.hpp
// The 7 kinds of mixed-operation kernels (SPI-R2) of the interval-type policy (spimats) for sparse matrices.
// Free function templates of namespace vcp::spimats_kernel:
//   mul_im_m : sparse interval * sparse point        -> sparse interval (shift construction etc.)
//   mul_m_im : sparse point * sparse interval        -> sparse interval (R*(A x~ - b) etc.)
//   add_im_m : sparse interval + sparse point        -> sparse interval (for A - cB etc., the point side is multiplied by -c and added)
//   add_m_im : sparse point + sparse interval        -> sparse interval (delegated to add_im_m by commutativity)
//   sub_im_m : sparse interval - sparse point        -> sparse interval (exact sign flip of the point side + delegation to add_im_m)
//   mul_im_v : sparse interval matrix * point vector   -> interval vector (residual A x~)
//   mul_m_iv : sparse point matrix * interval vector   -> interval vector (application of R)
//   mul_v_im : point row vector * sparse interval matrix -> interval row vector (row-by-row construction of RA - I)
//
// Type convention: templated on two value types (the interval-side scalar _T and the point-side
//   scalar _TP). All accumulation is in kv::interval<_T>. No copy of a point-side matrix or vector
//   converted to the interval type is created (the scalar level is left to the automatic promotion
//   interval<_T> op _TP of kv. Only where a point value is stored in an interval container at a pattern merge,
//   the degenerate-interval construction kv::interval<_T>(b) is used --- direct assignment of the endpoints,
//   involving no rounding).
// Rounding discipline: switching of the rounding mode of the FP environment (the C rounding-switch functions, the VCP
//   rounding guard) and own directed-rounding arithmetic are never written. Rounding is delegated to
//   the interval arithmetic of kv.
// Sparse pattern rules: the input is assumed to be finalized (an unfinalized input is finalized at the entry).
//   Unstored entry = exact zero. An entry that became exact [0,0] in the output (exact cancellation in interval arithmetic)
//   is not stored (spmats invariant).

#ifndef VCP_SPIMATS_MIXED_OPS_HPP
#define VCP_SPIMATS_MIXED_OPS_HPP

#include <algorithm>
#include <atomic>
#include <cstddef>
#include <exception>
#include <vector>

#include <kv/interval.hpp>

#include <vcp/error.hpp>
#include <vcp/spmats.hpp>
#include <vcp/spimats_base/spimats_convert.hpp>   // spimats_convert_detail::is_strict_zero_interval

// two-stage OpenMP guard, replicated per file so
// the header stands alone (same policy-layer block as spmats.hpp;
// identical re-definition is well-formed).  The threshold macro
// VCP_SPMATS_OMP_THRESHOLD is shared with spmats.hpp (no new macros).
// Thread-safety precondition: the parallel kernels below may
// only run on matrices that entered the kernel finalized OR became
// finalized by the kernel's own sequential entry guard -- finalize() const
// writes mutable state, so concurrently handing one unfinalized matrix to
// several kernel calls is undefined.
#ifdef VCP_NOMP
#  ifndef VCP_SPMATS_NOMP
#    define VCP_SPMATS_NOMP
#  endif
#endif
#if defined(_OPENMP) && !defined(VCP_SPMATS_NOMP)
#  define VCP_SPMATS_USE_OPENMP 1
#  include <omp.h>
#else
#  define VCP_SPMATS_USE_OPENMP 0
#endif

namespace vcp {
namespace spimats_kernel {

// >>> REVIEW-REQUIRED [SPI-R2: kernels of the 7 kinds of mixed operations] <<<
// STATUS: REVIEWED-OK (Kouta Sekine, 2026-07-26)
// CLAIM: the output of each kernel encloses, entrywise, the true product / sum for any point realization
//   of the input intervals (the point side is a degenerate interval). Basis: each entry of the output is constructed
//   only by a composition of the interval operations of kv (automatic promotion of interval<_T> op _TP, outward rounding),
//   and this block itself performs no endpoint arithmetic and no rounding operation at all. Not storing an output entry
//   that became exact [0,0] is equivalent under the value semantics (unstored = exact zero).
// REDUCES-TO: the four arithmetic operations of kv::interval (outward rounding) and the automatic promotion
//   interval<_T> op _TP / the degenerate-interval constructor interval<_T>(b) (exact).
// SELF-ARITHMETIC: none
// ---------------------------------------------------------------------------

namespace detail {

	// Row flush (the shared part of mul_im_m / mul_m_im, split off):
	// sorts the touched columns, push_backs those other than exact [0,0] to the output arrays out_inner / out_val
	// (out is the cursor of the number of elements already written), and returns acc / touched
	// to the initial state ([0,0] / 0). Postcondition: all elements of acc are [0,0], all of touched are 0.
	template <typename _T, typename _Index>
	inline void flush_accumulated_row_(std::vector<_Index>& out_inner,
	                                   std::vector<kv::interval<_T> >& out_val,
	                                   std::size_t& out, std::vector<_Index>& cols,
	                                   std::vector<kv::interval<_T> >& acc,
	                                   std::vector<char>& touched)
	{
		std::sort(cols.begin(), cols.end());
		for (std::size_t c = 0; c < cols.size(); c++) {
			const std::size_t j = static_cast<std::size_t>(cols[c]);
			if (!spimats_convert_detail::is_strict_zero_interval(acc[j])) {
				out_inner.push_back(cols[c]);
				out_val.push_back(acc[j]);
				out++;
			}
			acc[j] = kv::interval<_T>(_T(0));
			touched[j] = 0;
		}
		cols.clear();
	}

} // namespace detail

// mul_im_m: IC = IA * B (sparse interval (m x k) * sparse point (k x n) -> sparse interval (m x n))
template <typename _T, typename _TP, typename _Index>
void mul_im_m(const spmats<kv::interval<_T>, _Index>& IA,
              const spmats<_TP, _Index>& B,
              spmats<kv::interval<_T>, _Index>& IC)
{
	if (IA.columnsize() != B.rowsize()) {
		vcp::throw_error<vcp::dimension_error>("spimats_kernel::mul_im_m: dimension mismatch");
	}
	if (!IA.is_finalized()) IA.finalize();
	if (!B.is_finalized()) B.finalize();
	const spmats<kv::interval<_T>, _Index> Ac = IA.as_csr();
	const spmats<_TP, _Index> Bc = B.as_csr();
	const _Index m = Ac.rowsize();
	const _Index n = Bc.columnsize();
	const std::vector<_Index>& ao = Ac.outer_index();
	const std::vector<_Index>& ai = Ac.inner_index();
	const std::vector<kv::interval<_T> >& av = Ac.values();
	const std::vector<_Index>& bo = Bc.outer_index();
	const std::vector<_Index>& bi = Bc.inner_index();
	const std::vector<_TP>& bv = Bc.values();
	// The output is built by direct construction of the arrays + assign_csr.
	// merge/flush emits in ascending row order and in ascending column order within each row, so the sort and merge
	// of finalize are not needed (measured: add 14.7x / mul 4.5x). For the mul kernels an upper bound of the output
	// cannot be obtained cheaply, so push_back is kept.
#if VCP_SPMATS_USE_OPENMP
	// Row-block two-pass construction mirroring
	// tsparse_spgemm::csr_csr_multiply_par. The order of the rows within a block and
	// the sequence of operations within a row are identical to the sequential kernel, so the output CSR is
	// bit-identical regardless of the number of threads. work = nnz(A)+nnz(B); nested parallelism is suppressed.
	{
		const std::ptrdiff_t nrows = static_cast<std::ptrdiff_t>(m);
		const bool par_on =
			(av.size() + bv.size() >= static_cast<std::size_t>(VCP_SPMATS_OMP_THRESHOLD))
			&& !omp_in_parallel();
		std::ptrdiff_t nblocks = 1;
		if (par_on) {
			nblocks = static_cast<std::ptrdiff_t>(omp_get_max_threads());
			if (nblocks < 1) nblocks = 1;
			if (nblocks > nrows) nblocks = (nrows > 0) ? nrows : 1;
		}
		std::vector<std::vector<_Index> > block_inner(static_cast<std::size_t>(nblocks));
		std::vector<std::vector<kv::interval<_T> > > block_value(static_cast<std::size_t>(nblocks));
		std::vector<_Index> row_cnt(static_cast<std::size_t>(nrows), _Index(0));
		std::atomic<bool> caught(false);
		std::exception_ptr eptr;
#pragma omp parallel for schedule(static) if(par_on)
		for (std::ptrdiff_t blk = 0; blk < nblocks; blk++) {
			try {
				const std::ptrdiff_t r0 = blk * nrows / nblocks;
				const std::ptrdiff_t r1 = (blk + 1) * nrows / nblocks;
				std::vector<kv::interval<_T> > acc(static_cast<std::size_t>(n), kv::interval<_T>(_T(0)));
				std::vector<char> touched(static_cast<std::size_t>(n), 0);
				std::vector<_Index> cols;
				std::vector<_Index>& li = block_inner[static_cast<std::size_t>(blk)];
				std::vector<kv::interval<_T> >& lv = block_value[static_cast<std::size_t>(blk)];
				std::size_t out = 0;
				for (std::ptrdiff_t i = r0; i < r1; i++) {
					const std::size_t before = li.size();
					for (_Index p = ao[static_cast<std::size_t>(i)]; p < ao[static_cast<std::size_t>(i) + 1]; p++) {
						const kv::interval<_T>& a = av[static_cast<std::size_t>(p)];
						const _Index k = ai[static_cast<std::size_t>(p)];
						for (_Index q = bo[static_cast<std::size_t>(k)]; q < bo[static_cast<std::size_t>(k) + 1]; q++) {
							const _Index j = bi[static_cast<std::size_t>(q)];
							acc[static_cast<std::size_t>(j)] += a * bv[static_cast<std::size_t>(q)];
							if (!touched[static_cast<std::size_t>(j)]) {
								touched[static_cast<std::size_t>(j)] = 1;
								cols.push_back(j);
							}
						}
					}
					detail::flush_accumulated_row_(li, lv, out, cols, acc, touched);
					row_cnt[static_cast<std::size_t>(i)] = static_cast<_Index>(li.size() - before);
				}
			}
			catch (...) {
				bool expected = false;
				if (caught.compare_exchange_strong(expected, true)) {
					eptr = std::current_exception();
				}
			}
		}
		if (caught.load()) std::rethrow_exception(eptr);
		std::vector<_Index> c_outer(static_cast<std::size_t>(m) + 1);
		c_outer[0] = 0;
		for (std::ptrdiff_t i = 0; i < nrows; i++) {
			c_outer[static_cast<std::size_t>(i) + 1] =
				c_outer[static_cast<std::size_t>(i)] + row_cnt[static_cast<std::size_t>(i)];
		}
		std::vector<_Index> c_inner(static_cast<std::size_t>(c_outer[static_cast<std::size_t>(nrows)]));
		std::vector<kv::interval<_T> > c_val(static_cast<std::size_t>(c_outer[static_cast<std::size_t>(nrows)]),
		                                     kv::interval<_T>(_T(0)));
#pragma omp parallel for schedule(static) if(par_on)
		for (std::ptrdiff_t blk = 0; blk < nblocks; blk++) {
			try {
				const std::ptrdiff_t r0 = blk * nrows / nblocks;
				const std::vector<_Index>& li = block_inner[static_cast<std::size_t>(blk)];
				const std::vector<kv::interval<_T> >& lv = block_value[static_cast<std::size_t>(blk)];
				const std::size_t dst = static_cast<std::size_t>(c_outer[static_cast<std::size_t>(r0)]);
				for (std::size_t k = 0; k < li.size(); k++) {
					c_inner[dst + k] = li[k];
					c_val[dst + k] = lv[k];
				}
			}
			catch (...) {
				bool expected = false;
				if (caught.compare_exchange_strong(expected, true)) {
					eptr = std::current_exception();
				}
			}
		}
		if (caught.load()) std::rethrow_exception(eptr);
		IC.clear();
		IC.assign_csr(m, n, c_outer, c_inner, c_val);
	}
#else
	std::vector<_Index> c_outer(static_cast<std::size_t>(m) + 1);
	std::vector<_Index> c_inner;
	std::vector<kv::interval<_T> > c_val;
	std::size_t out = 0;
	c_outer[0] = 0;
	std::vector<kv::interval<_T> > acc(static_cast<std::size_t>(n), kv::interval<_T>(_T(0)));
	std::vector<char> touched(static_cast<std::size_t>(n), 0);
	std::vector<_Index> cols;
	for (_Index i = 0; i < m; i++) {
		// LOOP INVARIANT (at the start of each iteration of the p loop): acc[j] holds the partial product of row i,
		//   Sigma_{p already processed} IA(i, ai[p]) * B(ai[p], j), and touched[j] = 1
		//   <=> j in cols <=> an addition was made to acc[j]. acc outside cols is [0,0].
		for (_Index p = ao[static_cast<std::size_t>(i)]; p < ao[static_cast<std::size_t>(i) + 1]; p++) {
			const kv::interval<_T>& a = av[static_cast<std::size_t>(p)];
			const _Index k = ai[static_cast<std::size_t>(p)];
			for (_Index q = bo[static_cast<std::size_t>(k)]; q < bo[static_cast<std::size_t>(k) + 1]; q++) {
				const _Index j = bi[static_cast<std::size_t>(q)];
				acc[static_cast<std::size_t>(j)] += a * bv[static_cast<std::size_t>(q)];
				if (!touched[static_cast<std::size_t>(j)]) {
					touched[static_cast<std::size_t>(j)] = 1;
					cols.push_back(j);
				}
			}
		}
		detail::flush_accumulated_row_(c_inner, c_val, out, cols, acc, touched);
		c_outer[static_cast<std::size_t>(i) + 1] = static_cast<_Index>(out);
	}
	IC.clear();
	IC.assign_csr(m, n, c_outer, c_inner, c_val);
#endif
}

// mul_m_im: IC = B * IA (sparse point (m x k) * sparse interval (k x n) -> sparse interval (m x n))
template <typename _T, typename _TP, typename _Index>
void mul_m_im(const spmats<_TP, _Index>& B,
              const spmats<kv::interval<_T>, _Index>& IA,
              spmats<kv::interval<_T>, _Index>& IC)
{
	if (B.columnsize() != IA.rowsize()) {
		vcp::throw_error<vcp::dimension_error>("spimats_kernel::mul_m_im: dimension mismatch");
	}
	if (!B.is_finalized()) B.finalize();
	if (!IA.is_finalized()) IA.finalize();
	const spmats<_TP, _Index> Bc = B.as_csr();
	const spmats<kv::interval<_T>, _Index> Ac = IA.as_csr();
	const _Index m = Bc.rowsize();
	const _Index n = Ac.columnsize();
	const std::vector<_Index>& bo = Bc.outer_index();
	const std::vector<_Index>& bi = Bc.inner_index();
	const std::vector<_TP>& bv = Bc.values();
	const std::vector<_Index>& ao = Ac.outer_index();
	const std::vector<_Index>& ai = Ac.inner_index();
	const std::vector<kv::interval<_T> >& av = Ac.values();
	// The output is built by direct construction of the arrays + assign_csr.
	// merge/flush emits in ascending row order and in ascending column order within each row, so the sort and merge
	// of finalize are not needed (measured: add 14.7x / mul 4.5x). For the mul kernels an upper bound of the output
	// cannot be obtained cheaply, so push_back is kept.
#if VCP_SPMATS_USE_OPENMP
	// The same row-block two-pass construction as mul_im_m.
	// The sequence of operations within a row is identical to the sequential kernel = bit-identical.
	// work = nnz(A)+nnz(B); nested parallelism is suppressed.
	{
		const std::ptrdiff_t nrows = static_cast<std::ptrdiff_t>(m);
		const bool par_on =
			(av.size() + bv.size() >= static_cast<std::size_t>(VCP_SPMATS_OMP_THRESHOLD))
			&& !omp_in_parallel();
		std::ptrdiff_t nblocks = 1;
		if (par_on) {
			nblocks = static_cast<std::ptrdiff_t>(omp_get_max_threads());
			if (nblocks < 1) nblocks = 1;
			if (nblocks > nrows) nblocks = (nrows > 0) ? nrows : 1;
		}
		std::vector<std::vector<_Index> > block_inner(static_cast<std::size_t>(nblocks));
		std::vector<std::vector<kv::interval<_T> > > block_value(static_cast<std::size_t>(nblocks));
		std::vector<_Index> row_cnt(static_cast<std::size_t>(nrows), _Index(0));
		std::atomic<bool> caught(false);
		std::exception_ptr eptr;
#pragma omp parallel for schedule(static) if(par_on)
		for (std::ptrdiff_t blk = 0; blk < nblocks; blk++) {
			try {
				const std::ptrdiff_t r0 = blk * nrows / nblocks;
				const std::ptrdiff_t r1 = (blk + 1) * nrows / nblocks;
				std::vector<kv::interval<_T> > acc(static_cast<std::size_t>(n), kv::interval<_T>(_T(0)));
				std::vector<char> touched(static_cast<std::size_t>(n), 0);
				std::vector<_Index> cols;
				std::vector<_Index>& li = block_inner[static_cast<std::size_t>(blk)];
				std::vector<kv::interval<_T> >& lv = block_value[static_cast<std::size_t>(blk)];
				std::size_t out = 0;
				for (std::ptrdiff_t i = r0; i < r1; i++) {
					const std::size_t before = li.size();
					for (_Index p = bo[static_cast<std::size_t>(i)]; p < bo[static_cast<std::size_t>(i) + 1]; p++) {
						const _TP& b = bv[static_cast<std::size_t>(p)];
						const _Index k = bi[static_cast<std::size_t>(p)];
						for (_Index q = ao[static_cast<std::size_t>(k)]; q < ao[static_cast<std::size_t>(k) + 1]; q++) {
							const _Index j = ai[static_cast<std::size_t>(q)];
							acc[static_cast<std::size_t>(j)] += av[static_cast<std::size_t>(q)] * b;
							if (!touched[static_cast<std::size_t>(j)]) {
								touched[static_cast<std::size_t>(j)] = 1;
								cols.push_back(j);
							}
						}
					}
					detail::flush_accumulated_row_(li, lv, out, cols, acc, touched);
					row_cnt[static_cast<std::size_t>(i)] = static_cast<_Index>(li.size() - before);
				}
			}
			catch (...) {
				bool expected = false;
				if (caught.compare_exchange_strong(expected, true)) {
					eptr = std::current_exception();
				}
			}
		}
		if (caught.load()) std::rethrow_exception(eptr);
		std::vector<_Index> c_outer(static_cast<std::size_t>(m) + 1);
		c_outer[0] = 0;
		for (std::ptrdiff_t i = 0; i < nrows; i++) {
			c_outer[static_cast<std::size_t>(i) + 1] =
				c_outer[static_cast<std::size_t>(i)] + row_cnt[static_cast<std::size_t>(i)];
		}
		std::vector<_Index> c_inner(static_cast<std::size_t>(c_outer[static_cast<std::size_t>(nrows)]));
		std::vector<kv::interval<_T> > c_val(static_cast<std::size_t>(c_outer[static_cast<std::size_t>(nrows)]),
		                                     kv::interval<_T>(_T(0)));
#pragma omp parallel for schedule(static) if(par_on)
		for (std::ptrdiff_t blk = 0; blk < nblocks; blk++) {
			try {
				const std::ptrdiff_t r0 = blk * nrows / nblocks;
				const std::vector<_Index>& li = block_inner[static_cast<std::size_t>(blk)];
				const std::vector<kv::interval<_T> >& lv = block_value[static_cast<std::size_t>(blk)];
				const std::size_t dst = static_cast<std::size_t>(c_outer[static_cast<std::size_t>(r0)]);
				for (std::size_t k = 0; k < li.size(); k++) {
					c_inner[dst + k] = li[k];
					c_val[dst + k] = lv[k];
				}
			}
			catch (...) {
				bool expected = false;
				if (caught.compare_exchange_strong(expected, true)) {
					eptr = std::current_exception();
				}
			}
		}
		if (caught.load()) std::rethrow_exception(eptr);
		IC.clear();
		IC.assign_csr(m, n, c_outer, c_inner, c_val);
	}
#else
	std::vector<_Index> c_outer(static_cast<std::size_t>(m) + 1);
	std::vector<_Index> c_inner;
	std::vector<kv::interval<_T> > c_val;
	std::size_t out = 0;
	c_outer[0] = 0;
	std::vector<kv::interval<_T> > acc(static_cast<std::size_t>(n), kv::interval<_T>(_T(0)));
	std::vector<char> touched(static_cast<std::size_t>(n), 0);
	std::vector<_Index> cols;
	for (_Index i = 0; i < m; i++) {
		// LOOP INVARIANT (at the start of each iteration of the p loop): acc[j] holds the partial product of row i,
		//   Sigma_{p already processed} B(i, bi[p]) * IA(bi[p], j), and touched[j] = 1
		//   <=> j in cols. The point values bv are only promoted, and no type-converted copy is made.
		for (_Index p = bo[static_cast<std::size_t>(i)]; p < bo[static_cast<std::size_t>(i) + 1]; p++) {
			const _TP& b = bv[static_cast<std::size_t>(p)];
			const _Index k = bi[static_cast<std::size_t>(p)];
			for (_Index q = ao[static_cast<std::size_t>(k)]; q < ao[static_cast<std::size_t>(k) + 1]; q++) {
				const _Index j = ai[static_cast<std::size_t>(q)];
				acc[static_cast<std::size_t>(j)] += av[static_cast<std::size_t>(q)] * b;
				if (!touched[static_cast<std::size_t>(j)]) {
					touched[static_cast<std::size_t>(j)] = 1;
					cols.push_back(j);
				}
			}
		}
		detail::flush_accumulated_row_(c_inner, c_val, out, cols, acc, touched);
		c_outer[static_cast<std::size_t>(i) + 1] = static_cast<_Index>(out);
	}
	IC.clear();
	IC.assign_csr(m, n, c_outer, c_inner, c_val);
#endif
}

// add_im_m: IC = IA + B (sparse interval + sparse point, same dimensions. The pattern is the union)
// A difference such as A - cB is added after the caller multiplies the point side by -c.
template <typename _T, typename _TP, typename _Index>
void add_im_m(const spmats<kv::interval<_T>, _Index>& IA,
              const spmats<_TP, _Index>& B,
              spmats<kv::interval<_T>, _Index>& IC)
{
	if (IA.rowsize() != B.rowsize() || IA.columnsize() != B.columnsize()) {
		vcp::throw_error<vcp::dimension_error>("spimats_kernel::add_im_m: dimension mismatch");
	}
	if (!IA.is_finalized()) IA.finalize();
	if (!B.is_finalized()) B.finalize();
	const spmats<kv::interval<_T>, _Index> Ac = IA.as_csr();
	const spmats<_TP, _Index> Bc = B.as_csr();
	const std::vector<_Index>& ao = Ac.outer_index();
	const std::vector<_Index>& ai = Ac.inner_index();
	const std::vector<kv::interval<_T> >& av = Ac.values();
	const std::vector<_Index>& bo = Bc.outer_index();
	const std::vector<_Index>& bi = Bc.inner_index();
	const std::vector<_TP>& bv = Bc.values();
	// The output is built by direct construction of the arrays + assign_csr.
	// merge/flush emits in ascending row order and in ascending column order within each row, so the sort and merge
	// of finalize are not needed (measured: add 14.7x / mul 4.5x). The add kernels reserve with nnzA+nnzB
	// as the upper bound.
#if VCP_SPMATS_USE_OPENMP
	// Row-block two-pass construction.
	// Within a row it is the existing two-pointer merge code as it is = bit-identical.
	// work = nnz(A)+nnz(B); nested parallelism is suppressed.
	{
		const std::ptrdiff_t nrows = static_cast<std::ptrdiff_t>(Ac.rowsize());
		const bool par_on =
			(av.size() + bv.size() >= static_cast<std::size_t>(VCP_SPMATS_OMP_THRESHOLD))
			&& !omp_in_parallel();
		std::ptrdiff_t nblocks = 1;
		if (par_on) {
			nblocks = static_cast<std::ptrdiff_t>(omp_get_max_threads());
			if (nblocks < 1) nblocks = 1;
			if (nblocks > nrows) nblocks = (nrows > 0) ? nrows : 1;
		}
		std::vector<std::vector<_Index> > block_inner(static_cast<std::size_t>(nblocks));
		std::vector<std::vector<kv::interval<_T> > > block_value(static_cast<std::size_t>(nblocks));
		std::vector<_Index> row_cnt(static_cast<std::size_t>(nrows), _Index(0));
		std::atomic<bool> caught(false);
		std::exception_ptr eptr;
#pragma omp parallel for schedule(static) if(par_on)
		for (std::ptrdiff_t blk = 0; blk < nblocks; blk++) {
			try {
				const std::ptrdiff_t r0 = blk * nrows / nblocks;
				const std::ptrdiff_t r1 = (blk + 1) * nrows / nblocks;
				std::vector<_Index>& li = block_inner[static_cast<std::size_t>(blk)];
				std::vector<kv::interval<_T> >& lv = block_value[static_cast<std::size_t>(blk)];
				for (std::ptrdiff_t i = r0; i < r1; i++) {
					const std::size_t before = li.size();
					_Index p = ao[static_cast<std::size_t>(i)], pe = ao[static_cast<std::size_t>(i) + 1];
					_Index q = bo[static_cast<std::size_t>(i)], qe = bo[static_cast<std::size_t>(i) + 1];
					while (p < pe || q < qe) {
						kv::interval<_T> y;
						_Index j;
						if (q >= qe || (p < pe && ai[static_cast<std::size_t>(p)] < bi[static_cast<std::size_t>(q)])) {
							j = ai[static_cast<std::size_t>(p)];
							y = av[static_cast<std::size_t>(p)]; p++;              // IA only: value copy (no operation)
						}
						else if (p >= pe || bi[static_cast<std::size_t>(q)] < ai[static_cast<std::size_t>(p)]) {
							j = bi[static_cast<std::size_t>(q)];
							y = kv::interval<_T>(bv[static_cast<std::size_t>(q)]); q++;   // B only: degenerate interval (exact)
						}
						else {
							j = ai[static_cast<std::size_t>(p)];
							y = av[static_cast<std::size_t>(p)] + bv[static_cast<std::size_t>(q)]; p++; q++;   // both: interval + point (promotion)
						}
						if (!spimats_convert_detail::is_strict_zero_interval(y)) {
							li.push_back(j);   // only exact cancellation [0,0] is not stored
							lv.push_back(y);
						}
					}
					row_cnt[static_cast<std::size_t>(i)] = static_cast<_Index>(li.size() - before);
				}
			}
			catch (...) {
				bool expected = false;
				if (caught.compare_exchange_strong(expected, true)) {
					eptr = std::current_exception();
				}
			}
		}
		if (caught.load()) std::rethrow_exception(eptr);
		std::vector<_Index> c_outer(static_cast<std::size_t>(Ac.rowsize()) + 1);
		c_outer[0] = 0;
		for (std::ptrdiff_t i = 0; i < nrows; i++) {
			c_outer[static_cast<std::size_t>(i) + 1] =
				c_outer[static_cast<std::size_t>(i)] + row_cnt[static_cast<std::size_t>(i)];
		}
		std::vector<_Index> c_inner(static_cast<std::size_t>(c_outer[static_cast<std::size_t>(nrows)]));
		std::vector<kv::interval<_T> > c_val(static_cast<std::size_t>(c_outer[static_cast<std::size_t>(nrows)]),
		                                     kv::interval<_T>(_T(0)));
#pragma omp parallel for schedule(static) if(par_on)
		for (std::ptrdiff_t blk = 0; blk < nblocks; blk++) {
			try {
				const std::ptrdiff_t r0 = blk * nrows / nblocks;
				const std::vector<_Index>& li = block_inner[static_cast<std::size_t>(blk)];
				const std::vector<kv::interval<_T> >& lv = block_value[static_cast<std::size_t>(blk)];
				const std::size_t dst = static_cast<std::size_t>(c_outer[static_cast<std::size_t>(r0)]);
				for (std::size_t k = 0; k < li.size(); k++) {
					c_inner[dst + k] = li[k];
					c_val[dst + k] = lv[k];
				}
			}
			catch (...) {
				bool expected = false;
				if (caught.compare_exchange_strong(expected, true)) {
					eptr = std::current_exception();
				}
			}
		}
		if (caught.load()) std::rethrow_exception(eptr);
		IC.clear();
		IC.assign_csr(Ac.rowsize(), Ac.columnsize(), c_outer, c_inner, c_val);
	}
#else
	std::vector<_Index> c_outer(static_cast<std::size_t>(Ac.rowsize()) + 1);
	std::vector<_Index> c_inner;
	std::vector<kv::interval<_T> > c_val;
	c_inner.reserve(av.size() + bv.size());
	c_val.reserve(av.size() + bv.size());
	c_outer[0] = 0;
	for (_Index i = 0; i < Ac.rowsize(); i++) {
		_Index p = ao[static_cast<std::size_t>(i)], pe = ao[static_cast<std::size_t>(i) + 1];
		_Index q = bo[static_cast<std::size_t>(i)], qe = bo[static_cast<std::size_t>(i) + 1];
		// LOOP INVARIANT: at the start of each iteration, all the columns of row i already output are
		//   smaller than min(ai[p], bi[q]) (the smallest unprocessed column). Both CSRs are column-sorted
		//   and without duplicates, so by the two-pointer merge each column is output at most once.
		while (p < pe || q < qe) {
			kv::interval<_T> y;
			_Index j;
			if (q >= qe || (p < pe && ai[static_cast<std::size_t>(p)] < bi[static_cast<std::size_t>(q)])) {
				j = ai[static_cast<std::size_t>(p)];
				y = av[static_cast<std::size_t>(p)]; p++;              // IA only: value copy (no operation)
			}
			else if (p >= pe || bi[static_cast<std::size_t>(q)] < ai[static_cast<std::size_t>(p)]) {
				j = bi[static_cast<std::size_t>(q)];
				y = kv::interval<_T>(bv[static_cast<std::size_t>(q)]); q++;   // B only: degenerate interval (exact)
			}
			else {
				j = ai[static_cast<std::size_t>(p)];
				y = av[static_cast<std::size_t>(p)] + bv[static_cast<std::size_t>(q)]; p++; q++;   // both: interval + point (promotion)
			}
			if (!spimats_convert_detail::is_strict_zero_interval(y)) {
				c_inner.push_back(j);   // only exact cancellation [0,0] is not stored
				c_val.push_back(y);
			}
		}
		c_outer[static_cast<std::size_t>(i) + 1] = static_cast<_Index>(c_inner.size());
	}
	IC.clear();
	IC.assign_csr(Ac.rowsize(), Ac.columnsize(), c_outer, c_inner, c_val);
#endif
}

// add_m_im: IC = B + IA. The entrywise sum of a point and an interval is commutative (interval+point /
// point+interval of kv give the same outward-rounding result), so it is delegated to add_im_m (reduction of
// the review area. The loop invariant is stated on the add_im_m side).
template <typename _T, typename _TP, typename _Index>
void add_m_im(const spmats<_TP, _Index>& B,
              const spmats<kv::interval<_T>, _Index>& IA,
              spmats<kv::interval<_T>, _Index>& IC)
{
	add_im_m(IA, B, IC);
}

// mul_im_v: iy = IA * x (sparse interval (m x n) * point vector (n) -> interval vector (m), dense output)
template <typename _T, typename _TP, typename _Index>
void mul_im_v(const spmats<kv::interval<_T>, _Index>& IA,
              const std::vector<_TP>& x,
              std::vector<kv::interval<_T> >& iy)
{
	if (x.size() != static_cast<std::size_t>(IA.columnsize())) {
		vcp::throw_error<vcp::dimension_error>("spimats_kernel::mul_im_v: dimension mismatch");
	}
	if (!IA.is_finalized()) IA.finalize();
	const spmats<kv::interval<_T>, _Index>* Ap; spmats<kv::interval<_T>, _Index> Ac_storage;
	if (IA.is_finalized() && IA.format() == vcp::sparse_csr) { Ap = &IA; }
	else { Ac_storage = IA.as_csr(); Ap = &Ac_storage; }
	const spmats<kv::interval<_T>, _Index>& Ac = *Ap;
	const std::vector<_Index>& ao = Ac.outer_index();
	const std::vector<_Index>& ai = Ac.inner_index();
	const std::vector<kv::interval<_T> >& av = Ac.values();
	iy.assign(static_cast<std::size_t>(Ac.rowsize()), kv::interval<_T>(_T(0)));
#if VCP_SPMATS_USE_OPENMP
	// Row-parallel gather. The order of accumulation within a row is
	// unchanged, and the write destinations iy[i] are disjoint per row = bit-identical. work = nnz;
	// nested parallelism is suppressed. An exception is rethrown outside the region through exception_ptr.
	{
		const std::ptrdiff_t nrows = static_cast<std::ptrdiff_t>(Ac.rowsize());
		const bool par_on =
			(av.size() >= static_cast<std::size_t>(VCP_SPMATS_OMP_THRESHOLD))
			&& !omp_in_parallel();
		std::atomic<bool> caught(false);
		std::exception_ptr eptr;
#pragma omp parallel for schedule(static) if(par_on)
		for (std::ptrdiff_t i = 0; i < nrows; i++) {
			try {
				for (_Index p = ao[static_cast<std::size_t>(i)]; p < ao[static_cast<std::size_t>(i) + 1]; p++) {
					iy[static_cast<std::size_t>(i)] +=
						av[static_cast<std::size_t>(p)] * x[static_cast<std::size_t>(ai[static_cast<std::size_t>(p)])];
				}
			}
			catch (...) {
				bool expected = false;
				if (caught.compare_exchange_strong(expected, true)) {
					eptr = std::current_exception();
				}
			}
		}
		if (caught.load()) std::rethrow_exception(eptr);
	}
#else
	for (_Index i = 0; i < Ac.rowsize(); i++) {
		// LOOP INVARIANT (at the start of each iteration of the p loop): iy[i] holds the partial sum of row i,
		//   Sigma_{p already processed} IA(i, ai[p]) * x[ai[p]] (the contribution of
		//   unstored entries is exact zero).
		for (_Index p = ao[static_cast<std::size_t>(i)]; p < ao[static_cast<std::size_t>(i) + 1]; p++) {
			iy[static_cast<std::size_t>(i)] +=
				av[static_cast<std::size_t>(p)] * x[static_cast<std::size_t>(ai[static_cast<std::size_t>(p)])];
		}
	}
#endif
}

// mul_m_iv: iy = B * ix (sparse point (m x n) * interval vector (n) -> interval vector (m), dense output)
template <typename _T, typename _TP, typename _Index>
void mul_m_iv(const spmats<_TP, _Index>& B,
              const std::vector<kv::interval<_T> >& ix,
              std::vector<kv::interval<_T> >& iy)
{
	if (ix.size() != static_cast<std::size_t>(B.columnsize())) {
		vcp::throw_error<vcp::dimension_error>("spimats_kernel::mul_m_iv: dimension mismatch");
	}
	if (!B.is_finalized()) B.finalize();
	const spmats<_TP, _Index> Bc = B.as_csr();
	const std::vector<_Index>& bo = Bc.outer_index();
	const std::vector<_Index>& bi = Bc.inner_index();
	const std::vector<_TP>& bv = Bc.values();
	iy.assign(static_cast<std::size_t>(Bc.rowsize()), kv::interval<_T>(_T(0)));
#if VCP_SPMATS_USE_OPENMP
	// Row-parallel gather (to the same effect as mul_im_v).
	{
		const std::ptrdiff_t nrows = static_cast<std::ptrdiff_t>(Bc.rowsize());
		const bool par_on =
			(bv.size() >= static_cast<std::size_t>(VCP_SPMATS_OMP_THRESHOLD))
			&& !omp_in_parallel();
		std::atomic<bool> caught(false);
		std::exception_ptr eptr;
#pragma omp parallel for schedule(static) if(par_on)
		for (std::ptrdiff_t i = 0; i < nrows; i++) {
			try {
				for (_Index p = bo[static_cast<std::size_t>(i)]; p < bo[static_cast<std::size_t>(i) + 1]; p++) {
					iy[static_cast<std::size_t>(i)] +=
						ix[static_cast<std::size_t>(bi[static_cast<std::size_t>(p)])] * bv[static_cast<std::size_t>(p)];
				}
			}
			catch (...) {
				bool expected = false;
				if (caught.compare_exchange_strong(expected, true)) {
					eptr = std::current_exception();
				}
			}
		}
		if (caught.load()) std::rethrow_exception(eptr);
	}
#else
	for (_Index i = 0; i < Bc.rowsize(); i++) {
		// LOOP INVARIANT (at the start of each iteration of the p loop): iy[i] holds the partial sum of row i,
		//   Sigma_{p already processed} B(i, bi[p]) * ix[bi[p]]. The point values are only promoted.
		for (_Index p = bo[static_cast<std::size_t>(i)]; p < bo[static_cast<std::size_t>(i) + 1]; p++) {
			iy[static_cast<std::size_t>(i)] +=
				ix[static_cast<std::size_t>(bi[static_cast<std::size_t>(p)])] * bv[static_cast<std::size_t>(p)];
		}
	}
#endif
}

// mul_v_im: iy^T = x^T * IA (point row vector (m) * sparse interval (m x n) -> interval row vector (n),
// dense output). For the row-by-row construction of RA - I (x = a row of R).
template <typename _T, typename _TP, typename _Index>
void mul_v_im(const std::vector<_TP>& x,
              const spmats<kv::interval<_T>, _Index>& IA,
              std::vector<kv::interval<_T> >& iy)
{
	if (x.size() != static_cast<std::size_t>(IA.rowsize())) {
		vcp::throw_error<vcp::dimension_error>("spimats_kernel::mul_v_im: dimension mismatch");
	}
	if (!IA.is_finalized()) IA.finalize();
	const spmats<kv::interval<_T>, _Index>* Ap; spmats<kv::interval<_T>, _Index> Ac_storage;
	if (IA.is_finalized() && IA.format() == vcp::sparse_csr) { Ap = &IA; }
	else { Ac_storage = IA.as_csr(); Ap = &Ac_storage; }
	const spmats<kv::interval<_T>, _Index>& Ac = *Ap;
	const std::vector<_Index>& ao = Ac.outer_index();
	const std::vector<_Index>& ai = Ac.inner_index();
	const std::vector<kv::interval<_T> >& av = Ac.values();
	iy.assign(static_cast<std::size_t>(Ac.columnsize()), kv::interval<_T>(_T(0)));
	for (_Index i = 0; i < Ac.rowsize(); i++) {
		// LOOP INVARIANT (at the start of each iteration of the i loop): iy[j] holds the partial sum
		//   Sigma_{i' < i} x[i'] * IA(i', j) (scatter addition by the CSR row scan.
		//   Each stored entry (i', j) is added exactly once).
		for (_Index p = ao[static_cast<std::size_t>(i)]; p < ao[static_cast<std::size_t>(i) + 1]; p++) {
			iy[static_cast<std::size_t>(ai[static_cast<std::size_t>(p)])] +=
				x[static_cast<std::size_t>(i)] * av[static_cast<std::size_t>(p)];
		}
	}
}

// >>> END [SPI-R2] <<<

// >>> REVIEW-REQUIRED [SPI-R7: thin delegation of sub_im_m (sparse interval - sparse point)] <<<
// STATUS: REVIEWED-OK (Kouta Sekine, 2026-07-26)
// CLAIM: the output of sub_im_m(IA, B, IC) encloses the entrywise true difference of IA - B.
//   Basis: the construction of -B is only the unary sign flip of the values (in each of IEEE floating point, kv::dd, and
//   kv::mpfr, the sign flip is an exact operation and leaves the pattern unchanged) and involves no rounding, and
//   the enclosure reduces to the CLAIM of the delegate add_im_m (SPI-R2) (the same method of reducing
//   the review area as the precedent of add_m_im).
// REDUCES-TO: add_im_m (SPI-R2) + exactness of the unary sign flip
// SELF-ARITHMETIC: none (sign flip only, no rounding)
// ---------------------------------------------------------------------------

// sub_im_m: IC = IA - B (sparse interval - sparse point, same dimensions. The pattern is the union)
// -B, the exact sign flip of the point side, is constructed and delegated to add_im_m.
// The loop invariant and the two-pointer merge rule are stated on the add_im_m side.
template <typename _T, typename _TP, typename _Index>
void sub_im_m(const spmats<kv::interval<_T>, _Index>& IA,
              const spmats<_TP, _Index>& B,
              spmats<kv::interval<_T>, _Index>& IC)
{
	if (IA.rowsize() != B.rowsize() || IA.columnsize() != B.columnsize()) {
		vcp::throw_error<vcp::dimension_error>("spimats_kernel::sub_im_m: dimension mismatch");
	}
	if (!B.is_finalized()) B.finalize();
	// Bn = -B: on the copy made by as_csr() (the one copy that is required for non-destructiveness),
	// only the values are sign-flipped in one pass through the non-const values().
	// The sign flip is an exact operation and leaves the pattern unchanged in each of IEEE / kv::dd / kv::mpfr,
	// so outer/inner, the finalized state, and the CSR format are kept as they are
	// (no COO rebuild and no finalize are needed).
	spmats<_TP, _Index> Bn = B.as_csr();
	std::vector<_TP>& v = Bn.values();
#if VCP_SPMATS_USE_OPENMP
	// The sign flip is an exact operation (no rounding) and disjoint per element,
	// so it may be parallelized over the elements (the values are identical regardless of the order = bit-identical).
	// work = nnz; nested parallelism is suppressed. The delegation part (add_im_m) is unchanged.
	{
		const std::ptrdiff_t nn = static_cast<std::ptrdiff_t>(v.size());
		const bool par_on =
			(v.size() >= static_cast<std::size_t>(VCP_SPMATS_OMP_THRESHOLD))
			&& !omp_in_parallel();
		std::atomic<bool> caught(false);
		std::exception_ptr eptr;
#pragma omp parallel for schedule(static) if(par_on)
		for (std::ptrdiff_t k = 0; k < nn; k++) {
			try {
				v[static_cast<std::size_t>(k)] = -v[static_cast<std::size_t>(k)];   // unary sign flip (exact, no rounding)
			}
			catch (...) {
				bool expected = false;
				if (caught.compare_exchange_strong(expected, true)) {
					eptr = std::current_exception();
				}
			}
		}
		if (caught.load()) std::rethrow_exception(eptr);
	}
#else
	for (std::size_t k = 0; k < v.size(); k++) {
		v[k] = -v[k];   // unary sign flip (exact, no rounding)
	}
#endif
	add_im_m(IA, Bn, IC);
}

// >>> END [SPI-R7] <<<

// >>> REVIEW-REQUIRED [SPOMP-2: raw-array overload of mul_v_im] <<<
// STATUS: REVIEWED-OK (Kouta Sekine, 2026-11-17)
// CLAIM: the output is identical to that of the public kernel mul_v_im(x, IA, iy). Basis: when the input arrays
//   are a finalized CSR (the same contents as outer/inner/values of IA.as_csr()),
//   the values, the scan order, and the sequence of operations are lexically identical to the body loop of the public kernel
//   (only the per-call as_csr() copy has been factored out). The correctness of the enclosure
//   reduces to the CLAIM of SPI-R2.
// REDUCES-TO: mul_v_im (SPI-R2)
// SELF-ARITHMETIC: none
// ---------------------------------------------------------------------------

// mul_v_im (raw-array version): iy^T = x^T * A (CSR raw arrays). A purely additive
// overload with which the row loop of U3 avoids the per-call as_csr()
// copy. Contract on the caller side: (rows, cols, ao, ai, av) must be the contents of
// a finalized CSR (U3 makes as_csr() only once before the loop and passes it).
// The body is [sequential] (not parallelized because it is a scatter. It is designed to be called from inside
// the row-parallel loop of U3 --- the realization of the suppression of nested parallelism).
template <typename _T, typename _TP, typename _Index>
void mul_v_im(const std::vector<_TP>& x,
              const _Index rows, const _Index cols,
              const std::vector<_Index>& ao,
              const std::vector<_Index>& ai,
              const std::vector<kv::interval<_T> >& av,
              std::vector<kv::interval<_T> >& iy)
{
	if (x.size() != static_cast<std::size_t>(rows)) {
		vcp::throw_error<vcp::dimension_error>("spimats_kernel::mul_v_im: dimension mismatch");
	}
	iy.assign(static_cast<std::size_t>(cols), kv::interval<_T>(_T(0)));
	for (_Index i = 0; i < rows; i++) {
		// LOOP INVARIANT (at the start of each iteration of the i loop): iy[j] holds the partial sum
		//   Sigma_{i' < i} x[i'] * A(i', j) (the same scatter addition by the CSR row scan
		//   as the public kernel).
		for (_Index p = ao[static_cast<std::size_t>(i)]; p < ao[static_cast<std::size_t>(i) + 1]; p++) {
			iy[static_cast<std::size_t>(ai[static_cast<std::size_t>(p)])] +=
				x[static_cast<std::size_t>(i)] * av[static_cast<std::size_t>(p)];
		}
	}
}

// >>> END [SPOMP-2] <<<

// How to add in the future: additional kernels such as mul_iv_m (interval vector * sparse point) are added
// by creating a new REVIEW-REQUIRED block in this file (a new number from SPI-R6 on; the STATUS is the standard
// header of the unreviewed state). Nothing is appended to an existing block
// (the same practice as the end of spimats_convert.hpp).

} // namespace spimats_kernel
} // namespace vcp

#endif // VCP_SPIMATS_MIXED_OPS_HPP
