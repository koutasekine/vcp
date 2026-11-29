// VCP Library
// http://verified.computation.jp
//
// VCP Library is licensed under the BSD 3-clause "New" or "Revised" License
//
// Numbers such as SPI-R... and SPI-U... are the numbers of the blocks in which the claims about rounding were reviewed.
//
// spimats_convert.hpp
// Type-conversion helpers of the interval-type policy (spimats) for sparse matrices.
// Free function templates directly under namespace vcp:
//   SPI-R1: mid_for_approximation (matrix, vector) / midrad_split (matrix, vector)
//   SPI-R3: point_to_interval (matrix, vector) / identity_interval (exact B=I)
//   SPI-R5: convert_interval_matrix (sparse outward-rounding conversion between interval types)
//
// Rounding discipline:
//   This header never uses switching of the rounding mode of the FP environment
//   (the C rounding-switch functions, the VCP rounding guard) or its own directed-rounding
//   arithmetic. All operations that involve rounding are delegated to kv (mid / midrad / interval arithmetic) and vcp::convert.
//
// Sparse pattern rules:
//   - The input is assumed to be a finalized CSR. An unfinalized input is finalized
//     at the entry (finalize() is logically const).
//   - Unstored entry = exact zero ([0,0] for intervals). No exact zero exists in a finalized
//     stored array (spmats invariant: to_csr drops it and assign_* rejects it).
//     Duplicates do not exist either, because the input is finalized.
//   - The zero of an interval is [0,0] only (decided by scalar comparison of the endpoints. The interval == of kv
//     is certainly-equal and is not used for identity tests.
//     The only exception is x == _T(0) for "is it exactly the point 0").
//
// Dependencies: kv/interval.hpp must already be included on the user side (the include of the
//   rounding backends rdouble/rdd/rmpfr is also the user's responsibility, following the kv custom).
//   For the type pairs of SPI-R5, the corresponding overloads of vcp_converter.hpp must be
//   visible (include kv/rdouble.hpp + kv/rdd.hpp etc. and then include
//   this header).

#ifndef VCP_SPIMATS_CONVERT_HPP
#define VCP_SPIMATS_CONVERT_HPP

#include <cstddef>
#include <type_traits>
#include <vector>

#include <kv/interval.hpp>

#include <vcp/error.hpp>
#include <vcp/spmats.hpp>
#include <vcp/vcp_converter.hpp>

namespace vcp {

namespace spimats_convert_detail {

	// Exact zero test for an interval (true only for [0,0]). The same scalar comparison of the endpoints
	// as the interval overload of spmatrix::is_strict_zero_ (spmatrix.hpp).
	// Following the convention that the interval == of kv (certainly-equal) is not used for identity tests,
	// it is written with the endpoints. A NaN endpoint falls to the false side (the entry stays stored = the safe side).
	template <typename _Tv>
	inline bool is_strict_zero_interval(const kv::interval<_Tv>& x) {
		return x.lower() == _Tv(0) && x.upper() == _Tv(0);
	}

} // namespace spimats_convert_detail

// >>> REVIEW-REQUIRED [SPI-R1: midrad_split / mid_for_approximation (matrix, vector)] <<<
// STATUS: REVIEWED-OK (Kouta Sekine, 2026-07-26)
// CLAIM: midrad_split(IA, M, R) calls kv::midrad(x, m, r) on every stored entry and
//   constructs a pair of point matrices (M, R) that satisfies, entrywise, for all a in [IA]_ij : |a - M_ij| <= R_ij
//   (for an unstored entry it holds trivially with IA=[0,0], M=0, R=0. An entry whose m or r
//   is exact zero is not stored in the corresponding matrix --- the mathematical value is 0 and the same).
//   mid_for_approximation is for approximate input only (not exact) and must not be used
//   as part of any verification claim.
// REDUCES-TO: kv::midrad (kv/interval.hpp: r is the max of the directed-rounding sub_up and
//   an upper bound of the radius around the true midpoint) / kv::mid (approximation only). This block itself performs no rounding.
// SELF-ARITHMETIC: none
// ---------------------------------------------------------------------------

// mid_for_approximation (matrix version): spmats<kv::interval<_T>> -> any
// _APM derived from spmats<_T,_Index> (a template in order to keep the derived add semantics
// of AP = spumar etc.). Entry = kv::mid().
//
// Contract: for approximate input only (not exact). mid() is an approximate midpoint with rounding to nearest
//   and must not be used in any part of a verification claim. For the (M, R) splitting
//   for verification, use midrad_split (a construction by separate calls of mid()+rad() is forbidden ---
//   rad is the radius around the true midpoint, and the enclosure breaks by the amount of
//   the rounding deviation of the computed m).
// Storage rule: a stored entry whose mid becomes exact zero (e.g. [-1,1]) is not stored in M
//   (consistent with the spmats invariant "explicit zero is not stored". Mathematically
//   it means M_ij = 0, and it is fine as it is as approximate input).
template <typename _T, typename _Index, class _APM>
void mid_for_approximation(const spmats<kv::interval<_T>, _Index>& IA, _APM& M)
{
	static_assert(std::is_base_of<spmats<_T, _Index>, _APM>::value,
		"vcp::mid_for_approximation: M must derive from spmats<_T, _Index>");
	if (!IA.is_finalized()) IA.finalize();
	const spmats<kv::interval<_T>, _Index> C = IA.as_csr();
	const std::vector<_Index>& outer = C.outer_index();
	const std::vector<_Index>& inner = C.inner_index();
	const std::vector<kv::interval<_T> >& val = C.values();
	// Direct construction of the arrays + assign_csr (the same method as R5). The input is already in as_csr form,
	// in ascending order within each row and without duplicates, so the sort/merge of finalize is not needed (measured: 4x to 12x).
	const _Index rows = C.rowsize();
	const _Index cols = C.columnsize();
	const std::size_t nrows = static_cast<std::size_t>(rows);
	std::vector<_Index> m_outer(nrows + 1);
	std::vector<_Index> m_inner(val.size());
	std::vector<_T> m_val(val.size());
	std::size_t out = 0;
	m_outer[0] = 0;
	for (std::size_t i = 0; i < nrows; i++) {
		for (_Index p = outer[i]; p < outer[i + 1]; p++) {
			const _T m = mid(val[static_cast<std::size_t>(p)]);
			if (!(m == _T(0))) {
				m_inner[out] = inner[static_cast<std::size_t>(p)];
				m_val[out] = m;
				out++;
			}
		}
		m_outer[i + 1] = static_cast<_Index>(out);
	}
	m_inner.resize(out);
	m_val.resize(out);
	M.clear();
	M.assign_csr(rows, cols, m_outer, m_inner, m_val);
}

// mid_for_approximation (vector version): for the right-hand side b. The contract is the same as the matrix version
// (for approximate input only; use for verification is forbidden).
template <typename _T>
void mid_for_approximation(const std::vector<kv::interval<_T> >& iv,
                           std::vector<_T>& v)
{
	v.resize(iv.size());
	for (std::size_t k = 0; k < iv.size(); k++) {
		v[k] = mid(iv[k]);
	}
}

// midrad_split (matrix version): mid/rad splitting for verification (exact). kv::midrad() is used
// on every stored entry.
//   CLAIM: for all A' in [IA]: |A' - M| <= R (entrywise).
// The stored patterns of M / R are subsets of the pattern of IA and may differ from each other
// (an entry with m == 0 is not stored in M, and an entry with r == 0 is not stored in R. Both are
// equivalent to the mathematical value 0 and the CLAIM is kept: if r == 0, then x is a degenerate interval and
// A' = m exactly; if m == 0, then |A' - 0| <= r).
template <typename _T, typename _Index>
void midrad_split(const spmats<kv::interval<_T>, _Index>& IA,
                  spmats<_T, _Index>& M, spmats<_T, _Index>& R)
{
	if (!IA.is_finalized()) IA.finalize();
	const spmats<kv::interval<_T>, _Index> C = IA.as_csr();
	const std::vector<_Index>& outer = C.outer_index();
	const std::vector<_Index>& inner = C.inner_index();
	const std::vector<kv::interval<_T> >& val = C.values();
	// Direct construction of the arrays + assign_csr (the same method as R5). The input is already in as_csr form,
	// in ascending order within each row and without duplicates, so the sort/merge of finalize is not needed (measured: 4x to 12x).
	// The positions dropped from M and R are independent (m==0 / r==0), so the arrays and the cursors are separated.
	const _Index rows = C.rowsize();
	const _Index cols = C.columnsize();
	const std::size_t nrows = static_cast<std::size_t>(rows);
	std::vector<_Index> m_outer(nrows + 1);
	std::vector<_Index> m_inner(val.size());
	std::vector<_T> m_val(val.size());
	std::vector<_Index> r_outer(nrows + 1);
	std::vector<_Index> r_inner(val.size());
	std::vector<_T> r_val(val.size());
	std::size_t m_out = 0;
	std::size_t r_out = 0;
	m_outer[0] = 0;
	r_outer[0] = 0;
	for (std::size_t i = 0; i < nrows; i++) {
		for (_Index p = outer[i]; p < outer[i + 1]; p++) {
			_T m, r;
			midrad(val[static_cast<std::size_t>(p)], m, r);
			const _Index j = inner[static_cast<std::size_t>(p)];
			if (!(m == _T(0))) {
				m_inner[m_out] = j;
				m_val[m_out] = m;
				m_out++;
			}
			if (!(r == _T(0))) {
				r_inner[r_out] = j;
				r_val[r_out] = r;
				r_out++;
			}
		}
		m_outer[i + 1] = static_cast<_Index>(m_out);
		r_outer[i + 1] = static_cast<_Index>(r_out);
	}
	m_inner.resize(m_out);
	m_val.resize(m_out);
	r_inner.resize(r_out);
	r_val.resize(r_out);
	M.clear();
	M.assign_csr(rows, cols, m_outer, m_inner, m_val);
	R.clear();
	R.assign_csr(rows, cols, r_outer, r_inner, r_val);
}

// midrad_split (vector version): for the right-hand side ib. It is a dense vector, so no zeros are dropped and
// all elements are written. The CLAIM is the same as the matrix version (for all b' in [ib]: |b' - m| <= r).
template <typename _T>
void midrad_split(const std::vector<kv::interval<_T> >& iv,
                  std::vector<_T>& m, std::vector<_T>& r)
{
	m.resize(iv.size());
	r.resize(iv.size());
	for (std::size_t k = 0; k < iv.size(); k++) {
		midrad(iv[k], m[k], r[k]);
	}
}

// >>> END [SPI-R1] <<<

// >>> REVIEW-REQUIRED [SPI-R3: point -> interval conversion (matrix, vector), construction of exact B=I] <<<
// STATUS: REVIEWED-OK (Kouta Sekine, 2026-07-26)
// CLAIM: point_to_interval maps each stored entry a exactly to the degenerate interval [a, a]
//   (kv::interval<_T>(a) is a direct construction of the endpoints from the same type _T and involves no rounding).
//   Therefore [IA] = {A} and A in [IA]. identity_interval constructs the n x n identity matrix
//   with diagonal [1,1] (exact representation) ([IB] = {I}).
// REDUCES-TO: the same-type scalar constructor of kv::interval<_T> (endpoint assignment only).
//   This block itself performs no rounding.
// SELF-ARITHMETIC: none
// ---------------------------------------------------------------------------

// point_to_interval (matrix version): sparse point matrix (types derived from AP are received by base reference) ->
// conversion to degenerate intervals in spmats<kv::interval<_T>>. The stored pattern is preserved exactly
// (the stored values are nonzero by the spmats invariant, and a degenerate interval [a,a] (a!=0) cannot
// become [0,0]).
template <typename _T, typename _Index>
void point_to_interval(const spmats<_T, _Index>& A,
                       spmats<kv::interval<_T>, _Index>& IA)
{
	if (!A.is_finalized()) A.finalize();
	const spmats<_T, _Index> C = A.as_csr();
	const std::vector<_Index>& outer = C.outer_index();
	const std::vector<_Index>& inner = C.inner_index();
	const std::vector<_T>& val = C.values();
	// Direct construction of the arrays + assign_csr (the same method as R5). The input is already in as_csr form,
	// in ascending order within each row and without duplicates, so the sort/merge of finalize is not needed (measured: 4x to 12x).
	// The conversion to degenerate intervals drops no zeros (out is always nnz), but it is written in the same form as R5.
	const _Index rows = C.rowsize();
	const _Index cols = C.columnsize();
	const std::size_t nrows = static_cast<std::size_t>(rows);
	std::vector<_Index> ia_outer(nrows + 1);
	std::vector<_Index> ia_inner(val.size());
	std::vector<kv::interval<_T> > ia_val(val.size());
	std::size_t out = 0;
	ia_outer[0] = 0;
	for (std::size_t i = 0; i < nrows; i++) {
		for (_Index p = outer[i]; p < outer[i + 1]; p++) {
			ia_inner[out] = inner[static_cast<std::size_t>(p)];
			ia_val[out] = kv::interval<_T>(val[static_cast<std::size_t>(p)]);
			out++;
		}
		ia_outer[i + 1] = static_cast<_Index>(out);
	}
	ia_inner.resize(out);
	ia_val.resize(out);
	IA.clear();
	IA.assign_csr(rows, cols, ia_outer, ia_inner, ia_val);
}

// point_to_interval (vector version): conversion to degenerate intervals.
template <typename _T>
void point_to_interval(const std::vector<_T>& v,
                       std::vector<kv::interval<_T> >& iv)
{
	iv.resize(v.size());
	for (std::size_t k = 0; k < v.size(); k++) {
		iv[k] = kv::interval<_T>(v[k]);
	}
}

// identity_interval: construction of the exact identity matrix for policy_eigs_with_info_impl
// (#2, the B=I forwarding layer). The diagonal [1,1] is exactly representable in all target scalar types.
// It is constructed as a born-finalized CSR by assign_csr.
template <typename _T, typename _Index>
void identity_interval(const typename std::common_type<_Index>::type n, spmats<kv::interval<_T>, _Index>& IB)
{
	if (n < 0) {
		vcp::throw_error<vcp::invalid_argument>(
			"vcp::identity_interval: size must be nonnegative");
	}
	const std::size_t un = static_cast<std::size_t>(n);
	std::vector<_Index> outer(un + 1);
	std::vector<_Index> inner(un);
	std::vector<kv::interval<_T> > val(un, kv::interval<_T>(_T(1)));
	for (std::size_t k = 0; k < un; k++) {
		outer[k] = static_cast<_Index>(k);
		inner[k] = static_cast<_Index>(k);
	}
	outer[un] = n;
	IB.clear();
	IB.assign_csr(n, n, outer, inner, val);
}

// >>> END [SPI-R3] <<<

// >>> REVIEW-REQUIRED [SPI-R5: sparse outward-rounding conversion between interval types] <<<
// STATUS: REVIEWED-OK (Kouta Sekine, 2026-07-26)
// CLAIM: convert_interval_matrix(IA, IB) applies, entrywise, the overload of vcp::convert
//   between interval types (vcp_converter.hpp: outward rounding with rnd=-1 for the lower endpoint and
//   rnd=+1 for the upper endpoint) and satisfies [IA]_src subset of [IB]_dst
//   (the enclosure holds even for a narrowing conversion). The scan is the same as spmatrix::convert_from_
//   (spmatrix.hpp): single scan, format preservation (a finalized
//   CSC stays CSC, anything else becomes CSR), and the strict-zero rule (only [0,0] after the conversion
//   is dropped). Outward rounding never collapses a nonzero interval to [0,0] (both endpoints are exact zero
//   only when the original is [0,0] --- which does not exist in a finalized stored array), so
//   dropping zeros is defensive and the pattern is in effect preserved.
// REDUCES-TO: the overload of vcp::convert between interval types (outward rounding).
//   This block itself performs no rounding.
// SELF-ARITHMETIC: none
// ---------------------------------------------------------------------------

// convert_interval_matrix: spmats<kv::interval<_TS>> ->
// spmats<kv::interval<_TD>>. A same-type pair (_TS == _TD) becomes a plain copy by the
// identity overload of vcp::convert (vcp_converter.hpp).
// The visibility of the vcp::convert overload for the type pair depends on the user's include
// configuration (see the item on dependencies at the beginning of the header).
template <typename _TS, typename _TD, typename _Index>
void convert_interval_matrix(const spmats<kv::interval<_TS>, _Index>& IA,
                             spmats<kv::interval<_TD>, _Index>& IB)
{
	if (!IA.is_finalized()) IA.finalize();
	// Format preservation (identical to spmatrix::convert_from_): a finalized CSC
	// stays CSC, anything else (CSR / COO) becomes CSR.
	const bool use_csc = IA.is_finalized() && IA.format() == vcp::sparse_csc;
	const spmats<kv::interval<_TS>, _Index> src = use_csc ? IA.as_csc() : IA.as_csr();
	const _Index rows = src.rowsize();
	const _Index cols = src.columnsize();
	const std::size_t nouter = static_cast<std::size_t>(use_csc ? cols : rows);
	const std::vector<_Index>& src_outer = src.outer_index();
	const std::vector<_Index>& src_inner = src.inner_index();
	const std::vector<kv::interval<_TS> >& src_value = src.values();
	std::vector<_Index> outer(nouter + 1);
	std::vector<_Index> inner(src_value.size());
	std::vector<kv::interval<_TD> > val(src_value.size());
	// Single scan: each stored value is converted by vcp::convert (outward rounding), and only the values that
	// became exact [0,0] after the conversion are dropped (defense of the spmats invariant. As the CLAIM above says,
	// this does not actually occur). outer is rebuilt with the write cursor out.
	std::size_t out = 0;
	outer[0] = 0;
	for (std::size_t i = 0; i < nouter; i++) {
		for (_Index k = src_outer[i]; k < src_outer[i + 1]; k++) {
			kv::interval<_TD> y;
			vcp::convert(src_value[static_cast<std::size_t>(k)], y);
			if (!spimats_convert_detail::is_strict_zero_interval(y)) {
				inner[out] = src_inner[static_cast<std::size_t>(k)];
				val[out] = y;
				out++;
			}
		}
		outer[i + 1] = static_cast<_Index>(out);
	}
	inner.resize(out);
	val.resize(out);
	IB.clear();
	if (use_csc) {
		IB.assign_csc(rows, cols, outer, inner, val);
	}
	else {
		IB.assign_csr(rows, cols, outer, inner, val);
	}
}

// >>> END [SPI-R5] <<<

// How to add in the future: a new conversion (e.g. outward-rounding conversion between types of interval vectors) is added
// by creating a new REVIEW-REQUIRED block in this file (a new number from SPI-R6 on; the STATUS is the standard
// header of the unreviewed state). Nothing is appended to an existing block, because that would invalidate
// the reviewed STATUS.

} // namespace vcp

#endif // VCP_SPIMATS_CONVERT_HPP
