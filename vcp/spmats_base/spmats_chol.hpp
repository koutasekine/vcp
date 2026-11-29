// VCP Library
// http://verified.computation.jp
//
// VCP Library is licensed under the BSD 3-clause "New" or "Revised" License
//
// Numbers such as SPI-R... and SPI-U... are the numbers of the blocks in which the claims about
// rounding were reviewed.
//
// spmats_chol.hpp
// Policy-layer types for the sparse LL^T (Cholesky) factorization:
// chol_options / chol_result.  This file is included
// by spmats.hpp BEFORE the spmats class body (the types appear in policy
// method signatures).  The out-of-line policy method definitions live in
// spmats_base/spmats_chol_impl.hpp (included after the class body, like
// spmats_ldl_impl.hpp).

#ifndef VCP_SPMATS_CHOL_HPP
#define VCP_SPMATS_CHOL_HPP

#include <vector>

#include <vcp/tsparse/tsparse_sparse_chol.hpp>

namespace vcp {

// the policy-layer options type is the tsparse options type itself (same
// convention as ldl_options).
template <class T>
using chol_options = sparse_chol_options<T>;

// chol_result<T,Index>: status + integer diagnostics only (L / perm are out
// parameters of policy_chol_with_info).  Field validity
// follows status; numeric sentinels are never used.
template <class T, class Index>
struct chol_result {
    sparse_chol_status status;

    Index failure_at;            // -1 = none.  MATLAB flag = failure_at + 1
    Index inconclusive_at;       // -1 = none
    Index structural_empty_at;   // -1 = none
    Index nnz_L;                 // symbolic count (kernel stored count; the
                                 // materialized L stores <= nnz_L after the
                                 // certified-zero drop)
    sparse_chol_ordering ordering_used;  // auto_select resolution, always recorded
    sparse_chol_method   method_used;

    chol_result()
        : status(sparse_chol_status::internal_error),
          failure_at(Index(-1)), inconclusive_at(Index(-1)),
          structural_empty_at(Index(-1)), nnz_L(Index(0)),
          ordering_used(sparse_chol_ordering::auto_select),
          method_used(sparse_chol_method::auto_select) {}
};

// ---------------------------------------------------------------------------
// Arguments of policy_is_spd, common to all policies (there is one certification path).
// ---------------------------------------------------------------------------
template <typename _T>
struct spd_options {
	// Skips the exact symmetry entry check (SPI-R4) of the interval version of
	// is_spd (the equivalent of nosymcheck of isspd.m). When it is skipped,
	// the caller is responsible for the symmetry.
	bool nosymcheck;
	// The equivalent of mmd of isspd.m: connected to the existing chol ordering
	// family (sparse_chol_ordering [tsparse_sparse_chol.hpp]). The permutation
	// is applied to the matrix first inside is_spd (values are only moved),
	// and Cholesky always runs the own chol of the base spmats (whose order
	// of operations is under control) with natural. External delegation
	// (CHOLMOD etc.) is only an option slot to be enabled after the
	// justification of the claim has been documented.
	vcp::sparse_chol_ordering ordering;
	// There is no 'accurate' option: there is exactly one certification route
	// (Rump 1993 Thm 2.1 / Alg. 2.2 type a-posteriori evaluation, T-generic).
	// Keeping the field and ignoring it would be a silent fallback of an
	// explicitly requested mode.

	spd_options()
		: nosymcheck(false),
		  ordering(vcp::sparse_chol_ordering::auto_select) {}
};

} // namespace vcp

#endif // VCP_SPMATS_CHOL_HPP
