// VCP Library
// http://verified.computation.jp
//
// VCP Library is licensed under the BSD 3-clause "New" or "Revised" License
//
// Numbers such as SPI-R... and SPI-U... are the numbers of the blocks in which the claims about rounding were reviewed.
//
// spimats.hpp
// Skeleton of spimats, the interval-type (verified) policy for sparse matrices.
//
// Role: spimats<T, AP, DP> : public spmats<kv::interval<T>>.
//   Used as vcp::spmatrix<kv::interval<T>, vcp::spimats<T, AP, DP>>, it gives verified results
//   through the existing API (solve / eig / eigs / generalized_eig(s)).
//   The overrides are the 5 NVI virtual _impl functions (policy_lss_with_info_impl /
//   policy_lss_multi_with_info_impl / policy_eigs_with_info_impl /
//   policy_generalized_eigs_with_info_impl / policy_is_spd_impl).
//
// Core of the semantics (two-level throw):
//   - A result is returned only on success. A verification failure only means that "the sufficient
//     condition could not be satisfied" and produces no claim at all about the target (no claim).
//     No partial result, no NaN filling, and no return of approximate values converted to intervals.
//   - Misuse found by the entry check throws an exception of the vcp::error family as before.
//     A failure of AP (the approximation layer) is vcp::state_error. A verification failure is
//     vcp::verification_error.
//   - [Intentional deviation from the existing convention] In contrast to the convention of
//     spmats / spumar / spcmodumar, "a runtime failure is a status; do not throw", this policy
//     throws also in the _with_info family. The existing convention covers the runtime
//     failure of approximate computation (a failure is also one of the normal results), but
//     a verification failure is no claim and there is no value to return.
//   - The approximate diagnostics of the point side (converged / residuals / iterations) are not
//     reused as the container of the interval verification. The snapshot of the approximation
//     layer is placed only in last_verify_info (point type).
//
// Rounding discipline: this header and spimats_base/ use neither switching of the rounding mode
//   of the FP environment (the rounding switching functions of C, the rounding guard of VCP)
//   nor directed-rounding arithmetic of their own, at all. Rounding is delegated to
//   kv (mid / rad / midrad / interval arithmetic) and vcp::convert.
//
// Interval comparison convention: == / != of kv are not used to decide the identity of interval values
//   (== is certainly-equal [checked kv/interval.hpp], and != is
//   no-overlap; they are not endpoint equality and its negation). Identity is decided by
//   scalar comparison of the endpoints .lower()/.upper(), enclosure by subset, overlap by overlap.
//   Exception: only for the test "is it exactly the point 0", x == _T(0) is correct.
//
// Access path: because spmatrix<_T,_P> inherits _P as protected,
//   the public members specific to spimats (is_spd / spi_opt / last_verify_info / mixed
//   operations) cannot be called through the spmatrix wrapper. The solve / eig family reaches
//   the overrides from the existing API of spmatrix. The specific members are used by direct
//   use of the policy object (vcp::spimats<double> A; A.add(...); A.finalize(); A.is_spd();)
//   (the same way as muar_opt of spumar). For details, see
//   "Details of spimats" in docs/spmatrix.md.

#ifndef VCP_SPIMATS_HPP
#define VCP_SPIMATS_HPP

#include <cstddef>
#include <string>
#include <type_traits>
#include <utility>
#include <vector>

#include <kv/interval.hpp>

#include <vcp/error.hpp>
#include <vcp/imats.hpp>       // dense interval policy (_DP default = imats<_T>; bundled with mats.hpp)
#include <vcp/spmats.hpp>
#include <vcp/spimats_base/spimats_convert.hpp>
#include <vcp/spimats_base/spimats_mixed_ops.hpp>

namespace vcp {

namespace spimats_detail {

	// Used to block policy_is_symmetric (with tol) by a static_assert (dependent false).
	template <typename _Any>
	struct always_false_ : std::false_type {};

} // namespace spimats_detail

// ---------------------------------------------------------------------------
// spimats_options: knobs of the verification layer (the muar_opt way of spumar). They are not
// mixed with the knobs of the approximation layer (linear_solve_options / eig_options).
// ---------------------------------------------------------------------------
struct spimats_options {
	// Opt-in for the snapshot of the approximate eigenvectors (not kept by default
	// --- because a dense n x n is held when all eigenvalues are requested. For post-mortem after a throw).
	bool keep_ap_eigenvectors;
	// veigs: whether to check, by inertia, the requested rank (nearest / largest) of
	// smallest_magnitude / largest_magnitude / target_*.
	//   off     = not checked (last_verify_info.veigs_rank_certified = 0 = unchecked)
	//   record  = checked and only recorded (default. The returned values and no claim are the same as off)
	//   require = verification_error (no claim) if it cannot be proved
	// For sa / la and the Rayleigh fallback path the rank is certified, so 1 is recorded regardless of the knob.
	enum class target_rank_check_mode { off, record, require };
	target_rank_check_mode target_rank_check;

	spimats_options()
		: keep_ap_eigenvectors(false),
		  target_rank_check(target_rank_check_mode::record) {}
};

// spd_options<_T> (the knobs of is_spd) is in spmats_base/spmats_chol.hpp
// (the argument of policy_is_spd common to all policies. Visible through spmats.hpp).

// ---------------------------------------------------------------------------
// spimats_verify_info<_T>: flight recorder.
// This is a [record of the computation] and not a claim about the target matrix.
// As a mutable member it is written step by step along the progress of the verification, and
// after a throw it can be examined post-mortem from the policy object.
// Approximate values are kept as the point type std::vector<_T>: at the type level they cannot
// flow into verification-side code that expects the interval type std::vector<interval<_T>>.
// ---------------------------------------------------------------------------
template <typename _T>
struct spimats_verify_info {
	// --- snapshot of the approximation layer (kept as the point type) ---
	linear_solve_result<_T> ap_lss_result;          // lss: the whole AP result is kept
	std::vector<_T>         ap_eigenvalues;         // eig: approximate eigenvalues only (default)
	std::vector<std::vector<_T> > ap_eigenvectors;  // opt-in (spimats_options::keep_ap_eigenvectors)
	// --- computation record of the verification layer ---
	//   stage (how far it went), verification quantities (||RA-I|| etc.), reason of breakdown,
	//   trial record of is_spd ...
	// >>> USER-IMPLEMENTS [SPI-U0: options/info extension (optional)] <<<
	//     Extensions of the knobs on the spimats_options / spd_options side are also
	//     handled in the same way as this block.
	//
	// This is a [record of the computation] and not a claim about the target matrix (whether the
	// decision succeeded is carried only by the return value of is_spd / the result of lss and veigs).
	// Type convention: the record is fixed to double (even when _T != double, the value is
	// converted to double and recorded --- the precision of the flight recorder takes no part
	// in the verification). The conversion on the writing side is operator double of kv::dd / kv::mpfr
	// [checked kv/dd.hpp / kv/mpfr.hpp].

	// Progress stage: 0=not started / 1=preprocessing / 2=norm evaluation / 3=decision / 4=success
	int stage;

	// --- trial record of is_spd ---
	double spd_shift;               // adopted shift amount (fast: c / accurate: 0.8(s-M))
	double spd_rho_rad;             // interval version: upper bound M_rho of rho(rad) by Collatz
	std::vector<int> spd_scale_exp; // van der Sluis power-of-two scaling exponents (non-empty only when applied)
	int spd_collatz_iters;          // interval version: number of Collatz iterations
	bool spd_accurate_path;         // whether the accurate path was taken
	// Whether the whole scaling was abandoned because the round-trip check of the power-of-two scaling did not hold
	// (when abandoned, spd_scale_exp stays empty)
	bool spd_scale_abandoned;

	// --- record of lss ---
	double lss_g_norm_sup;          // ||G||_inf = upper endpoint of Gnorm
	double lss_t_norm_sup;          // residual norm = upper endpoint of Tnorm
	std::size_t lss_rows_done;      // number of rows completed by the row streaming

	// --- record of veigs ---
	std::size_t veigs_bisection_steps;
	std::size_t veigs_clusters;
	// Record of the entry power-of-two normalization: {a, b} (A <- 2^-a*A, B <- 2^-b*B.
	// When abandoned, {0, 0} and abandoned = true). ap_eigenvalues stays as the values after the normalization.
	std::vector<int> veigs_scale_exp;
	bool veigs_scale_abandoned;
	// The determined indices of each returned cluster (1-based, both ends inclusive, in output order.
	// Corresponds to ind_range of veigs.m) and the record of the Rayleigh fallback path.
	std::vector<std::size_t> veigs_index_lo, veigs_index_hi;
	bool veigs_rayleigh_fallback;
	// The requested count at which AP converged (which step of the ladder
	// k_req -> min(n,k+2) -> k. 0 if no step converged)
	std::size_t veigs_ap_request_count;
	// Result of the check of the requested rank (0 = unchecked / 1 = certified / -1 = could not be proved), and
	// the number of numeric factorizations (sep_eval calls) added by the check
	int veigs_rank_certified;
	std::size_t veigs_rank_check_factorizations;
	// >>> END [SPI-U0] <<<

	void clear() {
		ap_lss_result = linear_solve_result<_T>();
		ap_eigenvalues.clear();
		ap_eigenvectors.clear();
		// Initialization of the SPI-U0 extension fields.
		stage = 0;
		spd_shift = 0.0;
		spd_rho_rad = 0.0;
		spd_scale_exp.clear();
		spd_collatz_iters = 0;
		spd_accurate_path = false;
		spd_scale_abandoned = false;
		lss_g_norm_sup = 0.0;
		lss_t_norm_sup = 0.0;
		lss_rows_done = 0;
		veigs_bisection_steps = 0;
		veigs_clusters = 0;
		veigs_scale_exp.clear();
		veigs_scale_abandoned = false;
		veigs_index_lo.clear();
		veigs_index_hi.clear();
		veigs_rayleigh_fallback = false;
		veigs_ap_request_count = 0;
		veigs_rank_certified = 0;
		veigs_rank_check_factorizations = 0;
	}
};

// ---------------------------------------------------------------------------
// spimats<_T, _AP, _DP>: the interval-type (verified) policy for sparse matrices.
//   _T  : point scalar type (double / kv::dd / kv::mpfr<N> etc. Not limited to double)
//   _AP : approximate (point) sparse policy (derived from spmats<_T>. spumar is limited to T = double ---
//         the static_assert on the spumar side rejects it at entry insertion [checked, the equivalent
//         of spumar.hpp])
//   _DP : dense interval policy (entries kv::interval<_T>, provides eigsymge. Default
//         vcp::imats<_T> = imats<_T, mats2<_T>>. Switched to the fast BLAS version with
//         vcp::pidblas --- including the overrides on the derived side). The dense interval matrix is
//         built internally as matrix<kv::interval<_T>, _DP>
// index_type is derived from _AP (a user who wants to change _Index
// passes AP = spmats<T, long long>).
// Because default arguments are filled from the left (a rule of C++), AP must be given explicitly
// even when only DP is to be changed: spimats<double, vcp::spmats<double>, vcp::pdblas>.
// For convenience the alias template spimats_dp is also provided (at the end of the file).
// ---------------------------------------------------------------------------
template <typename _T,
          class _AP = vcp::spmats<_T>,             // approximate (point) sparse policy
          class _DP = vcp::imats<_T> >             // dense interval policy
class spimats : public vcp::spmats<kv::interval<_T>,
                                   typename _AP::index_type> {
public:
	typedef typename _AP::index_type index_type;   // [checked spmats.hpp]
	typedef vcp::spmats<kv::interval<_T>, index_type> base_type;
	typedef kv::interval<_T> interval_type;

	static_assert(std::is_base_of<vcp::spmats<_T, typename _AP::index_type>, _AP>::value,
		"vcp::spimats: _AP must derive from vcp::spmats<_T, _AP::index_type> (point sparse policy over the same scalar)");

	// Knobs of the verification layer (the muar_opt way of spumar. Not visible through the
	// spmatrix wrapper --- set by direct use of the policy object)
	spimats_options spi_opt;

	// Flight recorder (mutable because it is written from the const _impl
	// overrides. Not thread-safe)
	mutable spimats_verify_info<_T> last_verify_info;

	spimats() : base_type(), spi_opt(), last_verify_info() {}

	// The arithmetic operators of spmatrix (add / sub / mul / scalar operations) assign a base
	// spmats<interval<_T>> value to the policy of the result in the form
	// `static_cast<_P&>(C) = policy_add(...)` [checked, the equivalent of spmatrix.hpp].
	// A derived policy needs an entry that accepts this base->derived assignment, so it is defined
	// as an assignment to the base subobject (spi_opt / last_verify_info are
	// not changed --- the same discipline as "keep the dynamic type by assignment to the base
	// subobject" of spmats::normtwo. The ordinary copy assignment stays implicitly defined).
	spimats& operator=(const base_type& A) {
		base_type::operator=(A);
		return *this;
	}

	// -------------------------------------------------------------------
	// Eigenvalue entries with a preconditioner
	//
	// The 4 functions with M of the base spmats are non-virtual templates [checked
	// spmats_eigs.hpp];
	// they do not go through the virtual _impl of the derived class and return the values of the
	// interval Lanczos as a success as they are (bypassing the verification). Templates of the same names are defined here to
	// hide the base versions; M is passed [only to the approximation stage (AP)], and the verification stage
	// joins the same core as the versions without M. The 4 functions without M are made public again by using.
	// (1) the 4 using lines
	// -------------------------------------------------------------------
	using base_type::policy_eigs_with_info;
	using base_type::policy_eigs;
	using base_type::policy_generalized_eigs_with_info;
	using base_type::policy_generalized_eigs;

	// (2) Type test of the preconditioner, and the adapter.
	// spi_prec_accepts_point_<Prec>: true if M.apply(const vector<_T>&, vector<_T>&) is
	//   valid as an expression (C++11 expression SFINAE). A point-type M (jacobi etc.) gives true;
	//   an M that has only an apply for interval vectors gives false.
	// spi_prec_adapter_<Prec>: a thin wrapper passed to AP (sparse point). A point-type M is used as it is;
	//   for an interval-type M, r is promoted to an interval vector of width 0, M.apply is called, and
	//   the result is reduced to points by kv::mid. In both cases z is finally multiplied by scale
	//   (= 2^a, matching the scale of M to the entry power-of-two normalization. 1 before the normalization). M is only the
	//   preconditioner of the approximation stage and takes no part at all in the verification (point arithmetic is enough for the adapter).
	template <class Prec>
	struct spi_prec_accepts_point_ {
		template <class P>
		static auto test_(int) -> decltype(
			std::declval<const P&>().apply(std::declval<const std::vector<_T>&>(),
			                               std::declval<std::vector<_T>&>()),
			std::true_type());
		template <class P>
		static std::false_type test_(...);
		static const bool value = decltype(test_<Prec>(0))::value;
	};
	template <class Prec>
	struct spi_prec_adapter_ {
		const Prec* M;
		_T scale;
		void apply_(const std::vector<_T>& r, std::vector<_T>& z, std::true_type) const {
			M->apply(r, z);
		}
		void apply_(const std::vector<_T>& r, std::vector<_T>& z, std::false_type) const {
			std::vector<interval_type> ri(r.size()), zi;
			for (std::size_t i = 0; i < r.size(); i++) ri[i] = interval_type(r[i]);
			M->apply(ri, zi);
			z.resize(zi.size());
			for (std::size_t i = 0; i < zi.size(); i++) z[i] = mid(zi[i]);
		}
		void apply(const std::vector<_T>& r, std::vector<_T>& z) const {
			apply_(r, z, std::integral_constant<bool, spi_prec_accepts_point_<Prec>::value>());
			for (std::size_t i = 0; i < z.size(); i++) z[i] = z[i] * scale;
		}
	};

	// (3) The 4 functions with M. The 2 with_info functions join the verification core through
	//   spi_veigs_dispatch_ after the entry check. The 2 strict functions do the same checks of converged
	//   and of the count as the base spmats_eigs.hpp (only the wording is spimats).
	// spi_veigs_dispatch_: after the entry check (spi_veigs_entry_checks_), calls the verification core
	//   spi_veigs_core_ with M.
	template <class Prec>
	eig_result<interval_type> spi_veigs_dispatch_(const base_type& B, std::size_t k,
	                                              const eig_options<interval_type>& opt,
	                                              const Prec* M) const {
		spi_veigs_entry_checks_(B, k, opt); return spi_veigs_core_(B, k, opt, M);
	}
	template <class Prec>
	eig_result<interval_type> policy_eigs_with_info(std::size_t k,
	                                                const eig_options<interval_type>& opt,
	                                                const Prec& M) const {
		if (this->rowsize() != this->columnsize()) {
			vcp::throw_error<vcp::dimension_error>("spimats::policy_eigs_with_info: matrix must be square");
		}
		if (!this->is_finalized()) this->finalize();
		// Build B = I exactly (SPI-R3) and go to the generalized verification core (same text as override #2)
		base_type IB;
		vcp::identity_interval(this->rowsize(), IB);
		return spi_veigs_dispatch_(IB, k, opt, &M);
	}
	template <class Prec>
	eig_result<interval_type> policy_generalized_eigs_with_info(const base_type& B, std::size_t k,
	                                                            const eig_options<interval_type>& opt,
	                                                            const Prec& M) const {
		if (!this->is_finalized()) this->finalize();
		if (!B.is_finalized()) B.finalize();   // defensive (the entry check also finalizes)
		return spi_veigs_dispatch_(B, k, opt, &M);
	}
	template <class Prec>
	std::vector<interval_type> policy_eigs(std::size_t k, const eig_options<interval_type>& opt,
	                                       const Prec& M) const {
		const eig_result<interval_type> result = policy_eigs_with_info(k, opt, M);
		if (!result.converged)
			vcp::throw_error<vcp::state_error>("spimats::policy_eigs(with preconditioner): eigensolver did not converge");
		if (result.returned_real_count < k)
			vcp::throw_error<vcp::state_error>("spimats::policy_eigs(with preconditioner): insufficient eigenvalues returned");
		return result.eigenvalues;
	}
	template <class Prec>
	std::vector<interval_type> policy_generalized_eigs(const base_type& B, std::size_t k,
	                                                   const eig_options<interval_type>& opt,
	                                                   const Prec& M) const {
		const eig_result<interval_type> result = policy_generalized_eigs_with_info(B, k, opt, M);
		if (!result.converged)
			vcp::throw_error<vcp::state_error>("spimats::policy_generalized_eigs(with preconditioner): eigensolver did not converge");
		const std::size_t n = static_cast<std::size_t>(this->rowsize());
		const std::size_t k_eff = (k < n) ? k : n;
		if (result.returned_real_count < k_eff)
			vcp::throw_error<vcp::state_error>("spimats::policy_generalized_eigs(with preconditioner): insufficient eigenvalues returned");
		return result.eigenvalues;
	}

	// -------------------------------------------------------------------
	// is_spd (predicate that proves SPD)
	//
	// Returns only a bool (full parity with Rump isspd.m). A lower bound of the smallest eigenvalue is
	// not returned: a user who wants a lower bound builds A - cI / A - cB with verified interval arithmetic
	// and queries is_spd (the primitive predicate of bisection). The shift selection of
	// veigs (SPI-U5) is also assumed to use this bisection.
	//
	// Asymmetric semantics (header contract):
	//   true  = it was proved that all symmetric matrices in the interval are positive definite
	//   false = the sufficient condition does not hold. It is not a claim of "not SPD" (no claim)
	// It is a predicate, and a failure (false) is part of the normal flow such as the shift search, so
	// it does not throw. Misuse (non-square, or exactly non-symmetric in the interval version
	// [can be avoided with nosymcheck]) throws as before.
	// -------------------------------------------------------------------

	// Interval version: *this is the target (NVI outer shell. Forwards to the overload
	// that takes the target of the decision as an argument).
	bool is_spd(const spd_options<_T>& opt = spd_options<_T>()) const {
		return is_spd(static_cast<const base_type&>(*this), opt);
	}
	// Interval version: takes the target of the decision IA as an argument (used by check_spd of veigs).
	// Duties of the outer shell (non-virtual): square check (throw dimension_error), finalize,
	// clearing the fields owned by is_spd, and the exact-symmetry entry check (SPI-R4, avoided with
	// nosymcheck, throw domain_error). The body of the decision is the protected virtual _impl
	// (the entry that a derived policy can override --- it is also called virtually
	// from veigs through *this).
	bool is_spd(const base_type& IA, const spd_options<_T>& opt = spd_options<_T>()) const {
		if (IA.rowsize() != IA.columnsize())
			vcp::throw_error<vcp::dimension_error>("spimats::is_spd: matrix must be square");
		if (!IA.is_finalized()) IA.finalize();
		spi_clear_spd_fields_();
		if (IA.rowsize() == 0) {                 // n = 0: the empty matrix is vacuously positive definite
			last_verify_info.stage = 4;
			last_verify_info.spd_accurate_path = true;
			return true;
		}
		if (!opt.nosymcheck && !policy_is_symmetric(IA))
			vcp::throw_error<vcp::domain_error>("spimats::is_spd: matrix is not exactly symmetric as an interval matrix (endpoint comparison; set spd_options::nosymcheck to skip)");
		return is_spd_interval_impl_(IA, opt);
	}
	// Point version: the target is a sparse point matrix (_AP is derived from spmats<_T>, so it can be passed as it is).
	bool is_spd(const spmats<_T, index_type>& A, const spd_options<_T>& opt = spd_options<_T>()) const {
		if (A.rowsize() != A.columnsize())
			vcp::throw_error<vcp::dimension_error>("spimats::is_spd: matrix must be square");
		if (!A.is_finalized()) A.finalize();
		spi_clear_spd_fields_();
		if (A.rowsize() == 0) {                  // n = 0: the empty matrix is vacuously positive definite
			last_verify_info.stage = 4;
			last_verify_info.spd_accurate_path = true;
			return true;
		}
		return is_spd_point_impl_(A, opt);
	}
	// Overrides the body of the decision of the NVI policy_is_spd of the base spmats and
	// delegates to the interval version of is_spd with proof above (*this is the target). The scalar of the base is
	// kv::interval<_T>, so the argument type is spd_options<kv::interval<_T> > (the 2 fields are
	// copied to spd_options<_T>). It is reached from spmatrix<kv::interval<_T>, spimats<_T>>::is_spd
	// (also through spmatrix
	// the record remains in last_verify_info).
	virtual bool policy_is_spd_impl(const spd_options<kv::interval<_T> >& bopt) const override {
		spd_options<_T> opt;
		opt.nosymcheck = bopt.nosymcheck;
		opt.ordering = bopt.ordering;
		return is_spd(static_cast<const base_type&>(*this), opt);
	}

protected:
	// -------------------------------------------------------------------
	// is_spd_interval_impl_: the body of the decision of the interval version (protected virtual).
	// Does the preprocessing (midrad split, diagonal check, diagonal replacement) and calls the core
	// spi_is_spd_core_. A derived policy can override this function.
	// -------------------------------------------------------------------
	virtual bool is_spd_interval_impl_(const base_type& IA, const spd_options<_T>& opt) const {
		// >>> USER-IMPLEMENTS [SPI-U1: is_spd interval-version core (including the scaling, the upper bound of rho(rad), the shift, and the decision)] <<<
		//
		// ===============================================================
		// U1: is_spd interval version --- only the T-generic a posteriori evaluation (accurate).
		//   Preprocessing (this block) -> the core spi_is_spd_core_ (shared with the point version).
		// Normative sources:
		//   - If the diagonal of the approximate Cholesky G is nonnegative then GG^T >= 0 (positive semidefinite order); by the
		//     evaluation of E := LL^T - lambda~^2 I - GG^T, lambda(LL^T) >= lambda~^2 - rho(E), rho(E) <= ||E||_inf --- Rump 1993, Computing
		//     Suppl. 9, Section 2 Theorem 2.1 and the discussion just before it (via Golub-Van Loan
		//     Cor. 8.1.3).
		//   - Direct application to an SPD matrix: with A ~= G~G~^T, sigma~ ~= sigma_n(A), lambda~ = 0.9*sigma~,
		//     Algorithm 2.1 -> sigma_n(A) >= (lambda~^2 - emax)^{1/2} --- Rump 1993 Section 2 II).
		//   - Interval systems: Delta A := |[A] - A~|, mu := sigma_1 sigma_2 - radius norm > 0
		//     of step 6 of Algorithm 2.2 --- Rump 1993 Theorem 2.4 / Algorithm 2.2.
		//   - The 1999 version of the same theorem (s := 0.9t, s - delta > 0 => PD, sigma_n(A) >= s - ||Delta||)
		//     --- Rump 1999, Bulgak-Zenger eds., Section 4 Algorithm 4.1.
		//   - For symmetric A' in <A,R>, lambda_nu(A') >= lambda_nu(A) - ||R||, ||R|| = rho(R), Collatz
		//     rho(R) <= max_i (Rx)_i/x_i --- Rump 2006, BIT 46, p.440 (2.12) and Lemma 2.6.
		//   - If A_, whose diagonal is fixed to the lower endpoint inf, is SPD, then all symmetric matrices of [A] are SPD
		//     (A' = A'' + D_+, D_+ >= 0 diagonal) --- comment of isspd.m (trivial).
		//   - Positive definiteness is invariant under the power-of-two diagonal congruence DAD and the symmetric permutation P^T A P --- standard result (trivial).
		//   - Coefficient 0.8 (isspd.m) / stop of the inverse iteration 1e-4 / 3 retries
		//     (Rump 1993 Alg. 2.2) --- free parameters (success rate only, unrelated to the claim).
		//   - The accurate + interval branch of isspd.m (M is not included in the criterion) is
		//     not ported.
		// Rounding discipline: no rounding mode operation is written. setround(+/-1) of isspd.m is expressed by
		//   kv interval arithmetic + taking out the endpoints.
		// ===============================================================
		// ---- accurate path ----
		// [A] = <M, R> (R1 midrad_split, kv::midrad only) -> diagonal check -> replace the diagonal
		// of M by diag([A]).inf and set the diagonal of R to 0 [corresponds to: isspd.m.
		// Basis (comment in isspd.m): any symmetric A' in [A] is A' = A'' + D_+ (A'' is
		// an element of [A_], whose diagonal is fixed to the lower endpoint inf; D_+ >= 0 diagonal), so
		// isspd(A_) => isspd(A)] -> n == 1 -> the core spi_is_spd_core_(M, &R, dlow).
		// The decision is made in _T as it is (no R5 reduction to double).
		{
			typedef spmats<_T, index_type> PT_;
			const index_type n = IA.rowsize();
			last_verify_info.stage = 1;                      // preprocessing stage
			last_verify_info.spd_accurate_path = true;
			PT_ Mm, Rr;
			vcp::midrad_split(IA, Mm, Rr);
			// Diagonal check [corresponds to: isspd.m]: mid(d_i) <= 0 -> false /
			// mig(d_i) <= 0 -> false. Both use the failure-side gate !(x > 0), so
			// NaN goes to the failure side. An unstored diagonal = [0,0] gives mid = 0 and thus false. midrad /
			// mig are friends of kv::interval (resolved by ADL --- a qualified name is not possible
			// [checked kv/interval.hpp]).
			std::vector<_T> dlow(static_cast<std::size_t>(n), _T(0));
			{
				std::vector<interval_type> dv(static_cast<std::size_t>(n), interval_type(_T(0)));
				const base_type Ac = IA.as_csr();
				const std::vector<index_type>& outerv = Ac.outer_index();
				const std::vector<index_type>& innerv = Ac.inner_index();
				const std::vector<interval_type>& valv = Ac.values();
				for (index_type i = 0; i < n; i++) {
					for (index_type p = outerv[static_cast<std::size_t>(i)];
					     p < outerv[static_cast<std::size_t>(i) + 1]; p++) {
						if (innerv[static_cast<std::size_t>(p)] == i) {
							dv[static_cast<std::size_t>(i)] = valv[static_cast<std::size_t>(p)];
						}
					}
				}
				for (index_type i = 0; i < n; i++) {
					_T dm, drr;
					midrad(dv[static_cast<std::size_t>(i)], dm, drr);
					if (!(dm > _T(0))) return false;         // [corresponds to: isspd.m]
					if (!(mig(dv[static_cast<std::size_t>(i)]) > _T(0))) return false;
					dlow[static_cast<std::size_t>(i)] = dv[static_cast<std::size_t>(i)].lower();
				}
			}
			// Replace the diagonal of M by dlow (always stored because dlow > 0) and drop the diagonal of R
			// (radius 0 = unstored). Only moving values, no arithmetic.
			{
				PT_ M2, R2;
				M2.resize(n, n);
				R2.resize(n, n);
				{
					const PT_ Mc = Mm.as_csr();
					const std::vector<index_type>& outerv = Mc.outer_index();
					const std::vector<index_type>& innerv = Mc.inner_index();
					const std::vector<_T>& valv = Mc.values();
					for (index_type i = 0; i < n; i++) {
						for (index_type p = outerv[static_cast<std::size_t>(i)];
						     p < outerv[static_cast<std::size_t>(i) + 1]; p++) {
							const index_type j = innerv[static_cast<std::size_t>(p)];
							if (i != j) M2.add(i, j, valv[static_cast<std::size_t>(p)]);
						}
					}
				}
				for (index_type i = 0; i < n; i++) {
					M2.add(i, i, dlow[static_cast<std::size_t>(i)]);
				}
				{
					const PT_ Rc = Rr.as_csr();
					const std::vector<index_type>& outerv = Rc.outer_index();
					const std::vector<index_type>& innerv = Rc.inner_index();
					const std::vector<_T>& valv = Rc.values();
					for (index_type i = 0; i < n; i++) {
						for (index_type p = outerv[static_cast<std::size_t>(i)];
						     p < outerv[static_cast<std::size_t>(i) + 1]; p++) {
							const index_type j = innerv[static_cast<std::size_t>(p)];
							if (i != j) R2.add(i, j, valv[static_cast<std::size_t>(p)]);
						}
					}
				}
				M2.finalize();
				R2.finalize();
				Mm = M2;
				Rr = R2;
			}
			// Non-finite endpoint guard: if the stored off-diagonal values of M and R contain even one
			// NaN / +/-inf, false (no claim) while still in the preprocessing stage. The diagonal is left to the
			// diagonal check above (the failure-side gate of mid, mig > 0), and the true of diag [v, +inf] (v > 0)
			// is kept (the scan is placed not right after midrad_split but right after the diagonal replacement).
			// The test uses comparison operations only (!(v - v == 0) sends NaN and +/-inf to the failure side. T-generic;
			// no double cast / isfinite is written).
			if (!spi_offdiag_all_finite_(Mm) || !spi_offdiag_all_finite_(Rr)) return false;
			// n == 1 [corresponds to: isspd.m]: passing the diagonal check = the lower endpoint inf > 0, so
			// all (1x1 symmetric) matrices in [A] are positive definite.
			if (n == 1) {
				last_verify_info.stage = 4;
				return true;
			}
			return spi_is_spd_core_(Mm, &Rr, dlow, opt);
		}
		// >>> END [SPI-U1] <<<
		return false;   // not reached
	}

	// -------------------------------------------------------------------
	// is_spd_point_impl_: the body of the decision of the point version (protected virtual).
	// Extracts and checks the diagonal and calls the core spi_is_spd_core_ (R = nullptr).
	// No type guard: the same path for _T = double / kv::dd / kv::mpfr<N>.
	// -------------------------------------------------------------------
	virtual bool is_spd_point_impl_(const spmats<_T, index_type>& A, const spd_options<_T>& opt) const {
		// >>> USER-IMPLEMENTS [SPI-U2: is_spd point-version core (fast / accurate)] <<<
		//
		// ===============================================================
		// U2: is_spd point version --- only the T-generic a posteriori evaluation (accurate).
		//   Preprocessing (this block: diagonal check, n == 1) -> the core
		//   spi_is_spd_core_ (shared with the interval version; R = nullptr gives M_rho = 0).
		// Normative sources: the same as the table at the beginning of the U1 block (Rump 1993 Thm 2.1 / Alg. 2.2, Rump 1999
		//   Alg. 4.1. The point version is the specialization Delta = 0, M_rho = 0). Corresponds to the accurate branch
		//   of isspd.m (equivalent to s > ||C^T C - A|| of the criterion).
		// Rounding discipline and comparison convention: the success-declaring side uses certified comparison (x > c holds), and the
		//   failure-side gate uses the !(x > c) idiom (NaN and inf fall to the failure side). No rounding mode
		//   operation is written.
		// ===============================================================
		{
			// ---- accurate path ----
			// Diagonal d_i = A_ii (unstored is exact zero). !(d_i > 0) -> false (no claim. NaN is also on the
			// failure side) [corresponds to: isspd.m (point version: mid = mig = the value itself)] -> n == 1
			// -> the core spi_is_spd_core_(A, nullptr, dg) (no R = M_rho = 0).
			const index_type n = A.rowsize();
			last_verify_info.stage = 1;                    // preprocessing stage
			last_verify_info.spd_accurate_path = true;
			std::vector<_T> dg(static_cast<std::size_t>(n), _T(0));
			{
				const spmats<_T, index_type> Ac = A.as_csr();
				const std::vector<index_type>& outerv = Ac.outer_index();
				const std::vector<index_type>& innerv = Ac.inner_index();
				const std::vector<_T>& valv = Ac.values();
				for (index_type i = 0; i < n; i++) {
					for (index_type p = outerv[static_cast<std::size_t>(i)];
					     p < outerv[static_cast<std::size_t>(i) + 1]; p++) {
						if (innerv[static_cast<std::size_t>(p)] == i) {
							dg[static_cast<std::size_t>(i)] = valv[static_cast<std::size_t>(p)];
						}
					}
				}
			}
			for (index_type i = 0; i < n; i++) {
				if (!(dg[static_cast<std::size_t>(i)] > _T(0))) return false;
			}
			// Non-finite guard (point version): if the stored off-diagonal values contain NaN / +/-inf,
			// false (no claim) while still in the preprocessing stage. The diagonal is left to !(d_i > 0) above.
			if (!spi_offdiag_all_finite_(A)) return false;
			// n == 1 [corresponds to: isspd.m]: A_11 > 0 (exact comparison), so SPD.
			if (n == 1) {
				last_verify_info.stage = 4;                // success
				return true;
			}
			return spi_is_spd_core_(A, nullptr, dg, opt);
		}
		// >>> END [SPI-U2] <<<
		return false;   // not reached
	}

	// >>> USER-IMPLEMENTS [SPI-U2c: is_spd common core (shared by point and interval, spi_is_spd_core_)] <<<
	// -------------------------------------------------------------------
	// 2 static helpers (defensive guards that take no part in the criterion, the shift, or the residual).
	// spi_offdiag_all_finite_: whether all stored off-diagonal values of the sparse point matrix X are finite
	//   (false if it contains even one NaN / +/-inf, for which !(v - v == 0) holds.
	//   Comparison operations only, T-generic).
	// spi_perm_is_bijection_: whether the permutation of the ordering routine is a bijection of {0..n-1} (length n,
	//   range [0, n), no duplicates. The same criterion as sparse_chol_verify_permutation_ of the
	//   chol kernel).
	// -------------------------------------------------------------------
	static bool spi_offdiag_all_finite_(const spmats<_T, index_type>& X) {
		const spmats<_T, index_type> Xc = X.as_csr();
		const std::vector<index_type>& outerv = Xc.outer_index();
		const std::vector<index_type>& innerv = Xc.inner_index();
		const std::vector<_T>& valv = Xc.values();
		const index_type n = Xc.rowsize();
		for (index_type i = 0; i < n; i++) {
			for (index_type p = outerv[static_cast<std::size_t>(i)];
			     p < outerv[static_cast<std::size_t>(i) + 1]; p++) {
				if (innerv[static_cast<std::size_t>(p)] == i) continue;
				const _T& v = valv[static_cast<std::size_t>(p)];
				if (!(v - v == _T(0))) return false;
			}
		}
		return true;
	}
	static bool spi_perm_is_bijection_(const std::vector<index_type>& perm, index_type n) {
		if (n < index_type(0)) return false;
		const std::size_t un = static_cast<std::size_t>(n);
		if (perm.size() != un) return false;
		std::vector<char> seen(un, char(0));
		for (std::size_t i = 0; i < un; i++) {
			const index_type q = perm[i];
			if (q < index_type(0) || q >= n) return false;                  // out of range
			if (seen[static_cast<std::size_t>(q)] != char(0)) return false;   // duplicate
			seen[static_cast<std::size_t>(q)] = char(1);
		}
		return true;
	}

	// -------------------------------------------------------------------
	// spi_is_spd_core_: the proof core shared by point and interval (non-virtual).
	// R == nullptr is the point version (the specialization M_rho = 0).
	// Normative sources: Rump 1993 (Computing Suppl. 9, Section 2) Theorem 2.1 / Algorithm 2.2,
	//   Rump 1999 (Bulgak-Zenger eds., Section 4) Algorithm 4.1, Rump 2006 (BIT 46,
	//   p.440) (2.12) and Lemma 2.6 (Collatz). Corresponds to the
	//   interval preprocessing and the accurate branch
	//   of INTLAB isspd.m (the criterion of the interval branch is not ported).
	// Chain of claims: for any symmetric A' in [A],
	//   D P A' P^T D = M + Delta, |Delta| <= R (after scaling and permutation). ||Delta||_2 <= rho(|Delta|) <=
	//   rho(R) <= M_rho (monotonicity of Perron-Frobenius + Collatz). M = A_s + s*I + N
	//   (N >= 0 diagonal; >= is the positive semidefinite order), A_s = L_2 L_2^T - E, L_2 L_2^T >= 0 => lambda_min(M) >= s - ||E||_2 >=
	//   s - ||E||_inf (E is symmetric down to the endpoints). The criterion s - ||E||_inf > M_rho => lambda_min(A') >=
	//   lambda_min(M) - M_rho > 0. The power-of-two diagonal congruence and the symmetric permutation preserve positive definiteness. The point version is
	//   the same chain with Delta = 0, M_rho = 0 (Rump 1993 Thm 2.1 / 1999 Alg. 4.1).
	// T-genericity: only 3 points depend on the numerical computation, "E contains L_2 L_2^T - A_s", "M_rho >= rho(R)",
	//   and "the diagonal of A_s <= M_ii - s", and each of them uses only the enclosure property of the
	//   arithmetic of interval<_T> (no error model is used). L, L_2, t, s are approximate, and no
	//   assumption on their precision is made.
	// Rounding discipline: no rounding mode operation is written. setround(+/-1) of isspd.m is expressed by kv interval
	//   arithmetic + taking out the endpoints (.upper() / .lower()). In the expressions that take part in the
	//   verification, no double cast, isfinite, or fabs(double) is written. Only the approximation stage
	//   (selection of the scaling exponents) goes through double (approximation only at the end of the line).
	// Comparison convention: the success-declaring side uses certified comparison (x > c holds), and the failure-side gate uses
	//   the !(x > c) idiom (NaN and inf fall to the failure side).
	// -------------------------------------------------------------------
	bool spi_is_spd_core_(const spmats<_T, index_type>& M,
	                      const spmats<_T, index_type>* R,
	                      const std::vector<_T>& diag_low,
	                      const spd_options<_T>& opt) const {
		typedef kv::interval<_T> IT_;
		typedef spmats<_T, index_type> PT_;
		using std::abs;                                    // kv::dd / kv::mpfr use abs found by ADL
		const index_type n = M.rowsize();
		last_verify_info.stage = 1;                        // preprocessing stage
		last_verify_info.spd_accurate_path = true;         // the proof path is always accurate
		std::vector<_T> dg(diag_low);                      // diagonal (follows the scaling and the permutation)
		PT_ Awork = M.as_csr();                            // the target of the decision from here on (transformations are done on the copy)
		const bool hasR = (R != nullptr);
		PT_ Rwork;
		if (hasR) Rwork = R->as_csr();

		// --- 1. van der Sluis scaling [corresponds to: isspd.m] ---
		// Condition maxdiag/mindiag > sqrt(n); not applied under the guards maxdiag > 1e100 / mindiag <
		// 1e-100. The decision to apply and the selection of the exponents may be done with double
		// approximation (they affect only the success rate, and the claim is carried by the later stage). However, the
		// _T representation of D_ii = 2^e and the exactness of the product a_ij*D_ii*D_jj are preconditions of the claim (multiplication
		// by a power of two has no rounding within the guard range: for dd the high word is 2^e and the low word 0; mpfr is exact).
		// When an off-diagonal entry
		// falls to subnormal, falls to 0, or becomes inf, the product is not exact, and
		// R may no longer be an upper bound of the true radius (example: with r = 2^-1074 and
		// diagonal [16, 1/16], an entry of R falls to 0). Therefore the round-trip check
		// (sv*D_jj^{-1})*D_ii^{-1} == x (division by a power of two is point multiplication by the inverse 2^-e)
		// is imposed on each product sv = x*D_ii*D_jj, and if it fails for even one entry the whole scaling is abandoned and Awork / Rwork /
		// dg are used as they were (spd_scale_exp is empty, spd_scale_abandoned = true).
		// If it holds, all entries are exact power-of-two multiples and the chain of claims is unchanged. If R exists,
		// R <- D R D (nonnegativity is preserved by nonnegative * positive power of two). dlow also follows (exact).
		{
			double maxdiag = static_cast<double>(dg[0]);   // approximation only
			double mindiag = maxdiag;                      // approximation only
			for (index_type i = 1; i < n; i++) {
				const double di = static_cast<double>(dg[static_cast<std::size_t>(i)]);   // approximation only
				if (di > maxdiag) maxdiag = di;
				if (di < mindiag) mindiag = di;
			}
			if ((maxdiag / mindiag > std::sqrt(static_cast<double>(n)))
			    && !((maxdiag > 1e100) || (mindiag < 1e-100))) {   // approximation only
				// D_ii = 2^(-ceil(0.5*log2 d_i)). The exponent is fixed as an int and
				// then the power of two is built exactly by ldexp (the approximation error of log2/ceil
				// only shifts the selection of the exponent by +/-1 and does not break "D is a power of two = the multiplication is exact").
				std::vector<int> sexp(static_cast<std::size_t>(n));
				std::vector<_T> dsc(static_cast<std::size_t>(n)), dinv(static_cast<std::size_t>(n));
				for (index_type i = 0; i < n; i++) {
					const double di = static_cast<double>(dg[static_cast<std::size_t>(i)]);   // approximation only
					const int e = -static_cast<int>(std::ceil(0.5 * std::log2(di)));         // approximation only
					sexp[static_cast<std::size_t>(i)] = e;
					dsc[static_cast<std::size_t>(i)] = _T(std::ldexp(1.0, e));    // exact representation of the power of two
					dinv[static_cast<std::size_t>(i)] = _T(std::ldexp(1.0, -e));  // inverse 2^-e (exact)
				}
				// X <- D X D: stored value x_ij*D_ii*D_jj. A round-trip check is imposed on
				// each product; if it fails (drop to subnormal, drop to 0, inf), false
				// (X is not updated --- Y is built first and then assigned on the caller side).
				auto scale = [&](const PT_& X, PT_& Y) -> bool {
					const PT_ Xc = X.as_csr();
					const std::vector<index_type>& outerv = Xc.outer_index();
					const std::vector<index_type>& innerv = Xc.inner_index();
					const std::vector<_T>& valv = Xc.values();
					Y.resize(n, n);
					for (index_type i = 0; i < n; i++) {
						for (index_type p = outerv[static_cast<std::size_t>(i)];
						     p < outerv[static_cast<std::size_t>(i) + 1]; p++) {
							const index_type j = innerv[static_cast<std::size_t>(p)];
							const _T& x = valv[static_cast<std::size_t>(p)];
							const _T sv = x * dsc[static_cast<std::size_t>(i)]
								* dsc[static_cast<std::size_t>(j)];
							if (!((sv * dinv[static_cast<std::size_t>(j)]) * dinv[static_cast<std::size_t>(i)] == x)) return false;
							if (!(sv == _T(0))) Y.add(i, j, sv);
						}
					}
					Y.finalize();
					return true;
				};
				PT_ Ya, Yr;
				std::vector<_T> dg2(dg);
				bool sc_ok = scale(Awork, Ya);
				if (sc_ok && hasR) sc_ok = scale(Rwork, Yr);
				for (index_type i = 0; sc_ok && i < n; i++) {   // the diagonal follows too (with the round-trip check)
					const _T x = dg[static_cast<std::size_t>(i)];
					const _T sv = x * dsc[static_cast<std::size_t>(i)] * dsc[static_cast<std::size_t>(i)];
					if (!((sv * dinv[static_cast<std::size_t>(i)]) * dinv[static_cast<std::size_t>(i)] == x)) sc_ok = false;
					dg2[static_cast<std::size_t>(i)] = sv;
				}
				if (sc_ok) {
					last_verify_info.spd_scale_exp = sexp;     // record of the attempt
					Awork = Ya;
					if (hasR) Rwork = Yr;
					dg = dg2;
				}
				else {
					last_verify_info.spd_scale_abandoned = true;   // abandoned: the original Awork / Rwork / dg are kept
				}
			}
		}

		// --- 2. ordering preprocessing [corresponds to: isspd.m (both A and Arad are
		//  permuted)] ---
		// The permutation is applied to the matrices first (values are only moved, no arithmetic = exact), and chol always
		// runs with natural. The same symmetric permutation for M and R (SPD is invariant under the congruence P^T A P,
		// and rho(R) is also invariant under a symmetric permutation). auto_select is resolved at the same resolution point as the base chol,
		// sparse_chol_resolve_auto_ordering_()
		// (the claim is invariant under any permutation, and the ordering affects only fill and speed).
		{
			vcp::sparse_chol_ordering ord = opt.ordering;
			if (ord == vcp::sparse_chol_ordering::auto_select) {
				ord = vcp::sparse_chol_detail::sparse_chol_resolve_auto_ordering_();
			}
			if (ord != vcp::sparse_chol_ordering::natural) {
				// Pass the lower triangular (r >= c) CSC pattern to the ordering function [checked
				// tsparse_sparse_chol.hpp: the edge {r,c} is symmetrized internally]
				const PT_ Acc = Awork.as_csc();
				const std::vector<index_type>& outc = Acc.outer_index();
				const std::vector<index_type>& innc = Acc.inner_index();
				std::vector<index_type> lptr(static_cast<std::size_t>(n) + 1, index_type(0));
				std::vector<index_type> lind;
				lind.reserve(innc.size());
				for (index_type j = 0; j < n; j++) {
					lptr[static_cast<std::size_t>(j)] = static_cast<index_type>(lind.size());
					for (index_type p = outc[static_cast<std::size_t>(j)];
					     p < outc[static_cast<std::size_t>(j) + 1]; p++) {
						if (innc[static_cast<std::size_t>(p)] >= j) {
							lind.push_back(innc[static_cast<std::size_t>(p)]);
						}
					}
				}
				lptr[static_cast<std::size_t>(n)] = static_cast<index_type>(lind.size());
				std::vector<index_type> perm0;
				if (!vcp::sparse_chol_detail::sparse_chol_compute_ordering_(
					n, lptr, lind, ord, perm0)) {
					return false;   // unresolved enum (the same defense as the base) = no claim
				}
				// Bijection check of the permutation (a contract violation of the ordering routine = an anomaly of the
				// internal state, so state_error instead of no claim).
				if (!spi_perm_is_bijection_(perm0, n)) {
					vcp::throw_error<vcp::state_error>("spimats::is_spd: ordering returned a non-bijective permutation (internal state error)");
				}
				std::vector<index_type> pinv(static_cast<std::size_t>(n));
				for (index_type k = 0; k < n; k++) {       // perm0 is new->old
					pinv[static_cast<std::size_t>(perm0[static_cast<std::size_t>(k)])] = k;
				}
				// Y(pinv[r], pinv[c]) = X(r, c) (values are only moved)
				auto permute = [&](PT_& X) {
					const PT_ Xc = X.as_csc();
					const std::vector<index_type>& outv = Xc.outer_index();
					const std::vector<index_type>& innv = Xc.inner_index();
					const std::vector<_T>& valv = Xc.values();
					PT_ Y;
					Y.resize(n, n);
					for (index_type j = 0; j < n; j++) {
						for (index_type p = outv[static_cast<std::size_t>(j)];
						     p < outv[static_cast<std::size_t>(j) + 1]; p++) {
							const index_type r = innv[static_cast<std::size_t>(p)];
							Y.add(pinv[static_cast<std::size_t>(r)],
							      pinv[static_cast<std::size_t>(j)],
							      valv[static_cast<std::size_t>(p)]);
						}
					}
					Y.finalize();
					X = Y;
				};
				permute(Awork);
				if (hasR) permute(Rwork);
				std::vector<_T> dgp(static_cast<std::size_t>(n));
				for (index_type i = 0; i < n; i++) {       // the diagonal follows too
					dgp[static_cast<std::size_t>(pinv[static_cast<std::size_t>(i)])] =
						dg[static_cast<std::size_t>(i)];
				}
				dg.swap(dgp);
			}
		}

		// --- 3. M_rho: upper bound of rho(R) (Collatz iteration) [corresponds to: isspd.m] ---
		// For a nonnegative matrix R and a positive vector x, rho(R) <= max_i (Rx)_i / x_i (Collatz /
		// Perron-Frobenius --- Rump 2006 Lemma 2.6). The upper-bound property holds at every iteration, and
		// the iteration only tightens the upper bound, so the stopping condition (|M-m|/(m+M) < 0.1, limit 10
		//) concerns quality only. y = R x is evaluated in interval<_T> and .upper() is
		// taken (the interval replacement of setround(1) of isspd.m). The ratio y_i/x_i is also the .upper() of an interval division.
		// Removal of zero rows: y_i = 0 (upper endpoint exact zero) means that, on the active columns,
		// row i is empty => even if row/column i is removed, a permutation gives a block upper triangular form, and
		// the spectrum is {eigenvalues of R'} union {0} --- rho is preserved. No R -> M_rho = 0.
		_T Mrho = _T(0);
		int citer = 0;
		if (hasR) {
			Mrho = _T(2);                                  // [M = 2]
			const PT_ Rcsr = Rwork.as_csr();
			const std::vector<index_type>& outerv = Rcsr.outer_index();
			const std::vector<index_type>& innerv = Rcsr.inner_index();
			const std::vector<_T>& valv = Rcsr.values();
			std::vector<char> act(static_cast<std::size_t>(n), 1);
			std::vector<_T> x(static_cast<std::size_t>(n), _T(1));   // [x = ones]
			std::vector<_T> y(static_cast<std::size_t>(n), _T(0));
			while (true) {                                 // [while 1]
				citer++;
				// upper bound of y = R x (active rows x active columns only)
				for (index_type i = 0; i < n; i++) {
					if (!act[static_cast<std::size_t>(i)]) continue;
					IT_ acc(_T(0));
					for (index_type p = outerv[static_cast<std::size_t>(i)];
					     p < outerv[static_cast<std::size_t>(i) + 1]; p++) {
						const index_type j = innerv[static_cast<std::size_t>(p)];
						if (!act[static_cast<std::size_t>(j)]) continue;
						acc += IT_(valv[static_cast<std::size_t>(p)])
							* IT_(x[static_cast<std::size_t>(j)]);
					}
					y[static_cast<std::size_t>(i)] = acc.upper();
				}
				// removal of the rows/columns of zero components
				bool removed = false;
				for (index_type i = 0; i < n; i++) {
					if (act[static_cast<std::size_t>(i)]
					    && y[static_cast<std::size_t>(i)] == _T(0)) {   // exact zero test (permitted idiom)
						act[static_cast<std::size_t>(i)] = 0;
						removed = true;
					}
				}
				bool any_active = false;
				for (index_type i = 0; i < n; i++) {
					if (act[static_cast<std::size_t>(i)]) { any_active = true; break; }
				}
				if (!any_active) {                         // [if empty, M = 0]
					Mrho = _T(0);
					break;
				}
				// m (the observed value on the lower side) is a statistic only for the stopping test and plays no part in the
				// upper-bound property (point computation suffices). If anything was removed, m = 0.
				_T mlo = _T(0);
				bool mlo_set = removed;
				_T Mup = _T(0);
				_T ymax = _T(0);
				for (index_type i = 0; i < n; i++) {
					if (!act[static_cast<std::size_t>(i)]) continue;
					const std::size_t ui = static_cast<std::size_t>(i);
					// upper bound of the ratio (interval division + .upper()) [x = y./x]
					const _T rup = (IT_(y[ui]) / IT_(x[ui])).upper();
					// failure-side gate: a ratio of a nonnegative matrix is >= 0. NaN cannot be taken as an upper bound,
					// so no claim (inf becomes M_rho = inf and is rejected by !(t > M_rho) of the later stage)
					if (!(rup >= _T(0))) return false;
					if (rup > Mup) Mup = rup;
					const _T rlo = y[ui] / x[ui];          // statistic (for the stopping test)
					if (!mlo_set || rlo < mlo) { mlo = rlo; mlo_set = true; }
					if (y[ui] > ymax) ymax = y[ui];
				}
				Mrho = Mup;                                // the upper bound is valid at every iteration
				// x = y / max(y) (the normalization may be approximate: as long as x > 0 is kept, the next iteration also
				// holds as a Collatz upper bound). ymax is positive because the active components after the removal
				// are nonzero and nonnegative (the defense is on the failure side).
				if (!(ymax > _T(0))) return false;
				for (index_type i = 0; i < n; i++) {
					if (act[static_cast<std::size_t>(i)]) {
						x[static_cast<std::size_t>(i)] =
							y[static_cast<std::size_t>(i)] / ymax;
					}
				}
				// failure-side gate of the normalization: if !(x_i > 0) for an active component
				// (0 by underflow, or NaN), this is a path where the interval division of the next iteration becomes a division by 0,
				// so no claim, false (the Collatz assumption x > 0 has broken).
				for (index_type i = 0; i < n; i++) {
					if (act[static_cast<std::size_t>(i)]
					    && !(x[static_cast<std::size_t>(i)] > _T(0))) return false;
				}
				// stopping condition [|M-m|/(m+M) < 0.1 or iter > 10]
				if ((abs(Mup - mlo) / (mlo + Mup) < _T(0.1)) || (citer > 10)) {
					break;
				}
			}
		}
		last_verify_info.spd_rho_rad = static_cast<double>(Mrho);   // conversion to double for the record only
		last_verify_info.spd_collatz_iters = citer;

		// --- chol options (shared by the approximate Cholesky and the Cholesky after the shift) ---
		// The executor is the base spmats's own policy_chol_with_info (the order of operations is under control
		// [checked: the equivalent of spmats.hpp]), ordering = natural (already permuted in the earlier stage).
		// check_symmetry is exact (tol = 0): the chol kernel reads only the lower triangular part
		// [checked: the contract at the beginning of tsparse_sparse_chol.hpp], so letting a nonsymmetric input pass silently
		// would swap the claim for "the symmetrization of the lower triangular part = a different matrix is SPD".
		// pd_tol is the default 0 (only certified d > 0 is accepted).
		chol_options<_T> copt;
		copt.method = vcp::sparse_chol_method::auto_select;
		copt.ordering = vcp::sparse_chol_ordering::natural;
		copt.check_symmetry = true;
		copt.symmetry_tol = _T(0);

		// --- Outward (lower endpoint) construction of A_s = Awork - shift*I [corresponds to: setround(-1) of
		// isspd.m]. The diagonal A_jj - shift is computed in a kv interval and .lower() is taken =
		// the direction that guarantees A_s <= Awork - shift*I (positive semidefinite order) entry by entry. A diagonal entry whose difference is exact zero
		// is not stored (spmats invariant. A missing diagonal entry correctly falls to the false side as a certified 0 pivot of chol
		// = not_positive_definite).
		auto build_shifted = [&](const _T& shift, PT_& As) {
			const PT_* Ap; PT_ Ac_storage;
			if (Awork.is_finalized() && Awork.format() == vcp::sparse_csr) { Ap = &Awork; }
			else { Ac_storage = Awork.as_csr(); Ap = &Ac_storage; }
			const PT_& Ac = *Ap;
			const std::vector<index_type>& outerv = Ac.outer_index();
			const std::vector<index_type>& innerv = Ac.inner_index();
			const std::vector<_T>& valv = Ac.values();
			const IT_ ish(shift);
			As.clear();
			As.resize(n, n);
			for (index_type i = 0; i < n; i++) {
				for (index_type p = outerv[static_cast<std::size_t>(i)];
				     p < outerv[static_cast<std::size_t>(i) + 1]; p++) {
					const index_type j = innerv[static_cast<std::size_t>(p)];
					if (i == j) {
						const _T v = (IT_(valv[static_cast<std::size_t>(p)]) - ish).lower();
						if (!(v == _T(0))) As.add(i, j, v);
					}
					else {
						As.add(i, j, valv[static_cast<std::size_t>(p)]);
					}
				}
			}
			As.finalize();
		};

		// --- 4. Approximate Cholesky chol(Awork) = L [corresponds to: isspd.m].
		// On failure, false (this is an approximation stage, but failure = the subsequent approximations cannot be built).
		PT_ Lf;
		std::vector<index_type> cperm;
		{
			const chol_result<_T, index_type> cr0 =
				Awork.policy_chol_with_info(Lf, cperm, copt);
			if (cr0.status != vcp::sparse_chol_status::success) return false;
		}

		// --- 5. Inverse iteration t ~= lambda_min(Awork) [corresponds to: isspd.m] ---
		// This stage is entirely an approximation by point computation and is not used for verification (a comment of intent is required): whether the shift
		// value is good or bad affects only the success rate, and the claim is carried only by "chol of A_s runs to
		// completion + certified test" of 7. to 9. The C of MATLAB is upper triangular (A = C^T C), and
		// VCP has the lower triangular L (A = L L^T), so C = L^T: C\v = L^T\v (back substitution),
		// C'\v = L\v (forward substitution). There is no existing chol factor solve, so it is implemented with
		// substitution loops inside the block.
		const PT_ Lc = Lf.as_csc();
		const std::vector<index_type>& lptr = Lc.outer_index();
		const std::vector<index_type>& lind = Lc.inner_index();
		const std::vector<_T>& lval = Lc.values();
		// Validation that the diagonal of L is stored at the beginning of each column (chol contract: nonunit lower triangular
		// with a positive diagonal. Rows are in ascending order within a CSC column). A missing one gives a defensive false.
		for (index_type j = 0; j < n; j++) {
			if (lptr[static_cast<std::size_t>(j)] >= lptr[static_cast<std::size_t>(j) + 1]) return false;
			if (lind[static_cast<std::size_t>(lptr[static_cast<std::size_t>(j)])] != j) return false;
		}
		// forward substitution b <- L^{-1} b (column oriented) [corresponds to: C'\ of isspd.m]
		auto fwd = [&](std::vector<_T>& b) {
			for (index_type j = 0; j < n; j++) {
				const index_type p0 = lptr[static_cast<std::size_t>(j)];
				b[static_cast<std::size_t>(j)] /= lval[static_cast<std::size_t>(p0)];
				for (index_type p = p0 + 1; p < lptr[static_cast<std::size_t>(j) + 1]; p++) {
					b[static_cast<std::size_t>(lind[static_cast<std::size_t>(p)])] -=
						lval[static_cast<std::size_t>(p)] * b[static_cast<std::size_t>(j)];
				}
			}
		};
		// back substitution b <- L^{-T} b (inner product of column j and b) [corresponds to: C\ of isspd.m]
		auto bwd = [&](std::vector<_T>& b) {
			for (index_type j = n - 1; j >= 0; j--) {
				const index_type p0 = lptr[static_cast<std::size_t>(j)];
				_T acc = b[static_cast<std::size_t>(j)];
				for (index_type p = p0 + 1; p < lptr[static_cast<std::size_t>(j) + 1]; p++) {
					acc -= lval[static_cast<std::size_t>(p)]
						* b[static_cast<std::size_t>(lind[static_cast<std::size_t>(p)])];
				}
				b[static_cast<std::size_t>(j)] = acc / lval[static_cast<std::size_t>(p0)];
				if (j == 0) break;   // an exit that is safe even when index_type is unsigned
			}
		};
		// starting vector [corresponds to: isspd.m: y = C\(sum(abs(C),1))']
		// The i-th component of sum(abs(C),1)' = the sum of column i of |C| = the sum of row i of |L| (C = L^T).
		std::vector<_T> y(static_cast<std::size_t>(n), _T(0));
		for (index_type j = 0; j < n; j++) {
			for (index_type p = lptr[static_cast<std::size_t>(j)];
			     p < lptr[static_cast<std::size_t>(j) + 1]; p++) {
				y[static_cast<std::size_t>(lind[static_cast<std::size_t>(p)])] +=
					abs(lval[static_cast<std::size_t>(p)]);
			}
		}
		bwd(y);
		// t = n/(y^T y) [corresponds to: isspd.m]. A degenerate case (y^T y is not positive = 0/NaN) gives
		// no claim, false (failure-side gate). Passing n through double belongs to the approximation stage (exactness is not needed).
		_T yy = _T(0);
		for (index_type i = 0; i < n; i++) {
			yy += y[static_cast<std::size_t>(i)] * y[static_cast<std::size_t>(i)];
		}
		if (!(yy > _T(0))) return false;
		_T t = _T(static_cast<double>(n)) / yy;            // approximation only
		// Inverse iteration [corresponds to: isspd.m: at least 3 times + relative change 1e-4]. The iteration limit
		// 50 is a constant inside the block (a defense against divergence and NaN stagnation that isspd.m does not have. Since this is an approximation stage,
		// cutting it off does not affect the claim). The stopping test is evaluated with abs of _T.
		{
			int it = 0;
			bool notready = true;
			std::vector<_T> z(static_cast<std::size_t>(n));
			while ((notready || it < 3) && it < 50) {
				it++;
				const _T told = t;
				z = y;
				fwd(z);                                    // z = (C'\y) [corresponds to: isspd.m]
				for (index_type i = 0; i < n; i++) {
					z[static_cast<std::size_t>(i)] *= t;   // *s
				}
				y = z;
				bwd(y);                                    // y = C\z [corresponds to: isspd.m]
				_T zz = _T(0), yy2 = _T(0);
				for (index_type i = 0; i < n; i++) {
					zz  += z[static_cast<std::size_t>(i)] * z[static_cast<std::size_t>(i)];
					yy2 += y[static_cast<std::size_t>(i)] * y[static_cast<std::size_t>(i)];
				}
				if (!(yy2 > _T(0))) return false;          // a degenerate case gives no claim
				t = zz / yy2;                              // [corresponds to: isspd.m]
				notready = (abs(t - told) > _T(1e-4) * abs(t + told));
			}
		}
		// "sigma > radius" of Rump 1993 Alg. 2.2 [corresponds to: isspd.m:
		// s-M not positive]: if it does not hold, no claim, false (NaN is also on the failure side).
		if (!(t > Mrho)) return false;

		// --- 6. Shift s = M_rho + 0.8*(t - M_rho) (in the point version, M_rho = 0 gives 0.8 t =
		// equivalent to isspd.m). The coefficient 0.8 is a free parameter (success rate only).
		_T s = Mrho + _T(0.8) * (t - Mrho);
		last_verify_info.stage = 2;                        // norm/shift evaluation stage
		last_verify_info.spd_shift = static_cast<double>(s);   // conversion to double for the record only

		// --- 7. to 10. Construction of A_s -> chol(A_s) = L_2 -> E contains L_2 L_2^T - A_s -> test.
		// If it does not hold, retry with s <- M_rho + (s - M_rho)/2.
		static const int kSpiAccurateMaxRetry = 3;   // success-rate knob only; no claim depends on it
		//   (Rump 1993, Alg. 2.2: "If algorithm 2.1 does not finish successfully try smaller values")
		for (int attempt = 0; attempt <= kSpiAccurateMaxRetry; attempt++) {
			if (attempt > 0) s = Mrho + (s - Mrho) / _T(2);
			last_verify_info.spd_shift = static_cast<double>(s);   // for the record only
			// 7. A_s = Awork - s*I (lower endpoint on the diagonal) [corresponds to: isspd.m].
			//    Hence Awork = A_s + s*I + N, N >= 0 (positive semidefinite order) diagonal.
			PT_ As;
			build_shifted(s, As);
			// 8. chol(A_s) = L_2 [corresponds to: isspd.m]. On failure, retry
			PT_ L2;
			std::vector<index_type> perm2;
			const chol_result<_T, index_type> cr2 =
				As.policy_chol_with_info(L2, perm2, copt);
			if (cr2.status != vcp::sparse_chol_status::success) continue;
			// 9. The residual E contains L_2*L_2^T - A_s [corresponds to: isspd.m: norm(C'*intval(C)-A)]
			//    is evaluated by an interval accumulation loop with one-sided promotion. A point * point product is rounded to
			//    nearest and no guarantee of direction remains, so, with [one side] of the product promoted to an interval,
			//    acc += interval(l_ik)*l_jk (the 2-multiplication path of kv acceptable_n) is
			//    the theoretical minimum for enclosing the error. The subtraction keeps A_s as a point (interval - point).
			//    Symmetry: (i,j) and (j,i) fold the same set of k in the same ascending order, so E is
			//    exactly symmetric down to the endpoints --- the assumption of ||E||_2 <= ||E||_inf is kept.
			base_type E;
			{
				const PT_ L2r = L2.as_csr();
				const PT_ L2cc = L2.as_csc();
				const PT_ Asr = As.as_csr();
				const std::vector<index_type>& ro = L2r.outer_index();
				const std::vector<index_type>& ri = L2r.inner_index();
				const std::vector<_T>& rv = L2r.values();
				const std::vector<index_type>& co = L2cc.outer_index();
				const std::vector<index_type>& ci = L2cc.inner_index();
				const std::vector<_T>& cv = L2cc.values();
				const std::vector<index_type>& ao = Asr.outer_index();
				const std::vector<index_type>& ai = Asr.inner_index();
				const std::vector<_T>& av = Asr.values();
				E.resize(n, n);
				// Sparse accumulator per row (dense work array + touch list.
				// Memory O(n), reused across rows)
				std::vector<interval_type> acc(static_cast<std::size_t>(n), interval_type(_T(0)));
				std::vector<char> touched(static_cast<std::size_t>(n), 0);
				std::vector<index_type> tlist;
				for (index_type i = 0; i < n; i++) {
					tlist.clear();
					// (L_2*L_2^T)_ij = Sigma_k l_ik*l_jk: for each k of row i, scan column k
					// (= row k of L_2^T) and scatter into row i
					for (index_type p = ro[static_cast<std::size_t>(i)];
					     p < ro[static_cast<std::size_t>(i) + 1]; p++) {
						const index_type kk = ri[static_cast<std::size_t>(p)];
						const _T vik = rv[static_cast<std::size_t>(p)];
						for (index_type q = co[static_cast<std::size_t>(kk)];
						     q < co[static_cast<std::size_t>(kk) + 1]; q++) {
							const index_type j = ci[static_cast<std::size_t>(q)];
							const std::size_t uj = static_cast<std::size_t>(j);
							if (!touched[uj]) {
								touched[uj] = 1;
								acc[uj] = interval_type(_T(0));
								tlist.push_back(j);
							}
							// [required promotion] conversion to an interval on one side only
							acc[uj] += interval_type(vik) * cv[static_cast<std::size_t>(q)];
						}
					}
					// - A_s row i (mixed subtraction with the point kept as it is --- interval - point)
					for (index_type p = ao[static_cast<std::size_t>(i)];
					     p < ao[static_cast<std::size_t>(i) + 1]; p++) {
						const index_type j = ai[static_cast<std::size_t>(p)];
						const std::size_t uj = static_cast<std::size_t>(j);
						if (!touched[uj]) {
							touched[uj] = 1;
							acc[uj] = interval_type(_T(0));
							tlist.push_back(j);
						}
						acc[uj] -= av[static_cast<std::size_t>(p)];
					}
					// emit (exact [0,0] is not stored --- spmats invariant)
					for (std::size_t tt = 0; tt < tlist.size(); tt++) {
						const std::size_t uj = static_cast<std::size_t>(tlist[tt]);
						if (!(acc[uj].lower() == _T(0) && acc[uj].upper() == _T(0))) {
							E.add(i, tlist[tt], acc[uj]);
						}
						touched[uj] = 0;
					}
				}
				E.finalize();
			}
			// Interval evaluation of ||E||_inf (norminf. normtwo must not be used for verification ---
			// if symmetric, ||E||_2 <= sqrt(||E||_1 ||E||_inf) = ||E||_inf)
			base_type NB;
			E.norminf(NB);
			const interval_type nrm = NB.get(0, 0);
			last_verify_info.stage = 3;                    // test stage
			// Test: the proved lower bound s - ||E||_inf of lambda_min(M) exceeds the upper bound M_rho of the radius.
			// Certified comparison: if the upper endpoint of the right-hand side is NaN / +inf, it does not hold
			// (the no-claim side). In the point version, M_rho = 0 makes it equivalent to s > ||E|| of isspd.m.
			if (s > (nrm + IT_(Mrho)).upper()) {
				last_verify_info.stage = 4;                // success
				return true;
			}
		}
		return false;                                      // retries exhausted = no claim
	}


	// >>> END [SPI-U2c] <<<
private:
	// Initialization of the container for the is_spd outer shell: only the fields owned by is_spd.
	void spi_clear_spd_fields_() const {
		// is_spd-owned fields only. veigs counters (veigs_bisection_steps / veigs_clusters)
		// and ap_* snapshots are NOT touched: is_spd is called from inside veigs.
		last_verify_info.spd_shift = 0.0;
		last_verify_info.spd_rho_rad = 0.0;
		last_verify_info.spd_scale_exp.clear();
		last_verify_info.spd_collatz_iters = 0;
		last_verify_info.spd_accurate_path = false;
		last_verify_info.spd_scale_abandoned = false;
		last_verify_info.stage = 0;
	}

public:

	// -------------------------------------------------------------------
	// Name hiding of policy_is_symmetric (SPI-R4)
	//
	// The base one is a template member [checked spmats.hpp]
	// and so cannot be virtual. It is replaced by name hiding
	// (the same mechanism as the one imats uses for the non-virtual linearsolve of mats).
	// As always with name hiding, a call through a base reference runs the base version (the approximate test with the
	// default tol 1e-12). This does not happen in normal use of spmatrix.
	// -------------------------------------------------------------------

	// >>> REVIEW-REQUIRED [SPI-R4: exact version of policy_is_symmetric (name hiding)] <<<
	// STATUS: REVIEWED-OK (Kouta Sekine, 2026-07-26)
	// CLAIM: the version without tol returns true if and only if "for all (i,j), A_ij and A_ji coincide as intervals
	//   (the endpoint scalars coincide)" holds.
	//   An unstored entry is compared as exact [0,0], and, for the stored values, by the spmats invariant
	//   (no exact [0,0] in a finalized stored array), an entry stored on one side only
	//   always falls to the false side. For a NaN endpoint, the endpoint == becomes false (measured with double /
	//   kv::dd), which is the false side = the safe side. The scalar == of kv::mpfr<N>,
	//   too, is of the mpfr_equal_p family in the current kv [kv/mpfr.hpp], and
	//   both NaN==NaN and NaN==0 are false (rechecked.
	//   The old statement "in mpfr NaN==NaN is true" is obsolete).
	//   +/-0 are equivalent under == (true is correct: identical as values).
	// REDUCES-TO: == comparisons of endpoint scalars only (no interval arithmetic, no rounding). The scan
	//   follows the CSR + mirror-image binary search structure of the base policy_is_symmetric, and only the
	//   comparison line is replaced [checked spmats.hpp].
	// SELF-ARITHMETIC: none
	// -------------------------------------------------------------------

	// The version without tol = exact symmetry test (replaces the base's "delegate to the default tol 1e-12").
	// The requirements on Matrix are the same as in the base (it has as_csr / outer_index / inner_index / values,
	// the value type is kv::interval<_T>, and the index is index_type).
	template <class Matrix>
	bool policy_is_symmetric(const Matrix& A) const {
		if (A.rowsize() != A.columnsize()) return false;
		const auto Acsr = A.as_csr();   // as_csr() returns the base type (compiles even with Matrix = spimats). For spmatrix it returns spmatrix
		const std::vector<index_type>& outerv = Acsr.outer_index();
		const std::vector<index_type>& innerv = Acsr.inner_index();
		const std::vector<interval_type>& val = Acsr.values();
		for (index_type i = 0; i < Acsr.rowsize(); i++) {
			for (index_type p = outerv[static_cast<std::size_t>(i)];
			     p < outerv[static_cast<std::size_t>(i + 1)]; p++) {
				const index_type j = innerv[static_cast<std::size_t>(p)];
				if (i == j) continue;
				const index_type first = outerv[static_cast<std::size_t>(j)];
				const index_type last  = outerv[static_cast<std::size_t>(j + 1)];
				const typename std::vector<index_type>::const_iterator begin = innerv.begin() + first;
				const typename std::vector<index_type>::const_iterator end   = innerv.begin() + last;
				typename std::vector<index_type>::const_iterator it = std::lower_bound(begin, end, i);
				interval_type mirrored = interval_type(_T(0));   // unstored = exact [0,0] (the same value semantics as the base)
				if (it != end && *it == i)
					mirrored = val[static_cast<std::size_t>(it - innerv.begin())];
				const interval_type& a = val[static_cast<std::size_t>(p)];
				// Coincidence of endpoint scalars (the interval == of kv is certainly-equal and
				// not coincidence of endpoints)
				if (!(a.lower() == mirrored.lower() && a.upper() == mirrored.upper()))
					return false;
			}
		}
		return true;
	}

	// The version with tol = sealed (a call is rejected at compile time).
	template <class Matrix, typename _Tol>
	bool policy_is_symmetric(const Matrix& A, const _Tol& tol) const {
		static_assert(spimats_detail::always_false_<Matrix>::value,
			"vcp::spimats::policy_is_symmetric(tol): a tolerance-based symmetry check has no verified meaning on an interval matrix; extract the midpoint into the point policy (mid_for_approximation) and check there, or use the exact (no-tol) overload");
		(void)A; (void)tol;
		return false;   // not reached
	}

	// >>> END [SPI-R4] <<<

protected:
	// -------------------------------------------------------------------
	// Mixed-operation members (protected virtual, of the same form as imats)
	// The kernel bodies are in vcp/spimats_base/spimats_mixed_ops.hpp (SPI-R2).
	// These members only forward. Since _AP is fixed by the class template argument,
	// they can be made virtual as ordinary members, which leaves room for a future derived policy to replace them
	// with BLAS / parallel versions. Operators on the user-code side are not made (
	// the base has no policy_mul for different value types, and making operators requires changes to existing files).
	// When mul_iv_m etc. are added in the future, put the kernel in spimats_mixed_ops.hpp as a new
	// REVIEW-REQUIRED block (SPI-R6 or later), and add the forwarding
	// member here.
	// -------------------------------------------------------------------

	// IC = (*this) * B (sparse interval * sparse point)
	virtual void mul_im_m(const _AP& B, base_type& IC) const {
		vcp::spimats_kernel::mul_im_m(static_cast<const base_type&>(*this), B, IC);
	}
	// IC = B * (*this) (sparse point * sparse interval)
	virtual void mul_m_im(const _AP& B, base_type& IC) const {
		vcp::spimats_kernel::mul_m_im(B, static_cast<const base_type&>(*this), IC);
	}
	// IC = (*this) + B (sparse interval + sparse point. For a difference, the point side is multiplied by -1 and added)
	virtual void add_im_m(const _AP& B, base_type& IC) const {
		vcp::spimats_kernel::add_im_m(static_cast<const base_type&>(*this), B, IC);
	}
	// IC = B + (*this) (sparse point + sparse interval)
	virtual void add_m_im(const _AP& B, base_type& IC) const {
		vcp::spimats_kernel::add_m_im(B, static_cast<const base_type&>(*this), IC);
	}
	// iy = (*this) * x (sparse interval matrix * point vector: the residual A x~)
	virtual void mul_im_v(const std::vector<_T>& x, std::vector<interval_type>& iy) const {
		vcp::spimats_kernel::mul_im_v(static_cast<const base_type&>(*this), x, iy);
	}
	// iy = B * ix (sparse point matrix * interval vector: application of R. *this is not involved)
	virtual void mul_m_iv(const _AP& B, const std::vector<interval_type>& ix,
	                      std::vector<interval_type>& iy) const {
		vcp::spimats_kernel::mul_m_iv(B, ix, iy);
	}
	// iy^T = x^T * (*this) (point row vector * sparse interval matrix: row-by-row construction of RA - I)
	virtual void mul_v_im(const std::vector<_T>& x, std::vector<interval_type>& iy) const {
		vcp::spimats_kernel::mul_v_im(x, static_cast<const base_type&>(*this), iy);
	}

	// -------------------------------------------------------------------
	// Extraction of the point type of options
	// Usage convention: scalar knobs (tol etc.) are specified as degenerate intervals (point intervals).
	// The extraction to the point type _T is uniformly upper() (for a degenerate interval, equivalent to mid / lower.
	// Even if an interval with width is passed, it falls to the looser side as tol = the safe side, and a misuse
	// check is not needed). Integer, enum and bool fields are copied as they are.
	// Note: the field list is a complete mapping. If a field is added to the base
	// options, it must be added here (if the addition is missed, it runs with
	// the default value = the knob is silently ignored).
	// -------------------------------------------------------------------

	sparse_lu_options<_T> spi_extract_sparse_lu_options_(
		const sparse_lu_options<kv::interval<_T> >& o) const {
		sparse_lu_options<_T> p;
		p.method = o.method;
		p.ordering = o.ordering;
		p.pivoting = o.pivoting;
		p.absolute_pivot_tolerance = o.absolute_pivot_tolerance.upper();
		p.zero_tolerance = o.zero_tolerance.upper();
		p.near_zero_tolerance = o.near_zero_tolerance.upper();
		p.equilibration = o.equilibration;
		p.iterative_refinement = o.iterative_refinement;
		p.blas_min_block_size = o.blas_min_block_size;
		p.supernode_relaxation = o.supernode_relaxation;
		p.panel_size = o.panel_size;
		p.iterative_refinement_max_iterations = o.iterative_refinement_max_iterations;
		p.iterative_refinement_tolerance = o.iterative_refinement_tolerance.upper();
		p.supernodal_numeric_diagnostic_leftlooking = o.supernodal_numeric_diagnostic_leftlooking;
		p.supernodal_self_symbolic = o.supernodal_self_symbolic;
		p.supernodal_inplace_frontal = o.supernodal_inplace_frontal;
		p.supernodal_native_check_residual = o.supernodal_native_check_residual;
		p.supernode_panel_maxsup = o.supernode_panel_maxsup;
		return p;
	}

	linear_solve_options<_T> spi_extract_lss_options_(
		const linear_solve_options<kv::interval<_T> >& o) const {
		linear_solve_options<_T> p;
		p.method = o.method;
		p.max_iter = o.max_iter;
		p.tol = o.tol.upper();
		p.check_symmetric = o.check_symmetric;
		p.use_relative_residual = o.use_relative_residual;
		p.restart = o.restart;
		p.preconditioner = o.preconditioner;
		p.sparse_lu = spi_extract_sparse_lu_options_(o.sparse_lu);
		return p;
	}

	// -------------------------------------------------------------------
	// >>> REVIEW-REQUIRED [SPI-R6: exact detection of B=I] <<<
	// STATUS: REVIEWED-OK (Kouta Sekine, 2026-07-26)
	// CLAIM: true <=> B is the exact identity interval matrix (square, stored nnz = n, each row has
	//   exactly 1 entry, at position (i,i), and the endpoints of the value are exactly (1,1)).
	//   false makes no claim (it only flows to the generalized path, and the problem that the verification core SPI-U5
	//   sees is unchanged = a missed detection is harmless). true is a claim of exactness that is the basis of the path switch
	//   of the approximation layer (to the standard eigs), and it is on the chain of the verification.
	//   Even when true is decided wrongly, the validation of U5 rejects the wrong approximate solution, so a wrong enclosure
	//   does not come out (soundness is protected by U5), but, being a claim, it is subject to review.
	// REDUCES-TO: structure scan (CSR) + == comparisons of endpoint scalars only
	//   (no interval arithmetic, no rounding)
	// SELF-ARITHMETIC: none
	// -------------------------------------------------------------------
	// Exact test of whether B is the exact identity matrix (square, pattern = diagonal only, all diagonal entries [1,1])
	// (endpoint scalar comparisons only).
	// Use: [only the path selection of the AP call] of override #3. The generalized eigenvalue solver of the base AP,
	// [when A is non-diagonal, with the default structure=auto],
	// returns unsupported_generalized_non_diagonal even if B is the identity matrix
	// [with a diagonal A it converges even with the default, and if the symmetric hint is passed,
	// the generalized problem with a non-diagonal A + B=I also converges. The driving factor of the failure is
	// "non-diagonal A + default auto", not B=I itself].
	// The standard policy_eigs_with_info converges under the same condition (non-diagonal A, default options),
	// so a standard eigenvalue problem that came through the B=I forwarding of #2 ---
	// users normally do not pass the structure hint --- is returned, in the approximation layer, to the standard
	// policy_eigs_with_info. The form that the verification core (SPI-U5) sees stays the generalized one
	// (with the B argument), and there is no change of semantics.
	bool spi_is_exact_identity_(const spmats<kv::interval<_T>, index_type>& B) const {
		if (B.rowsize() != B.columnsize()) return false;
		if (!B.is_finalized()) B.finalize();
		const spmats<kv::interval<_T>, index_type> C = B.as_csr();
		if (C.stored_nnz() != C.rowsize()) return false;
		const std::vector<index_type>& outer = C.outer_index();
		const std::vector<index_type>& inner = C.inner_index();
		const std::vector<kv::interval<_T> >& val = C.values();
		for (index_type i = 0; i < C.rowsize(); i++) {
			const index_type p = outer[static_cast<std::size_t>(i)];
			if (outer[static_cast<std::size_t>(i) + 1] - p != 1) return false;
			if (inner[static_cast<std::size_t>(p)] != i) return false;
			const kv::interval<_T>& x = val[static_cast<std::size_t>(p)];
			if (!(x.lower() == _T(1) && x.upper() == _T(1))) return false;
		}
		return true;
	}
	// >>> END [SPI-R6] <<<

	eig_options<_T> spi_extract_eig_options_(
		const eig_options<kv::interval<_T> >& o) const {
		eig_options<_T> p;
		p.method = o.method;
		p.structure = o.structure;
		p.target = o.target;
		p.tol = o.tol.upper();
		p.shift = o.shift.upper();
		p.use_shift = o.use_shift;
		p.max_iter = o.max_iter;
		p.subspace_dim = o.subspace_dim;
		p.allow_dense_conversion = o.allow_dense_conversion;
		p.max_dense_size = o.max_dense_size;
		p.orthogonalization = o.orthogonalization;
		p.random_seed = o.random_seed;
		p.random_start = o.random_start;
		p.compute_residual_history = o.compute_residual_history;
		p.shift_invert_solver = o.shift_invert_solver;
		p.shift_invert_lu = spi_extract_sparse_lu_options_(o.shift_invert_lu);
		p.allow_complex_pairs = o.allow_complex_pairs;
		return p;
	}

	// -------------------------------------------------------------------
	// override #1: linear system, mid -> AP approximate solution -> verification (SPI-U3).
	// Reached from the non-virtual outer shell policy_lss_with_info (which guarantees finalize).
	// The strict family (policy_lss) is not overridden: the returned result always has
	// converged == true, so the base's !converged -> throw check
	// [checked spmats_lss.hpp] does not fire.
	// -------------------------------------------------------------------
	virtual linear_solve_result<kv::interval<_T> > policy_lss_with_info_impl(
		const std::vector<kv::interval<_T> >& b,
		const linear_solve_options<kv::interval<_T> >& opt) const override
	{
		// entry check (misuse -> vcp::error family. A mirror of the spumar override)
		if (this->rowsize() != this->columnsize()) {
			vcp::throw_error<vcp::dimension_error>("spimats::policy_lss_with_info: matrix must be square");
		}
		if (b.size() != static_cast<std::size_t>(this->rowsize())) {
			vcp::throw_error<vcp::dimension_error>("spimats::policy_lss_with_info: rhs dimension mismatch");
		}
		if (opt.max_iter == 0) {
			vcp::throw_error<vcp::invalid_argument>("spimats::policy_lss_with_info: max_iter must be positive");
		}
		if (!(opt.tol.upper() > _T(0))) {   // failure-side gate (written in the certified-only way)
			vcp::throw_error<vcp::invalid_argument>("spimats::policy_lss_with_info: tol must be positive");
		}
		last_verify_info.clear();

		// mid extraction (SPI-R1 mid_for_approximation: for approximate input only, must not be used
		// for verification) -> approximate solution by a direct LU solve
		_AP Amid;
		vcp::mid_for_approximation(static_cast<const base_type&>(*this), Amid);
		std::vector<_T> bmid;
		vcp::mid_for_approximation(b, bmid);

		// Reducing the LU of the earlier stage of lss to one
		// The LU factor extraction policy_lu_with_info is run only [once in total], and the same
		// factors (Lf, Uf, pperm, qperm) serve both of
		//   - xh: policy_lu_solve_with_info (forward solve)
		//   - Ri of U3: policy_lu_inverse_row_with_info (transposed solve)
		// (the two above). The knobs of the R factorization are the default values (equilibration=false --- the P A Q = L U form
		// does not support scaling [checked spmats.hpp]. The user's
		// opt.sparse_lu / method knobs do not affect how the approximate solution is made on this path).
		// Note on the quality of xh: since IR (iterative refinement) is not passed through, xh can be
		// coarse --- the quality of xh affects only the enclosure width and does not affect the verification (the full interval evaluation of the later stage)
		// (mid and xh may be arbitrary points).
		spmats<_T, index_type> Lf, Uf;
		std::vector<index_type> pperm, qperm;
		{
			const lu_extract_options<_T> lopt;   // default (equilibration=false)
			const lu_extract_result<_T, index_type> lres =
				Amid.policy_lu_with_info(Lf, Uf, pperm, qperm, lopt);
			if (!(lres.status == vcp::sparse_lu_extract_status::success)) {
				// The factorization does not stand = death of the approximation layer (neither xh nor R can be made).
				// state_error (of the same form as mats dying on a Lapack failure)
				vcp::throw_error<vcp::state_error>(
					"spimats::policy_lss_with_info: LU factorization of mid(A) failed (see last_verify_info)");
			}
		}
		std::vector<_T> xh0;
		{
			const lu_apply_result sres = Amid.policy_lu_solve_with_info(
				Lf, Uf, pperm, qperm, bmid, xh0);
			if (!(sres.status == vcp::lu_apply_status::success)) {
				vcp::throw_error<vcp::state_error>(
					"spimats::policy_lss_with_info: LU forward solve for xh failed (see last_verify_info)");
			}
		}
		// Snapshot: a whole linear_solve_result to keep
		// does not exist for a direct LU solve, so only ap_lss_result.x = xh is
		// recorded (converged / the residual diagnostic fields stay at the default values ---
		// that "x was obtained as a direct LU solve" is attested by this comment and by reaching U3.
		// The flight recorder is a record of the computation and not a claim).
		last_verify_info.ap_lss_result.x = xh0;

		// Container of result on success:
		//   x            = verified interval (the only verified value. Filled by SPI-U3)
		//   converged    = true (an AP failure and a verification failure throw before reaching here)
		//   iterations / residual_norm_* = stay at the default values (the values of the approximation layer are not copied)
		//   method       = keeps the requested value (same intent as spumar. linear_solve_result has
		//                  no string identifier field, so it stays an enum)
		linear_solve_result<kv::interval<_T> > result;
		result.converged = true;
		result.method = opt.method;

		// >>> USER-IMPLEMENTS [SPI-U3: verified lss core] <<<
		// Verified line by line by Kouta Sekine (2026-07-24).
		//
		// [Assumed flow] The sparse version of imats::linearsolve [checked vcp/imats.hpp].
		//   With x~ = ap.x (point approximate solution):
		//   (1) Build R ~ inv(mid(A)) as a dense point matrix (imats uses _P::inv()
		//       [checked]. The inverse of a sparse matrix is dense in general, so R is held in the dense frame of _DP /
		//       matrix<kv::interval<_T>, vcp::imats<_T, _DP>>.
		//       n^2 memory is added).
		//       [Note] The implementation is not the "build R as a dense point matrix" above but
		//       [row streaming]:
		//       R is not materialized; it is taken out one row at a time from a single LU factorization.
		//   (2) Interval evaluation of the residual: enclose [A]x~ with mul_im_v(x~) and subtract b
		//       -> multiply by R to obtain |R([A]x~ - b)| (of the same form as imats).
		//   (3) Construction of [RA - I]: for each i-th row of R (point row vector),
		//       enclose R_i*[A] with mul_v_im and subtract 1 from the diagonal entry
		//       (I is exact. A dense n x n interval matrix is allocated by the row-by-row construction).
		//       [Note] The implementation does not do the "a dense n x n interval matrix is allocated" above;
		//       the rows of G are not kept, and each row is
		//       folded into the abs row sum RiAe[i] (memory O(n) per row).
		//   (4) Evaluate G = ||RA - I||_inf with the base norminf and
		//       decide G.get(0,0).upper() < 1 [checked: the chain of the interval norminf,
		//       kv abs -> interval += -> ADL kv max (endpoint-by-endpoint max), is a correct
		//       enclosure. normtwo is the policy_eigs approximation + sqrt and must not be used for verification].
		//   (5) NaN defense: before the test, a finiteness check of the endpoints of the norminf result
		//       is placed. In the measurements, kv interval arithmetic did not generate
		//       NaN endpoints from finite inputs (+/-inf endpoints are generated and propagated, and the test fails on
		//       the safe side), but since this is not an exhaustive experiment, this defense is kept. The
		//       endpoint max of kv can silently drop NaN depending on the order [measured].
		//   (6) Error evaluation: composition of ||R([A]x~ - b)|| / (1 - ||RA - I||) and the componentwise evaluation
		//       by |RA - I| (that the construction is of the same form as imats has been
		//       checked. The evaluation formula is by a theorem in the style of Rump).
		//   (7) When the sufficient condition does not hold (||RA - I|| >= 1 etc.),
		//       vcp::throw_error<vcp::verification_error>(...) (no claim).
		//       Only when it holds, store x~ + the error interval in result.x and return result.
		//   If recovery (raising the precision, recomputing R, etc.) is done, do it inside this block.
		//   If it still fails after everything is exhausted, throw (the wrapper layer does not decide whether to continue).
		//
		// ===============================================================
		// U3: verified lss core (Corollary 3.2.1, row streaming)
		// Normative source: "Corollary 3.2.1".
		// Normative formula (Corollary 3.2.1): G := RA - I. If ||G||_inf < 1, then A is nonsingular and
		//   |x* - x^| <= |R(b - Ax^)| + ||R(Ax^ - b)||_inf / (1 - ||G||_inf) * (|G|e)
		//   (componentwise). It is lifted to the intervals [A], [b] by evaluating all quantities as enclosures in interval
		//   arithmetic.
		// [2 common mix-ups]
		//   (1) "Accumulate the abs-applied RiA into an n-dimensional tmp" becomes the column sum (||G||_1), so it is
		//     [not placed]. The row sum is carried by RiAe in two roles (material of ||G||_inf + the vector of the
		//     2nd term).
		//   (2) The multiplier is [Tnorm / (1 - Gnorm)] (numerator = residual norm, denominator =
		//     1 - ||G||_inf). The form Gnorm / (1 - Tnorm) is wrong.
		// Rounding discipline: no operation on the rounding mode. All compositions are kv interval arithmetic.
		// ===============================================================
		{
			const std::size_t n = static_cast<std::size_t>(this->rowsize());
			last_verify_info.stage = 1;                    // preprocessing stage (LU)

			// --- 6.1 Variables (the names match the flow) ---
			// Am / bm: approximate midpoints of [A], [b]. The earlier stage has already made them as Amid / bmid,
			// so they are bound under other names.
			// mid [may be approximate]: R and x^ may be arbitrary points, and the verification is carried entirely by the
			// interval evaluation of the later stage (mid_for_approximation is for approximate input only ---
			// as the R1 contract says, it is not used for verification).
			const _AP& Am = Amid;
			const std::vector<_T>& bm = bmid;
			(void)bm;   // bm was already consumed by the xh generation of the earlier stage
			            // (policy_lu_solve_with_info) --- the realized form of "solve bm with L,U" of the flow
			// xh: approximate solution. The xh0 that the earlier stage solved [from this L,U]
			// with policy_lu_solve_with_info is used.
			const std::vector<_T>& xh = xh0;
			if (xh.size() != n) {
				// The LU solve returned a solution of inconsistent dimension (one form of the death of the approximation layer)
				vcp::throw_error<vcp::state_error>(
					"spimats::policy_lss_with_info: approximate solution has wrong dimension");
			}

			// L, U (+ permutations p, q): the LU factors already extracted in the earlier stage
			// (the convention P Am Q = L U [checked spmats.hpp],
			// pivoting included) are [shared]. The factorization is done
			// once in total. After that, there are
			// only the transposed triangular solves per row.
			// (Explicit factors are used instead of a handle because the designated API for Ri,
			// policy_lu_inverse_row_with_info, takes explicit factors (L,U,p,q)
			// [checked spmats.hpp])

			// r = [A]*xh - [b] (flow: r. Enclose [A]*xh with R2 mul_im_v and
			// subtract [b] by interval subtraction. xh is a point, [A] [b] are intervals)
			const base_type* Ap; base_type Ac_storage;
			if (this->is_finalized() && this->format() == vcp::sparse_csr) { Ap = static_cast<const base_type*>(this); }
			else { Ac_storage = static_cast<const base_type&>(*this).as_csr(); Ap = &Ac_storage; }
			std::vector<interval_type> r(n);
			vcp::spimats_kernel::mul_im_v(*Ap, xh, r);     // [checked R2: for the residual A x~]
			for (std::size_t i = 0; i < n; i++) {
				r[i] -= b[i];
			}

			// Containers (flow: Rir / RiAe / err. RiA is the work row vector per row)
			std::vector<interval_type> Rir(n);             // Rir[i] = Ri*r
			std::vector<interval_type> RiAe(n);            // abs-applied row sum = (|G|e)_i
			std::vector<_T> Ri;                            // the i-th row of R = Am^{-1}
			std::vector<interval_type> RiA;                // Ri*[A] (row vector, reused for each row)
			// Mix-up (1): the "n-dimensional tmp accumulating the column sums" is [not placed] here.
			// Accumulating the abs-applied RiA componentwise into another vector gives Sigma_i |G_ij|
			// (column sum = material of ||G||_1), which is a mix-up with the ||G||_inf (maximum of the row sums) of Corollary 3.2.1.
			// The row sum is folded into RiAe[i] inside the row loop that follows.

			// --- 6.2 Row loop (i = 0 .. n-1. R is row-streamed) ---
			last_verify_info.stage = 2;                    // norm evaluation stage
#if VCP_SPMATS_USE_OPENMP
			// Row-parallel version. The processing of row i shares no data
			// between rows (the only sharing is const reads), and the write destinations
			// Rir[i]/RiAe[i] are disjoint per row. On success, the sequence of operations is identical, row by row, to the sequential side
			// = result.x is bit-identical in all bits. The reduction after the loop (6.3) is
			// unchanged.
			{
				// Construction of the prepared factors (once, sequential, outside the parallel region.
				// Validation, the CSC copy and the qinv construction are completed here, and inside the row loop
				// there is only the row-solve core with const reads). A construction failure
				// (violation of the structure contract) joins the same verification_error wording as
				// the "inverse-row failure at the first row" of the sequential side.
				vcp::spmats_lu_extract_detail::prepared_lu_factors_<_T, index_type> Fprep;
				{
					const vcp::lu_apply_status ps =
						vcp::spmats_lu_extract_detail::prepare_lu_factors_<_T, index_type>(
							Lf, Uf, pperm, qperm, Fprep);
					if (!(ps == vcp::lu_apply_status::success)) {
						vcp::throw_error<vcp::verification_error>(
							"spimats::policy_lss_with_info: inverse-row extraction failed (no claim)");
					}
				}
				// Finalized CSR for the raw-array overload of mul_v_im
				// (the copy is made once in total. Calling the public
				// mul_v_im inside the loop would pay for an as_csr() copy every time).
				const base_type& Acsr = *Ap;
				const std::vector<index_type>& u3_ao = Acsr.outer_index();
				const std::vector<index_type>& u3_ai = Acsr.inner_index();
				const std::vector<interval_type>& u3_av = Acsr.values();
				const index_type u3_rows = Acsr.rowsize();
				const index_type u3_cols = Acsr.columnsize();
				// Counter of completed rows: the parallel side uses atomic fetch_add (relaxed).
				// Its meaning is [the number of completed rows] (not the number reached contiguously from the beginning).
				std::atomic<std::size_t> rows_done(0);
				std::atomic<bool> caught(false);
				std::exception_ptr eptr;
				const std::ptrdiff_t pn = static_cast<std::ptrdiff_t>(n);
				// work = n x n (provisional), nested parallelism is suppressed
				const bool par_on =
					(n * n >= static_cast<std::size_t>(VCP_SPMATS_OMP_THRESHOLD))
					&& !omp_in_parallel();
#pragma omp parallel if(par_on)
				{
					// Making Ri/RiA thread-private (the work vectors
					// Ri/RiA are allocated by each thread inside the parallel region)
					std::vector<_T> Ri_t;
					std::vector<interval_type> RiA_t;
#pragma omp for schedule(static)
					for (std::ptrdiff_t ip = 0; ip < pn; ip++) {
						try {
							const std::size_t i = static_cast<std::size_t>(ip);
							// 6.2-1: Ri = (Am^{-1})_i (row-solve core of the prepared factors ---
							// shared const reads only. The sequence of operations of the transposed triangular solve is identical to the sequential side).
							// A failure goes to the verification_error side.
							const vcp::lu_apply_status rst =
								vcp::spmats_lu_extract_detail::lu_inverse_row_core_<_T, index_type>(
									Fprep, static_cast<index_type>(i), Ri_t);
							if (!(rst == vcp::lu_apply_status::success)) {
								vcp::throw_error<vcp::verification_error>(
									"spimats::policy_lss_with_info: inverse-row extraction failed (no claim)");
							}
							// 6.2-2: Rir[i] = Ri*r (the same sequence of operations as the sequential side.
							// No explicit promotion of the point factor is written)
							{
								interval_type acc(_T(0));
								for (std::size_t j = 0; j < n; j++) {
									acc += Ri_t[j] * r[j];
								}
								Rir[i] = acc;
							}
							// 6.2-3: RiA = Ri*[A] (raw-array overload ---
							// sequential implementation. It does not reach the parallel kernel = the realized form of the suppression of
							// nested parallelism).
							vcp::spimats_kernel::mul_v_im(
								Ri_t, u3_rows, u3_cols, u3_ao, u3_ai, u3_av, RiA_t);
							// Subtract [the exact 1] from RiA[i].
							RiA_t[i] -= 1;
							// abs on all components (kv abs is an interval enclosure of |.|).
							for (std::size_t j = 0; j < n; j++) {
								RiA_t[j] = abs(RiA_t[j]);
							}
							// 6.2-4: RiAe[i] = Sigma_j RiA[j] (abs-applied row sum).
							{
								interval_type rs(_T(0));
								for (std::size_t j = 0; j < n; j++) {
									rs += RiA_t[j];
								}
								RiAe[i] = rs;
							}
							// 6.2-5: progress record (for post-mortem --- not a claim)
							rows_done.fetch_add(1, std::memory_order_relaxed);
						}
						catch (...) {
							// The exception is rethrown outside the region (it is adopted once, by CAS ---
							// which row's exception is taken is unspecified = a difference in diagnostics only)
							bool expected = false;
							if (caught.compare_exchange_strong(expected, true)) {
								eptr = std::current_exception();
							}
						}
					}
				}
				// After the loop, write the final value to the member (meaning = "number of completed rows")
				last_verify_info.lss_rows_done = rows_done.load();
				if (caught.load()) std::rethrow_exception(eptr);
			}
#else
			vcp::spmats_lu_extract_detail::prepared_lu_factors_<_T, index_type> Fprep;
			{
				const vcp::lu_apply_status ps =
					vcp::spmats_lu_extract_detail::prepare_lu_factors_<_T, index_type>(
						Lf, Uf, pperm, qperm, Fprep);
				if (!(ps == vcp::lu_apply_status::success)) {
					vcp::throw_error<vcp::verification_error>(
						"spimats::policy_lss_with_info: inverse-row extraction failed (no claim)");
				}
			}
			for (std::size_t i = 0; i < n; i++) {
				// 6.2-1: extract Ri = (Am^{-1})_i (transposed triangular solves, including P/Q
				// [checked, spmats.hpp: row_i(A^{-1})^T =
				// P^T L^{-T} U^{-T} Q^T e_i]). Failure goes to the verification_error side.
				const vcp::lu_apply_status rst =
					vcp::spmats_lu_extract_detail::lu_inverse_row_core_<_T, index_type>(
						Fprep, static_cast<index_type>(i), Ri);
				if (!(rst == vcp::lu_apply_status::success)) {
					vcp::throw_error<vcp::verification_error>(
						"spimats::policy_lss_with_info: inverse-row extraction failed (no claim)");
				}
				// 6.2-2: Rir[i] = Ri*r (inner product of point * interval; direct loop inside the block).
				// No explicit promotion of the point factor is written (
				// the mixed operators of kv [numeric scalar * interval = the path dedicated to
				// acceptable_n, 2 multiplications] carry the direction guarantee).
				{
					interval_type acc(_T(0));
					for (std::size_t j = 0; j < n; j++) {
						acc += Ri[j] * r[j];
					}
					Rir[i] = acc;
				}
				// 6.2-3: RiA = Ri*[A] (R2 mul_v_im --- the header comment itself states
				// that it is for "the row-by-row construction of RA - I" [checked,
				// spimats_mixed_ops.hpp]).
				vcp::spimats_kernel::mul_v_im(Ri, *Ap, RiA);
				// Subtract [the exact 1] from RiA[i] -> row i of G = RA - I
				// (I is exact. The mixed subtraction of the integer 1 is exact on the
				// kv acceptable_n path).
				RiA[i] -= 1;
				// abs on all components (enclosure of the absolute value of an interval: kv abs is an interval enclosure of |.|).
				for (std::size_t j = 0; j < n; j++) {
					RiA[j] = abs(RiA[j]);
				}
				// 6.2-4: RiAe[i] = Sigma_j RiA[j] (row sum after abs = (|G|e)_i).
				// RiAe has [two roles]: the material of ||G||_inf by max_i + the coefficient
				// vector |G|e of the second term (mix-up (1) --- only RiAe carries the row sums).
				{
					interval_type rs(_T(0));
					for (std::size_t j = 0; j < n; j++) {
						rs += RiA[j];
					}
					RiAe[i] = rs;
				}
				// 6.2-5: progress record (for post-mortem --- not a claim)
				last_verify_info.lss_rows_done = i + 1;
			}
#endif

			// --- 6.3 Decision and assembly (all compositions are interval arithmetic --- no rounding mode operations) ---
			// No advance check of the finiteness of the endpoints is placed (no
			// double cast / isfinite is written in a T-generic block). The defense against NaN and inf is done
			//   - Gnorm side: the certified test !(sup < 1) below drops NaN/inf
			//     to the failure side as they are
			//   - Rir/err side: the exit gate (6.3-5) right after the computation of err[i]
			// by these comparison operations only.
			last_verify_info.stage = 3;                    // decision stage
			// 6.3-2: Gnorm = max_i RiAe[i] (the maximum is chosen by comparing .upper(), and
			// [kept as an interval] --- the later compositions are done in interval arithmetic.
			// By max_i lo_i >= lo*, the interval [lo*, up*] of the chosen row encloses the true ||G||_inf
			// in [max_i lo_i, up*] subset of [lo*, up*] = sound on the wide side).
			interval_type Gnorm = RiAe[0];
			for (std::size_t i = 1; i < n; i++) {
				if (RiAe[i].upper() > Gnorm.upper()) Gnorm = RiAe[i];
			}
			// The record is an implicit conversion to a double field (
			// a narrowing for the flight recorder, not used for the decision ---
			// no static_cast is written)
			last_verify_info.lss_g_norm_sup = Gnorm.upper();
			// certified test (failure-side gate !(sup < 1). NaN is also on
			// the failure side). If it does not hold: no-claim throw. This test also serves as the guarantee
			// that the denominator 1 - Gnorm is positive (if sup < 1, by the radix-2 Sterbenz-type subtraction
			// the lower endpoint of 1 - sup > 0).
			if (!(Gnorm.upper() < _T(1))) {
				vcp::throw_error<vcp::verification_error>(
					"spimats::policy_lss_with_info: ||RA - I||_inf >= 1, verification failed (no claim; see last_verify_info.lss_g_norm_sup)");
			}
			// 6.3-3: abs on all components of Rir -> Tnorm = max_i abs(Rir[i]) (chosen in the same way as
			// Gnorm: .upper() comparison, kept as an interval). abs and max are
			// fused into 1 loop (two roles in 1 scan).
			Rir[0] = abs(Rir[0]);
			interval_type Tnorm = Rir[0];
			for (std::size_t i = 1; i < n; i++) {
				Rir[i] = abs(Rir[i]);
				if (Rir[i].upper() > Tnorm.upper()) Tnorm = Rir[i];
			}
			last_verify_info.lss_t_norm_sup = Tnorm.upper();   // same as above (record by implicit conversion)
			// 6.3-4: multiplier beta = Tnorm / (1 - Gnorm) ([mix-up (2)]: numerator =
			// residual norm Tnorm, denominator = 1 - ||G||_inf. Interval division --- the denominator is
			// certified positive by the test of 6.3-2). A formula of the form Gnorm / (1 - Tnorm) is wrong.
			// The mixed subtraction of the integer 1
			// is on the kv acceptable_n path.
			const interval_type beta = Tnorm / (1 - Gnorm);
			// 6.3-5: err[i] = abs(Rir[i]) + beta * RiAe[i] (first term = componentwise
			// residual term |R(Ax^-b)|_i, second term = beta*(|G|e)_i. abs has already been applied
			// to Rir in 6.3-3). Symmetrization err[i] = [-upper, upper] (the implementation form of
			// "lower = -upper" of the flow: Corollary 3.2.1 is a componentwise upper bound of |x*-x^|,
			// so the error interval is the symmetric interval of the upper endpoint).
			std::vector<interval_type> err(n);
			for (std::size_t i = 0; i < n; i++) {
				const interval_type e = Rir[i] + beta * RiAe[i];
				const _T eu = e.upper();
				// Exit gate: the upper endpoint of err is
				// a sum of products of quantities after abs (Rir, RiAe >= 0) and the positive multiplier beta, so
				// a genuine value is always >= 0. NaN falls to the failure side by !(NaN >= 0), and
				// this is the only NaN defense of the T-generic code (no double cast / isfinite)
				// (1 comparison operation only). +inf passes
				// >= 0, but err = [-inf, +inf] is sound as an enclosure (infinite width =
				// an enclosure with zero information).
				if (!(eu >= _T(0))) {
					vcp::throw_error<vcp::verification_error>(
						"spimats::policy_lss_with_info: error bound is not a nonnegative number (no claim)");
				}
				err[i] = interval_type(-eu, eu);
			}
			// 6.3-6: result.x[i] = xh[i] + err[i] (x^ is a point -> mixed addition of point + interval
			// --- the kv acceptable_n path carries the direction guarantee).
			// solution is also duplicated, following the base convention
			// [checked, spmats_lu_factor.hpp: solution = x].
			result.x.resize(n);
			for (std::size_t i = 0; i < n; i++) {
				result.x[i] = xh[i] + err[i];
			}
			result.solution = result.x;
			last_verify_info.stage = 4;                    // success
			return result;
		}
		// >>> END [SPI-U3] <<<

		// [How to add in the future] When adding an SPD path (is_spd + energy
		// norm evaluation) or an H-matrix path (proof of invertibility by diagonal dominance),
		// implement it as a branch inside the SPI-U3 block (the verification core is chosen
		// inside U3, and the earlier stage and the initialization of the containers are shared. Do not add
		// new R blocks or overrides).
		return result;   // not reached
	}

	// -------------------------------------------------------------------
	// override #2: the standard eigenvalue problem is a forwarding layer with B = I.
	// Nothing is filled in as the equivalent of U4 (U4 = B=I forwarding, nothing filled in).
	// -------------------------------------------------------------------
	// multi-RHS verified lss
	// The same theorem and the same quantities as the single right-hand-side core (policy_lss_with_info_impl, SPI-U3)
	// are computed for m right-hand sides, sharing what can be shared:
	//   shared: LU of mid(A) (once), row streaming of R (1 pass), G = ||RA - I||_inf
	//   per column: xh_c, residual r_c = [A] xh_c - [b_c], Rir_c = R r_c, Tnorm_c, beta_c, err_c
	// The enclosure of column c is obtained by the same sequence of operations as the enclosure
	// obtained when b_c is given to the single right-hand-side core.
	// Stage structure (correspondence with the single right-hand-side core): entry check -> last_verify_info.clear() ->
	// mid(A) -> LU once (the same default lu_extract_options as the single right-hand-side core) -> xh_c per column
	// -> stage 1: r_c per column -> stage 2: row streaming, 1 pass (#if side = copy of the OpenMP branch of the
	// single right-hand-side core, #else side = serial version) -> stage 3: shared G test ->
	// Tnorm_c / beta_c / err_c / x_c per column -> stage 4.
	// last_verify_info: stage 1 to 4, lss_rows_done, lss_g_norm_sup (shared value);
	// lss_t_norm_sup and ap_lss_result.x are those of the last column.
	virtual std::vector<linear_solve_result<kv::interval<_T> > > policy_lss_multi_with_info_impl(
		const std::vector<std::vector<kv::interval<_T> > >& B,
		const linear_solve_options<kv::interval<_T> >& opt) const override
	{
		typedef kv::interval<_T> interval_type;
		// entry check (mirror of the single right-hand-side core)
		if (this->rowsize() != this->columnsize()) {
			vcp::throw_error<vcp::dimension_error>("spimats::policy_lss_multi_with_info: matrix must be square");
		}
		const std::size_t n = static_cast<std::size_t>(this->rowsize());
		const std::size_t m = B.size();
		for (std::size_t c = 0; c < m; c++) {
			if (B[c].size() != n) {
				vcp::throw_error<vcp::dimension_error>("spimats::policy_lss_multi_with_info: rhs column dimension mismatch");
			}
		}
		if (opt.max_iter == 0) {
			vcp::throw_error<vcp::invalid_argument>("spimats::policy_lss_multi_with_info: max_iter must be positive");
		}
		if (!(opt.tol.upper() > _T(0))) {   // failure-side gate (written in the certified-only style)
			vcp::throw_error<vcp::invalid_argument>("spimats::policy_lss_multi_with_info: tol must be positive");
		}
		last_verify_info.clear();
		std::vector<linear_solve_result<interval_type> > out(m);
		for (std::size_t c = 0; c < m; c++) { out[c].converged = true; out[c].method = opt.method; }
		if (m == 0) return out;

		// Earlier stage: mid extraction and LU ([once for all columns]), xh_c per column (the same as the earlier
		// stage of the single right-hand-side core: default lu_extract_options, policy_lu_with_info ->
		// policy_lu_solve_with_info)
		_AP Amid;
		vcp::mid_for_approximation(static_cast<const base_type&>(*this), Amid);
		spmats<_T, index_type> Lf, Uf;
		std::vector<index_type> pperm, qperm;
		{
			const lu_extract_options<_T> lopt;   // default (equilibration=false)
			const lu_extract_result<_T, index_type> lres =
				Amid.policy_lu_with_info(Lf, Uf, pperm, qperm, lopt);
			if (!(lres.status == vcp::sparse_lu_extract_status::success)) {
				vcp::throw_error<vcp::state_error>(
					"spimats::policy_lss_multi_with_info: LU factorization of mid(A) failed (see last_verify_info)");
			}
		}
		// Before the loop over the columns, put L, U (CSC) and A (CSR) into a form that "can be read as is" (only once).
		// How *this and the factors are stored is not changed. A local copy is used only for a matrix that does not satisfy this.
		const spmats<_T, index_type>* Lp; spmats<_T, index_type> Lc_storage;
		if (Lf.is_finalized() && Lf.format() == vcp::sparse_csc) { Lp = &Lf; }
		else { Lc_storage = Lf.as_csc(); Lp = &Lc_storage; }
		const spmats<_T, index_type>* Up; spmats<_T, index_type> Uc_storage;
		if (Uf.is_finalized() && Uf.format() == vcp::sparse_csc) { Up = &Uf; }
		else { Uc_storage = Uf.as_csc(); Up = &Uc_storage; }
		const base_type* Ap; base_type Ac_storage;
		if (this->is_finalized() && this->format() == vcp::sparse_csr) { Ap = static_cast<const base_type*>(this); }
		else { Ac_storage = static_cast<const base_type&>(*this).as_csr(); Ap = &Ac_storage; }
		std::vector<std::vector<_T> > xh(m);
#if VCP_SPMATS_USE_OPENMP
		{
			std::atomic<bool> caught(false);
			std::exception_ptr eptr;
			const std::ptrdiff_t pm = static_cast<std::ptrdiff_t>(m);
			const bool par_on =
				(m >= 2)
				&& (m * (Lp->values().size() + Up->values().size()) >= static_cast<std::size_t>(VCP_SPMATS_OMP_THRESHOLD))
				&& !omp_in_parallel();
#pragma omp parallel if(par_on)
			{
#pragma omp for schedule(static)
				for (std::ptrdiff_t cp = 0; cp < pm; cp++) {
					try {
						const std::size_t c = static_cast<std::size_t>(cp);
						std::vector<_T> bmid;
						vcp::mid_for_approximation(B[c], bmid);
						const lu_apply_result sres = Amid.policy_lu_solve_with_info(*Lp, *Up, pperm, qperm, bmid, xh[c]);
						if (!(sres.status == vcp::lu_apply_status::success)) {
							vcp::throw_error<vcp::state_error>(
								"spimats::policy_lss_multi_with_info: LU forward solve for xh failed (see last_verify_info)");
						}
						if (xh[c].size() != n) {
							vcp::throw_error<vcp::state_error>(
								"spimats::policy_lss_multi_with_info: approximate solution has wrong dimension");
						}
					}
					catch (...) {
						bool expected = false;
						if (caught.compare_exchange_strong(expected, true)) {
							eptr = std::current_exception();
						}
					}
				}
			}
			if (caught.load()) std::rethrow_exception(eptr);
		}
#else
		for (std::size_t c = 0; c < m; c++) {
			std::vector<_T> bmid;
			vcp::mid_for_approximation(B[c], bmid);
			const lu_apply_result sres = Amid.policy_lu_solve_with_info(*Lp, *Up, pperm, qperm, bmid, xh[c]);
			if (!(sres.status == vcp::lu_apply_status::success)) {
				vcp::throw_error<vcp::state_error>(
					"spimats::policy_lss_multi_with_info: LU forward solve for xh failed (see last_verify_info)");
			}
			if (xh[c].size() != n) {
				vcp::throw_error<vcp::state_error>(
					"spimats::policy_lss_multi_with_info: approximate solution has wrong dimension");
			}
		}
#endif
		last_verify_info.ap_lss_result.x = xh[m - 1];   // record (last column)

		{
			last_verify_info.stage = 1;                    // preprocessing stage (LU)
			const _AP& Am = Amid;
			// 6.1: residual r_c = [A]*xh_c - [b_c] (per column; the same sequence of operations as the single right-hand-side core)
			std::vector<std::vector<interval_type> > r(m, std::vector<interval_type>(n));
#if VCP_SPMATS_USE_OPENMP
			{
				std::atomic<bool> caught(false);
				std::exception_ptr eptr;
				const std::ptrdiff_t pm = static_cast<std::ptrdiff_t>(m);
				const bool par_on =
					(m >= 2)
					&& (m * Ap->values().size() >= static_cast<std::size_t>(VCP_SPMATS_OMP_THRESHOLD))
					&& !omp_in_parallel();
#pragma omp parallel if(par_on)
				{
#pragma omp for schedule(static)
					for (std::ptrdiff_t cp = 0; cp < pm; cp++) {
						try {
							const std::size_t c = static_cast<std::size_t>(cp);
							vcp::spimats_kernel::mul_im_v(*Ap, xh[c], r[c]);
							for (std::size_t i = 0; i < n; i++) {
								r[c][i] -= B[c][i];
							}
						}
						catch (...) {
							bool expected = false;
							if (caught.compare_exchange_strong(expected, true)) {
								eptr = std::current_exception();
							}
						}
					}
				}
				if (caught.load()) std::rethrow_exception(eptr);
			}
#else
			for (std::size_t c = 0; c < m; c++) {
				vcp::spimats_kernel::mul_im_v(*Ap, xh[c], r[c]);
				for (std::size_t i = 0; i < n; i++) {
					r[c][i] -= B[c][i];
				}
			}
#endif
			// Containers: Rir[c][i] = Ri*r_c (per column), RiAe[i] = row sum after abs (shared)
			std::vector<std::vector<interval_type> > Rir(m, std::vector<interval_type>(n));
			std::vector<interval_type> RiAe(n);

			// 6.2 Row loop (row streaming, 1 pass --- R_i is extracted only once,
			// inner products with all m residuals, the row sum of G once)
			last_verify_info.stage = 2;                    // norm evaluation stage
#if VCP_SPMATS_USE_OPENMP
			// Copy of the OpenMP branch of the single right-hand-side core. The write destinations of row i,
			// Rir[c][i] (c = 0..m-1) / RiAe[i], are disjoint for each row. No reduction across rows =
			// the values are the same also in parallel (the same argument as the single right-hand-side core).
			{
				vcp::spmats_lu_extract_detail::prepared_lu_factors_<_T, index_type> Fprep;
				{
					const vcp::lu_apply_status ps =
						vcp::spmats_lu_extract_detail::prepare_lu_factors_<_T, index_type>(
							Lf, Uf, pperm, qperm, Fprep);
					if (!(ps == vcp::lu_apply_status::success)) {
						vcp::throw_error<vcp::verification_error>(
							"spimats::policy_lss_multi_with_info: inverse-row extraction failed (no claim)");
					}
				}
				const base_type& Acsr = *Ap;
				const std::vector<index_type>& u3_ao = Acsr.outer_index();
				const std::vector<index_type>& u3_ai = Acsr.inner_index();
				const std::vector<interval_type>& u3_av = Acsr.values();
				const index_type u3_rows = Acsr.rowsize();
				const index_type u3_cols = Acsr.columnsize();
				std::atomic<std::size_t> rows_done(0);
				std::atomic<bool> caught(false);
				std::exception_ptr eptr;
				const std::ptrdiff_t pn = static_cast<std::ptrdiff_t>(n);
				const bool par_on =
					(n * n >= static_cast<std::size_t>(VCP_SPMATS_OMP_THRESHOLD))
					&& !omp_in_parallel();
#pragma omp parallel if(par_on)
				{
					std::vector<_T> Ri_t;
					std::vector<interval_type> RiA_t;
#pragma omp for schedule(static)
					for (std::ptrdiff_t ip = 0; ip < pn; ip++) {
						try {
							const std::size_t i = static_cast<std::size_t>(ip);
							// 6.2-1: Ri = (Am^{-1})_i (once)
							const vcp::lu_apply_status rst =
								vcp::spmats_lu_extract_detail::lu_inverse_row_core_<_T, index_type>(
									Fprep, static_cast<index_type>(i), Ri_t);
							if (!(rst == vcp::lu_apply_status::success)) {
								vcp::throw_error<vcp::verification_error>(
									"spimats::policy_lss_multi_with_info: inverse-row extraction failed (no claim)");
							}
							// 6.2-2: Rir[c][i] = Ri*r_c (all m columns; the same sequence of operations as the single right-hand-side core)
							for (std::size_t c = 0; c < m; c++) {
								interval_type acc(_T(0));
								for (std::size_t j = 0; j < n; j++) {
									acc += Ri_t[j] * r[c][j];
								}
								Rir[c][i] = acc;
							}
							// 6.2-3: RiA = Ri*[A] (once; raw-array overload)
							vcp::spimats_kernel::mul_v_im(
								Ri_t, u3_rows, u3_cols, u3_ao, u3_ai, u3_av, RiA_t);
							RiA_t[i] -= 1;
							for (std::size_t j = 0; j < n; j++) {
								RiA_t[j] = abs(RiA_t[j]);
							}
							// 6.2-4: RiAe[i] = Sigma_j RiA[j] (once)
							{
								interval_type rs(_T(0));
								for (std::size_t j = 0; j < n; j++) {
									rs += RiA_t[j];
								}
								RiAe[i] = rs;
							}
							// 6.2-5: progress record
							rows_done.fetch_add(1, std::memory_order_relaxed);
						}
						catch (...) {
							bool expected = false;
							if (caught.compare_exchange_strong(expected, true)) {
								eptr = std::current_exception();
							}
						}
					}
				}
				last_verify_info.lss_rows_done = rows_done.load();
				if (caught.load()) std::rethrow_exception(eptr);
			}
#else
			std::vector<_T> Ri;                            // row i of R = Am^{-1}
			std::vector<interval_type> RiA;                // Ri*[A] (row vector, reused for each row)
			vcp::spmats_lu_extract_detail::prepared_lu_factors_<_T, index_type> Fprep;
			{
				const vcp::lu_apply_status ps =
					vcp::spmats_lu_extract_detail::prepare_lu_factors_<_T, index_type>(
						Lf, Uf, pperm, qperm, Fprep);
				if (!(ps == vcp::lu_apply_status::success)) {
					vcp::throw_error<vcp::verification_error>(
						"spimats::policy_lss_multi_with_info: inverse-row extraction failed (no claim)");
				}
			}
			for (std::size_t i = 0; i < n; i++) {
				// 6.2-1: extract Ri = (Am^{-1})_i (once)
				const vcp::lu_apply_status rst =
					vcp::spmats_lu_extract_detail::lu_inverse_row_core_<_T, index_type>(
						Fprep, static_cast<index_type>(i), Ri);
				if (!(rst == vcp::lu_apply_status::success)) {
					vcp::throw_error<vcp::verification_error>(
						"spimats::policy_lss_multi_with_info: inverse-row extraction failed (no claim)");
				}
				// 6.2-2: Rir[c][i] = Ri*r_c (all m columns; the same sequence of operations as the single right-hand-side core)
				for (std::size_t c = 0; c < m; c++) {
					interval_type acc(_T(0));
					for (std::size_t j = 0; j < n; j++) {
						acc += Ri[j] * r[c][j];
					}
					Rir[c][i] = acc;
				}
				// 6.2-3: RiA = Ri*[A] (once)
				vcp::spimats_kernel::mul_v_im(Ri, *Ap, RiA);
				RiA[i] -= 1;
				for (std::size_t j = 0; j < n; j++) {
					RiA[j] = abs(RiA[j]);
				}
				// 6.2-4: RiAe[i] = Sigma_j RiA[j] (once)
				{
					interval_type rs(_T(0));
					for (std::size_t j = 0; j < n; j++) {
						rs += RiA[j];
					}
					RiAe[i] = rs;
				}
				// 6.2-5: progress record
				last_verify_info.lss_rows_done = i + 1;
			}
#endif

			// 6.3 Decision and assembly
			last_verify_info.stage = 3;                    // decision stage
			// 6.3-2: Gnorm = max_i RiAe[i] (shared; chosen in the same way as the single right-hand-side core)
			interval_type Gnorm = RiAe[0];
			for (std::size_t i = 1; i < n; i++) {
				if (RiAe[i].upper() > Gnorm.upper()) Gnorm = RiAe[i];
			}
			last_verify_info.lss_g_norm_sup = Gnorm.upper();
			if (!(Gnorm.upper() < _T(1))) {
				vcp::throw_error<vcp::verification_error>(
					"spimats::policy_lss_multi_with_info: ||RA - I||_inf >= 1, verification failed (no claim; see last_verify_info.lss_g_norm_sup)");
			}
			// Error evaluation per column (6.3-3 to 6.3-6; the same sequence of operations as the single right-hand-side core)
			_T tnorm_sup_last = _T(0);   // upper endpoint of Tnorm of the last column (for the record; written outside the loop)
#if VCP_SPMATS_USE_OPENMP
			{
				std::atomic<bool> caught(false);
				std::exception_ptr eptr;
				const std::ptrdiff_t pm = static_cast<std::ptrdiff_t>(m);
				const bool par_on =
					(m >= 2)
					&& (m * n >= static_cast<std::size_t>(VCP_SPMATS_OMP_THRESHOLD))
					&& !omp_in_parallel();
#pragma omp parallel if(par_on)
				{
#pragma omp for schedule(static)
					for (std::ptrdiff_t cp = 0; cp < pm; cp++) {
						try {
							const std::size_t c = static_cast<std::size_t>(cp);
							// 6.3-3: Tnorm_c = max_i abs(Rir[c][i]) (abs and max fused into 1 loop)
							Rir[c][0] = abs(Rir[c][0]);
							interval_type Tnorm = Rir[c][0];
							for (std::size_t i = 1; i < n; i++) {
								Rir[c][i] = abs(Rir[c][i]);
								if (Rir[c][i].upper() > Tnorm.upper()) Tnorm = Rir[c][i];
							}
							if (c == m - 1) tnorm_sup_last = Tnorm.upper();
							// 6.3-4: beta_c = Tnorm_c / (1 - Gnorm)
							const interval_type beta = Tnorm / (1 - Gnorm);
							// 6.3-5 / 6.3-6: err_c[i] = abs(Rir[c][i]) + beta_c * RiAe[i], x_c[i] = xh_c[i] + [-eu, eu]
							out[c].x.resize(n);
							for (std::size_t i = 0; i < n; i++) {
								const interval_type e = Rir[c][i] + beta * RiAe[i];
								const _T eu = e.upper();
								if (!(eu >= _T(0))) {
									vcp::throw_error<vcp::verification_error>(
										"spimats::policy_lss_multi_with_info: error bound is not a nonnegative number (no claim)");
								}
								out[c].x[i] = xh[c][i] + interval_type(-eu, eu);
							}
							out[c].solution = out[c].x;
						}
						catch (...) {
							bool expected = false;
							if (caught.compare_exchange_strong(expected, true)) {
								eptr = std::current_exception();
							}
						}
					}
				}
				if (caught.load()) std::rethrow_exception(eptr);
			}
#else
			for (std::size_t c = 0; c < m; c++) {
				// 6.3-3: Tnorm_c = max_i abs(Rir[c][i]) (abs and max fused into 1 loop)
				Rir[c][0] = abs(Rir[c][0]);
				interval_type Tnorm = Rir[c][0];
				for (std::size_t i = 1; i < n; i++) {
					Rir[c][i] = abs(Rir[c][i]);
					if (Rir[c][i].upper() > Tnorm.upper()) Tnorm = Rir[c][i];
				}
				if (c == m - 1) tnorm_sup_last = Tnorm.upper();
				// 6.3-4: beta_c = Tnorm_c / (1 - Gnorm)
				const interval_type beta = Tnorm / (1 - Gnorm);
				// 6.3-5 / 6.3-6: err_c[i] = abs(Rir[c][i]) + beta_c * RiAe[i], x_c[i] = xh_c[i] + [-eu, eu]
				out[c].x.resize(n);
				for (std::size_t i = 0; i < n; i++) {
					const interval_type e = Rir[c][i] + beta * RiAe[i];
					const _T eu = e.upper();
					if (!(eu >= _T(0))) {
						vcp::throw_error<vcp::verification_error>(
							"spimats::policy_lss_multi_with_info: error bound is not a nonnegative number (no claim)");
					}
					out[c].x[i] = xh[c][i] + interval_type(-eu, eu);
				}
				out[c].solution = out[c].x;
			}
#endif
			last_verify_info.lss_t_norm_sup = tnorm_sup_last;   // record (last column)
			last_verify_info.stage = 4;                    // success
			return out;
		}
	}

	virtual eig_result<kv::interval<_T> > policy_eigs_with_info_impl(
		std::size_t k,
		const eig_options<kv::interval<_T> >& opt) const override
	{
		if (this->rowsize() != this->columnsize()) {
			vcp::throw_error<vcp::dimension_error>("spimats::policy_eigs_with_info: matrix must be square");
		}
		// Construct B = I exactly (SPI-R3) and forward to the generalized eigenvalue override.
		// The call of the approximation layer (AP) detects B=I exactly on the #3 side and returns to the standard
		// policy_eigs_with_info (see spi_is_exact_identity_).
		base_type IB;
		vcp::identity_interval(this->rowsize(), IB);
		return policy_generalized_eigs_with_info_impl(IB, k, opt);
	}

	// -------------------------------------------------------------------
	// spi_inertia_interval_: recomputes the inertia of a 1x1 / 2x2 block diagonal D (point)
	// with the arithmetic of kv::interval<_T> (non-virtual, static. sep_eval of U5
	// calls it right after the success test of the shared kernel
	// policy_inertia_from_block_diagonal, and uses the (neg, zero) of this function for the later counting).
	// Motivation: the shared kernel (spmats_base/spmats_ldl_impl.hpp) evaluates det = dk*dk1 - e^2
	// of a 2x2 block in point arithmetic and counts by its sign.
	// For double / mpfr, multiplication and subtraction are correctly rounded and monotone, so the sign is not reversed
	// (it only collapses to 0), but kv::dd is not monotone and the sign of a nearly singular block is reversed
	// (dd random search: flipped in 199,147 of 10,800,000 cases).
	// The block structure is read in the same way as the shared kernel (diagonal (k,k), subdiagonal |i-j|=1 is
	// the mark of a 2x2 block (k,k+1), an unstored diagonal is 0, a stored value with |i-j|>1 is non-block-diagonal
	// -> false). Decision: for 2x2, with det=[dk][dk1]-[e]^2, tr=[dk]+[dk1],
	// det.lower()>0 and tr.lower()>0 -> pos 2 / det.lower()>0 and tr.upper()<0 ->
	// neg 2 / det.upper()<0 -> pos 1 neg 1 / otherwise -> zero 2. For 1x1, zero if the sign of [d]
	// is not determined. A structurally empty column is zero 1. Return false = non-block-diagonal
	// or inconsistent count (the caller drops to the failure side, return 1).
	// The interval arithmetic relies on the directed rounding of kv::interval<_T> (rdouble / rdd / rmpfr).
	// -------------------------------------------------------------------
	static bool spi_inertia_interval_(const spmats<_T, index_type>& D,
	                                  index_type& n_pos, index_type& n_neg, index_type& n_zero) {
		n_pos = index_type(0); n_neg = index_type(0); n_zero = index_type(0);
		if (D.rowsize() != D.columnsize() || D.rowsize() < index_type(0)) return false;
		if (!D.is_finalized()) D.finalize();
		const std::size_t un = static_cast<std::size_t>(D.rowsize());
		std::vector<_T> dv(un, _T(0)), ev(un > 0 ? un - 1u : 0u, _T(0));
		std::vector<char> dhas(un, char(0)), ehas(un > 0 ? un - 1u : 0u, char(0));
		{
			const std::vector<index_type>& outer = D.outer_index();
			const std::vector<index_type>& inner = D.inner_index();
			const std::vector<_T>& value = D.values();
			for (std::size_t o = 0; o < un; ++o) {
				for (index_type q = outer[o]; q < outer[o + 1u]; ++q) {
					const std::size_t i = static_cast<std::size_t>(inner[static_cast<std::size_t>(q)]);
					const _T& v = value[static_cast<std::size_t>(q)];
					if (i == o) { dv[o] = v; dhas[o] = char(1); }
					// If the subdiagonals (i, i+1) and (i+1, i) are both stored,
					// require exact equality of the values (mismatch = nonsymmetric D -> false)
					else if (i + 1u == o) { if (ehas[i] == char(0)) { ev[i] = v; ehas[i] = char(1); } else if (!(ev[i] == v)) return false; }
					else if (o + 1u == i) { if (ehas[o] == char(0)) { ev[o] = v; ehas[o] = char(1); } else if (!(ev[o] == v)) return false; }
					else return false;                                  // non-block-diagonal
				}
			}
		}
		std::size_t k = 0;
		while (k < un) {
			if (k + 1u < un && ehas[k] != char(0)) {
				// 2x2 block (k, k+1) (an unstored diagonal is 0). Once the block is
				// used, e_{k+1} must not be stored (tridiagonal chain = non-block-diagonal
				// -> false)
				if (k + 2u < un && ehas[k + 1u] != char(0)) return false;
				const kv::interval<_T> idk(dv[k]), idk1(dv[k + 1u]), ie(ev[k]);
				const kv::interval<_T> det = idk * idk1 - ie * ie;
				const kv::interval<_T> tr = idk + idk1;
				if (det.lower() > _T(0) && tr.lower() > _T(0)) { n_pos = n_pos + index_type(2); }
				else if (det.lower() > _T(0) && tr.upper() < _T(0)) { n_neg = n_neg + index_type(2); }
				else if (det.upper() < _T(0)) { n_pos = n_pos + index_type(1); n_neg = n_neg + index_type(1); }
				else { n_zero = n_zero + index_type(2); }                // sign not determined = the no-claim side
				k += 2;
			}
			else if (dhas[k] != char(0)) {
				const kv::interval<_T> idk(dv[k]);
				if (idk.lower() > _T(0)) { n_pos = n_pos + index_type(1); }
				else if (idk.upper() < _T(0)) { n_neg = n_neg + index_type(1); }
				else { n_zero = n_zero + index_type(1); }
				k += 1;
			}
			else { n_zero = n_zero + index_type(1); k += 1; }            // structurally empty column
		}
		return static_cast<std::size_t>(n_pos + n_neg + n_zero) == un;
	}

	// -------------------------------------------------------------------
	// override #3: generalized eigenvalue problem, mid -> AP approximate eigenpairs -> verification (SPI-U5).
	// The entry check is in spi_veigs_entry_checks_, and the body is in
	// spi_veigs_core_<Prec>(B, k, opt, M). _impl (without M) goes through the same core
	// with M = null, and the entry with M (spi_veigs_dispatch_ in the public section) with M non-null
	// (M is passed only to the approximation stage).
	// -------------------------------------------------------------------
	void spi_veigs_entry_checks_(const base_type& B, std::size_t k,
	                             const eig_options<interval_type>& opt) const
	{
		// entry check (misuse -> vcp::error family)
		if (this->rowsize() != this->columnsize()) {
			vcp::throw_error<vcp::dimension_error>("spimats::policy_generalized_eigs_with_info: matrix must be square");
		}
		if (B.rowsize() != B.columnsize()) {
			vcp::throw_error<vcp::dimension_error>("spimats::policy_generalized_eigs_with_info: B must be square");
		}
		if (B.rowsize() != this->rowsize()) {
			vcp::throw_error<vcp::dimension_error>("spimats::policy_generalized_eigs_with_info: matrix sizes must match");
		}
		if (k == 0) {
			vcp::throw_error<vcp::invalid_argument>("spimats::policy_generalized_eigs_with_info: requested count must be positive");
		}
		if (opt.max_iter == 0) {
			vcp::throw_error<vcp::invalid_argument>("spimats::policy_generalized_eigs_with_info: max_iter must be positive");
		}
		if (!(opt.tol.upper() > _T(0))) {   // failure-side gate (written in the certified-only style)
			vcp::throw_error<vcp::invalid_argument>("spimats::policy_generalized_eigs_with_info: tol must be positive");
		}
		if (!B.is_finalized()) B.finalize();   // already finalized if coming through the base outer shell (defensive)
		// Symmetry check at entry: domain_error unless [A] and [B] are exactly
		// symmetric as interval matrices (endpoints equal). veigs.m assumes symmetry.
		// No knob corresponding to nosymcheck is provided.
		if (!policy_is_symmetric(static_cast<const base_type&>(*this)) || !policy_is_symmetric(B)) {
			vcp::throw_error<vcp::domain_error>("spimats::policy_generalized_eigs_with_info: A (or B) is not exactly symmetric as an interval matrix");
		}
	}

	virtual eig_result<kv::interval<_T> > policy_generalized_eigs_with_info_impl(
		const spmats<kv::interval<_T>, index_type>& B,
		std::size_t k,
		const eig_options<kv::interval<_T> >& opt) const override
	{
		spi_veigs_entry_checks_(B, k, opt);
		return spi_veigs_core_(B, k, opt, (const identity_preconditioner<_T>*)0);
	}

	// -------------------------------------------------------------------
	// Helpers for the power-of-two normalization at entry (non-virtual, static).
	// spi_max_abs_exp_: for max|x| = m*2^e (m in [1/2, 1)) over the endpoints of all stored entries of X,
	//   returns e - 1 (max|x| after normalization is in [1, 2)). For a zero matrix, non-finite values, or values outside
	//   the representable range of double, returns 0 (no normalization). The choice of the exponent may be approximate (approximation
	//   only --- the claim is carried by the round-trip check and interval arithmetic).
	// spi_scale_pow2_: builds Y = 2^e*X by point multiplication of each endpoint, and imposes at each endpoint the round-trip check
	//   (x*2^e)*2^-e == x (point multiplication in both directions). If it fails for even 1 entry
	//   (falling to subnormal, falling to 0, inf), returns false (the caller gives up the normalization).
	//   If it holds, each entry of Y is exactly 2^e times the entry of X, and as intervals
	//   the problem is equivalent (the eigenvalues are exactly 2^e times).
	// -------------------------------------------------------------------
	static int spi_max_abs_exp_(const base_type& X) {
		const base_type Xc = X.as_csr();
		const std::vector<interval_type>& valv = Xc.values();
		double mx = 0.0;                                   // approximation only
		for (std::size_t p = 0; p < valv.size(); p++) {
			const double lo = static_cast<double>(valv[p].lower());   // approximation only
			const double up = static_cast<double>(valv[p].upper());   // approximation only
			if (!(lo == lo) || !(up == up)) return 0;      // NaN -> no normalization
			const double alo = (lo < 0.0) ? -lo : lo;
			const double aup = (up < 0.0) ? -up : up;
			if (alo > mx) mx = alo;
			if (aup > mx) mx = aup;
		}
		if (!(mx > 0.0) || !(mx - mx == 0.0)) return 0;   // zero matrix / inf -> no normalization
		int e = 0;
		(void)std::frexp(mx, &e);                          // mx = m*2^e, m in [1/2, 1)
		e = e - 1;
		if (e > 1000 || e < -1000) return 0;               // only the range where both of 2^+/-e are normal numbers
		return e;
	}
	static bool spi_scale_pow2_(const base_type& X, int e, base_type& Y) {
		const _T s = _T(std::ldexp(1.0, e));              // 2^e (exact)
		const _T si = _T(std::ldexp(1.0, -e));            // 2^-e (exact)
		const base_type Xc = X.as_csr();
		const std::vector<index_type>& outerv = Xc.outer_index();
		const std::vector<index_type>& innerv = Xc.inner_index();
		const std::vector<interval_type>& valv = Xc.values();
		const index_type n = Xc.rowsize();
		Y.resize(n, Xc.columnsize());
		for (index_type i = 0; i < n; i++) {
			for (index_type p = outerv[static_cast<std::size_t>(i)];
			     p < outerv[static_cast<std::size_t>(i) + 1]; p++) {
				const interval_type& x = valv[static_cast<std::size_t>(p)];
				const _T lo = x.lower() * s;
				const _T up = x.upper() * s;
				if (!(lo * si == x.lower()) || !(up * si == x.upper())) return false;   // round-trip check
				Y.add(i, innerv[static_cast<std::size_t>(p)], interval_type(lo, up));
			}
		}
		Y.finalize();
		return true;
	}
	static bool spi_scale_pow2_scalar_(const _T& x, int e, _T& y) {
		const _T s = _T(std::ldexp(1.0, e));
		const _T si = _T(std::ldexp(1.0, -e));
		y = x * s;
		return (y * si == x);
	}

	// Verification core. M is used only for the AP call.
	template <class Prec>
	eig_result<kv::interval<_T> > spi_veigs_core_(
		const base_type& B_in,
		std::size_t k,
		const eig_options<kv::interval<_T> >& opt_in,
		const Prec* M) const
	{
		last_verify_info.clear();

		// Power-of-2 normalization at entry: A' = 2^-a*A, B' = 2^-b*B (a, b are
		// the binary exponents of max|endpoint|, 0 for a zero matrix). All later processing (mid extraction, AP,
		// shift LDL, separation, Rough, Lehmann) is done with the normalized (A', B'), and
		// the eigenvalues are mu = lambda*2^(b-a) (exact), so the output is restored by lambda = mu*2^(a-b)
		// (interval multiplication --- always an enclosure). The shift sigma is also converted to the mu scale
		// sigma' = sigma*2^(b-a) and passed (point multiplication + round-trip check). If even one round-trip check fails,
		// the whole normalization is given up and a = b = 0 (record veigs_scale_abandoned).
		// Multiplication by a power of two has no rounding (checked by the round-trip check), so it is equivalent
		// as an interval problem, and the claim does not change.
		int sc_a = spi_max_abs_exp_(static_cast<const base_type&>(*this));
		int sc_b = spi_max_abs_exp_(B_in);
		base_type IAn, IBn;
		eig_options<kv::interval<_T> > opt_n = opt_in;
		bool sc_ok = (sc_a != 0 || sc_b != 0);
		if (sc_ok) sc_ok = spi_scale_pow2_(static_cast<const base_type&>(*this), -sc_a, IAn);
		if (sc_ok) sc_ok = spi_scale_pow2_(B_in, -sc_b, IBn);
		if (sc_ok) {                                   // AP refers to sigma as the center of target_* regardless of use_shift
			_T lo_s, up_s;
			sc_ok = spi_scale_pow2_scalar_(opt_in.shift.lower(), sc_b - sc_a, lo_s)
			     && spi_scale_pow2_scalar_(opt_in.shift.upper(), sc_b - sc_a, up_s);
			if (sc_ok) opt_n.shift = interval_type(lo_s, up_s);
		}
		if (!sc_ok) {
			last_verify_info.veigs_scale_abandoned = (sc_a != 0 || sc_b != 0);
			sc_a = 0; sc_b = 0;
			IAn = static_cast<const base_type&>(*this).as_csr();
			IBn = B_in.as_csr();
			opt_n = opt_in;
		}
		last_verify_info.veigs_scale_exp.assign(2, 0);
		last_verify_info.veigs_scale_exp[0] = sc_a;
		last_verify_info.veigs_scale_exp[1] = sc_b;
		const base_type& B = IBn;                          // from here on, B / IA are the normalized ones
		const eig_options<kv::interval<_T> >& opt = opt_n;
		const interval_type restore_scale(_T(std::ldexp(1.0, sc_a - sc_b)));   // 2^(a-b) (exact)
		const _T prec_scale = _T(std::ldexp(1.0, sc_a));                      // 2^a for the adapter

		// mid extraction (SPI-R1) -> approximate eigenpairs by AP.
		// When B is the exact identity matrix (including the B=I forwarding of #2), only the approximation layer is
		// returned to the standard policy_eigs_with_info (because the generalized solver of the base AP returns
		// failure to converge even for B=I; see the comment of spi_is_exact_identity_. The form seen by the
		// verification core SPI-U5 remains the generalized one).
		_AP Amid;
		vcp::mid_for_approximation(IAn, Amid);
		eig_options<_T> popt = spi_extract_eig_options_(opt);   // below, only the values "left to the library" are filled in
		// The shift LDL handle and the workspace are constructed function-locally
		// right after the extraction of Amid/Bmid (no class member or
		// static is added). The options are the default (ldl_shift_default_options).
		// The sigma-independent steps (conversion, certified symmetry check, pattern
		// merge, ordering, symbolic) are executed only once here, and for each lambda of the later-stage
		// sep_eval only the value assembly + numeric remain.
		// When B is the exact identity matrix (including the B=I forwarding of #2), the form with B omitted
		// (A - sigma*I) is used.
		vcp::ldl_shift_handle<_T, index_type> sh;
		typename vcp::ldl_shift_handle<_T, index_type>::workspace_type sh_ws;
		eig_result<_T> ap;
		// If M is non-null, wrap it in the adapter and go to the entry of AP with M
		// (the preconditioned shift-invert path of the base spmats_eigs.hpp). If null,
		// as before. If AP with M returns converged=false (unsupported method etc.),
		// it falls to the usual state_error below.
		spi_prec_adapter_<Prec> prec_ad;
		prec_ad.M = M;
		prec_ad.scale = prec_scale;                        // (A' - sigma'B')^{-1} = 2^a*(A - sigma*B)^{-1}
		// Number requested from AP [corresponds to: veigs.m]: if k = 1,
		// min(10, n); otherwise min(n, k + 2). The extra approximations are used as real anchors at the
		// boundary outside the selected set S (artificial anchors only at the true ends of the list).
		// result.requested_count remains k.
		const std::size_t n_sz = static_cast<std::size_t>(this->rowsize());
		const std::size_t k_req = (k == 1) ? ((n_sz < 10) ? n_sz : std::size_t(10))
		                                   : ((n_sz < k + 2) ? n_sz : k + 2);
		// Ladder of the requested number k_req -> min(n, k + 2) -> k (duplicates are skipped): the Lanczos family
		// of the base AP may, when the requested number is close to n / large, return failure to converge with
		// "exhausted orthogonal starting vectors" or "mv_budget exhausted"
		// (a difference from MATLAB eigs, on which veigs.m relies); in that case it retries with a smaller
		// number so as not to lose an input that passed with k. The first converged result is
		// adopted (only the number of approximations decreases; the form of the claim is unchanged). If all stages
		// fail to converge, the usual state_error.
		const std::size_t k_ladder[3] = { k_req, (n_sz < k + 2) ? n_sz : k + 2, k };
		const bool b_is_identity = spi_is_exact_identity_(B);
		_AP Bmid;
		if (!b_is_identity) vcp::mid_for_approximation(B, Bmid);
		// The shift handle is constructed before the approximation stage (it is used for the inertia
		// computation that decides sigma of the approximation stage). The no-claim for the invalid case is
		// thrown after the convergence check of the approximation stage.
		if (b_is_identity) {
			sh = Amid.policy_ldl_shift_setup_with_info(
				vcp::ldl_shift_default_options<_T>());
		}
		else {
			sh = Amid.policy_ldl_shift_setup_with_info(
				Bmid, vcp::ldl_shift_default_options<_T>());
		}
		// Approximate value lambda~_B of lambda_min(B) [corresponds to: veigs.m
		// eigs(mid(B),1,'smallestabs'). 'smallestabs' of MATLAB is the shift-invert
		// with sigma = 0]. How it is computed: first compute it by
		// smallest_magnitude without shift. Only when that does not converge and n is larger than the threshold
		// of the point solver for switching to dense (vcp::eig_auto_dense_threshold),
		// recompute it with use_shift = true, shift = 0. At or below the threshold it is not recomputed
		// (dense path). Reason for the order: the shift-invert with sigma = 0 is effective when B is
		// ill-conditioned, but when B is well-conditioned and the eigenvalues on the smallest side are clustered,
		// the spectrum of B^{-1} is also clustered and it does not converge, losing an input that was obtained without shift.
		// It is computed only once here and used for both sigma of the shift-invert below and lb0 of the
		// lambda_B_min block in the later stage. The no-claim of the failure (lambda_min(B) approximation failed) is
		// thrown in the lambda_B_min block. The approximate value is a hint, and the certification is the
		// search by is_spd in the later stage.
		_T e1_lamB = _T(1);
		bool e1_lamB_ok = true;
		if (!b_is_identity) {
			eig_options<_T> bo;
			bo.target = vcp::eig_target::smallest_magnitude;   // 'smallestabs'
			eig_result<_T> br = Bmid.policy_eigs_with_info(1, bo);   // without shift
			// The second shift is set to "the larger of 0 and the Gershgorin lower bound".
			// If the Gershgorin lower bound of mid(B), g = min_i (b_ii - Sigma_{j!=i} |b_ij|), is positive,
			// first compute by the shift-invert with shift = g (1 - 1e-8) (B - shift*I is positive definite,
			// so the eigenvalue closest to shift is the smallest eigenvalue). When g <= 0 or that fails,
			// shift = 0. g is used only to make a hint for the approximation and is not used for the
			// claim of verification (the rounding direction is not controlled).
			if (!(br.converged && !br.eigenvalues.empty())
			    && n_sz > vcp::eig_auto_dense_threshold) {
				const vcp::spmats<_T, index_type> Bc = Bmid.as_csr();
				const std::vector<index_type>& go = Bc.outer_index();
				const std::vector<index_type>& gi = Bc.inner_index();
				const std::vector<_T>& gv = Bc.values();
				bool g_set = false;
				_T g = _T(0);
				for (std::size_t i = 0; i + 1 < go.size(); i++) {
					_T d = _T(0), off = _T(0);
					for (std::size_t p = static_cast<std::size_t>(go[i]); p < static_cast<std::size_t>(go[i + 1]); p++) {
						if (static_cast<std::size_t>(gi[p]) == i) d += gv[p];
						else off += (gv[p] < _T(0)) ? _T(-gv[p]) : gv[p];
					}
					const _T gi_row = d - off;
					if (!g_set || gi_row < g) { g = gi_row; g_set = true; }
				}
				if (g_set && g > _T(0)) {
					eig_options<_T> bg = bo;
					bg.use_shift = true;
					bg.shift = g * (_T(1) - _T(1e-8));
					const eig_result<_T> brg = Bmid.policy_eigs_with_info(1, bg);
					if (brg.converged && !brg.eigenvalues.empty()) br = brg;
				}
			}
			if (!(br.converged && !br.eigenvalues.empty())
			    && n_sz > vcp::eig_auto_dense_threshold) {     // not recomputed at or below the threshold
				bo.use_shift = true;                           // shift-invert with sigma = 0 only on failure
				bo.shift = _T(0);
				br = Bmid.policy_eigs_with_info(1, bo);
			}
			e1_lamB_ok = (br.converged && !br.eigenvalues.empty());
			if (e1_lamB_ok) e1_lamB = br.eigenvalues[0];
		}
		// Only the values "left to the library" of the user's opt are filled in.
		// The items for which the user wrote something other than auto_*, and opt itself (target, k, tol,
		// max_iter, opt.shift used in the later stage) are not changed. What is filled in is only the request
		// to the approximation stage (popt); it is not used for verification.
		// structure == auto_detect -> symmetric (it has been checked by the entry check
		// spi_veigs_entry_checks_ that A and B are exactly symmetric).
		if (popt.structure == vcp::matrix_structure_hint::auto_detect) {
			popt.structure = vcp::matrix_structure_hint::symmetric;
		}
		// method == auto_select and use_shift == false and a generalized
		// problem (B is not the exact identity matrix) -> shift-invert. The point shift-invert does not look at
		// target and returns the eigenvalues closest to sigma, so sigma is decided for each target:
		//   sa: if, in the inertia of the point LDL of A - 0*B (shift handle sh), the numbers of negative and zero are both 0,
		//       sigma = 0. Otherwise sigma = -2||mid(A)||_inf / lambda~_B [the same formula as the rough lower bound
		//       of veigs.m, multiplied by 2] (not filled in if lambda~_B has not been obtained)
		//   sm: sigma = 0 / target_real, target_magnitude: sigma = mid(opt.shift)
		//   la, lm: not filled in (B-inner-product Lanczos without shift; only the filling of structure is applied)
		if (!b_is_identity
		    && popt.method == vcp::eig_solver_method::auto_select
		    && !popt.use_shift) {
			if (opt.target == vcp::eig_target::smallest_algebraic) {
				bool a_pd = false;
				if (sh.valid()) {
					const typename vcp::ldl_shift_handle<_T, index_type>::inertia_result_type ir0 =
						sh.inertia_at(_T(0), sh_ws);
					a_pd = (ir0.inertia.status == vcp::inertia_status::success
					        && ir0.inertia.n_neg == index_type(0)
					        && ir0.inertia.n_zero == index_type(0));
				}
				if (a_pd) {
					popt.use_shift = true;
					popt.shift = _T(0);
				}
				else if (e1_lamB_ok && e1_lamB > _T(0)) {
					using std::abs;
					const spmats<_T, index_type> Ac =
						static_cast<const spmats<_T, index_type>&>(Amid).as_csr();
					const std::vector<index_type>& ao = Ac.outer_index();
					const std::vector<_T>& av = Ac.values();
					_T an = _T(0);                             // ||mid(A)||_inf (point computation; hint)
					for (std::size_t i = 0; i + 1 < ao.size(); i++) {
						_T rs = _T(0);
						for (index_type p = ao[i]; p < ao[i + 1]; p++) {
							rs += abs(av[static_cast<std::size_t>(p)]);
						}
						if (rs > an) an = rs;
					}
					popt.use_shift = true;
					popt.shift = -(_T(2) * an / e1_lamB);
				}
			}
			else if (opt.target == vcp::eig_target::smallest_magnitude) {
				popt.use_shift = true;
				popt.shift = _T(0);
			}
			else if (opt.target == vcp::eig_target::target_real
			         || opt.target == vcp::eig_target::target_magnitude) {
				popt.use_shift = true;
				popt.shift = mid(opt.shift);
			}
		}
		// One request to the point solver (shared by the ladder and the retry after the
		// consistency check).
		auto e4_solve = [&](std::size_t kr) -> eig_result<_T> {
			if (b_is_identity) {
				return (M != 0) ? Amid.policy_eigs_with_info(kr, popt, prec_ad)
				                : Amid.policy_eigs_with_info(kr, popt);
			}
			return (M != 0) ? Amid.policy_generalized_eigs_with_info(Bmid, kr, popt, prec_ad)
			                : Amid.policy_generalized_eigs_with_info(Bmid, kr, popt);
		};
		// Extract the converged eigenpairs from a result in which only a part converged.
		// How they are identified: the point solver returns different things depending on the path
		// (the generalized shift-invert returns 0 pairs on failure to converge. The standard thick-restart Lanczos
		// returns the requested number with unconverged pairs mixed in, and converged_count also stays at the requested number.
		// The standard shift-invert Lanczos returns only the locked pairs), so they cannot be identified by
		// converged_count and the order. They are decided by the residuals that all paths return for each pair: pair i is
		// regarded as converged <=> residuals_relative[i] <= tol or residuals_absolute[i] <= tol
		// (the same form as the acceptance of the point Krylov-Schur core. NaN drops out because the comparison is false).
		// If the residual arrays are not returned with the same length as the eigenpairs, they cannot be identified (0 pairs).
		// What is extracted is an approximation (hint); the verification is carried by the later stage.
		auto e4_partial = [&](const eig_result<_T>& r, eig_result<_T>& out) -> std::size_t {
			out = eig_result<_T>();
			const std::size_t ne = r.eigenvalues.size();
			if (r.converged_count == 0 || ne == 0) return 0;
			if (r.eigenvectors.size() != ne) return 0;
			if (r.residuals_relative.size() != ne || r.residuals_absolute.size() != ne) return 0;
			for (std::size_t i = 0; i < ne; i++) {
				if (r.eigenvectors[i].size() != n_sz) continue;
				if (!(r.residuals_relative[i] <= popt.tol || r.residuals_absolute[i] <= popt.tol)) continue;
				out.eigenvalues.push_back(r.eigenvalues[i]);
				out.eigenvectors.push_back(r.eigenvectors[i]);
			}
			return out.eigenvalues.size();
		};
		// Ladder: if there is a stage in which everything converged, take it.
		// For a stage in which only a part converged, if there are k or more converged pairs, proceed with those pairs only
		// (do not go down to the next stage). For a stage with fewer than k, the next stage is also tried (so as not to
		// lose the result if everything converges with a smaller request), and if no stage converged completely,
		// proceed with only the pairs of the stage that had the most converged pairs.
		bool e4_ap_ok = false;                             // ap can be used as the list of approximations
		{
			eig_result<_T> best_part;
			std::size_t best_cnt = 0, best_kr = 0;
			for (int li = 0; li < 3; li++) {
				const std::size_t kr = k_ladder[li];
				if (li > 0 && kr == k_ladder[li - 1]) continue;
				if (li == 2 && kr == k_ladder[0]) continue;
				ap = e4_solve(kr);
				if (ap.converged) { last_verify_info.veigs_ap_request_count = kr; e4_ap_ok = true; break; }
				eig_result<_T> part;
				const std::size_t cnt = e4_partial(ap, part);
				if (cnt > best_cnt) { best_part = part; best_cnt = cnt; best_kr = kr; }
				if (best_cnt >= k) break;
			}
			if (!e4_ap_ok && best_cnt > 0) {
				ap = best_part;
				last_verify_info.veigs_ap_request_count = best_kr;
				e4_ap_ok = true;
			}
		}

		// Snapshot (by default the approximate eigenvalues only. The approximate eigenvectors
		// are opt-in --- because a dense n x n is stored when all eigenvalues are requested)
		last_verify_info.ap_eigenvalues = ap.eigenvalues;
		if (spi_opt.keep_ap_eigenvectors) {
			last_verify_info.ap_eigenvectors = ap.eigenvectors;
		}

		if (!e4_ap_ok) {
			vcp::throw_error<vcp::state_error>(
				"spimats::policy_generalized_eigs_with_info: approximation eigensolver did not converge (see last_verify_info.ap_eigenvalues)");
		}

		// When setup is invalid, finish by the failure convention of this function (the no
		// claim family, verification_error).
		// The test is placed after the AP convergence check, to keep the
		// priority of the failures (the failure of the approximation layer = state_error comes first).
		if (!sh.valid()) {
			vcp::throw_error<vcp::verification_error>(
				"spimats::policy_generalized_eigs_with_info: shift LDL setup failed (no claim)");
		}

		// Container of result on success:
		//   eigenvalues     = verified eigenvalue intervals (filled by SPI-U5)
		//   eigenvectors    = left empty (veigs covers eigenvalues only)
		//   converged       = true (failures throw before or after reaching here)
		//   requested_count = k / the count fields such as returned_count are filled by SPI-U5
		//                     as "the number of enclosures returned"
		//   residuals_* / iterations / internal diagnostics = left at the default values
		//   used_method     = an identifier of the "spimats" family
		eig_result<kv::interval<_T> > result;
		result.converged = true;
		result.requested_count = k;
		result.used_method = "spimats_veigs";

		// >>> USER-IMPLEMENTS [SPI-U5: veigs generalized eigenvalue core (U4 = B=I forwarding, nothing filled in)] <<<
		//
		// [Assumed flow] The approximate eigenvalues are last_verify_info.ap_eigenvalues (point type).
		//   (1) Tool for counting: with the inertia obtained by applying policy_ldl_with_info /
		//       policy_inertia_with_info of the point side _AP [checked, the equivalent in spmats.hpp:
		//       certified Bunch-Kaufman LDL + inertia] to mid(A) - s*mid(B),
		//       an approximate count of the number of eigenvalues near the shift s -> used to
		//       refine the enclosure (Sylvester's law of inertia).
		//   (2) The verification-side decision of the shift s is the bisection of is_spd:
		//       construct [A] - s[B] by verified interval arithmetic (add_im_m / multiplication by -s on the point side), and
		//       tighten the range where the eigenvalues exist by is_spd([A] - s[B]).
		//   (3) Residual evaluation of the geometric-mean type: imats::eigsymge [checked, vcp/imats.hpp.
		//       Checked that the opening comment cites Shinya Miyajima, "Numerical enclosure
		//       for each eigenvalue in generalized eigenvalue problem", JCAM 236,
		//       pp.2545-2552 (2012) Theorem 3], whose sparse version serves as a reference:
		//       from the inf-norm evaluation of Y(AX - BX*Lambda) and YBX - I, the enclosure of each eigenvalue
		//       is constructed.
		//   (4) The norm evaluation uses the base norminf / normone (normtwo is
		//       forbidden for verification). The check of the finiteness of the endpoints before the decision (NaN defense) is
		//       the same text as (5) of SPI-U3.
		//   (5) If recovery for clusters and multiple eigenvalues (grouping of clusters, reselection of the shift)
		//       is done, do it inside this block. If it still fails after everything is exhausted,
		//       vcp::throw_error<vcp::verification_error>(...) (no claim).
		//       Partial success (per cluster) is not returned.
		//   (6) Only when it holds, store the enclosing intervals in result.eigenvalues,
		//       fill returned_count / converged_count etc. with "the number of enclosures returned",
		//       and return result.
		//
		// ===============================================================
		// U5-a: veigs separation stage (Yamamoto 2001 LDL^T inertia method)
		// Normative source: [corresponds to: veigs.m (Liu-Yanagisawa, MIT)].
		//   U5-b (Lehmann-Behnke refinement = veigs.m
		//   and veig.m) is in the latter half of this block.
		// Implementation scope (U5-a): take the extra
		//   approximations of veigs.m (10 if k = 1, otherwise k + 2), and evaluate only the union of
		//   the clusters containing the first k in target order = the selected set S
		//   (corresponds to "from the target cluster outward" of the sequential cluster
		//   extension loop of veigs.m Step 3. The clusters outside S are used as real anchors,
		//   and artificial anchors are placed only at the true ends of the list).
		//   ind (selection of the SIGMA starting point) is reproduced in the target order of S.
		// Form of the claim (each cluster c in S): "among the eigenvalues of the generalized eigenvalue problem (A,B),
		//   all those with global indices [N_c+1, N_{c+1}] are contained in the interval
		//   [dn_c, up_{c+1}]". The index counting is based on the inertia transfer of
		//   Yamamoto 2001, and the interval ends on the certified test of is_spd (U1).
		//   For smallest_algebraic / largest_algebraic, it is proved by inertia that the returned
		//   clusters are at the end (N_{c_lo} = 0 / N_{c_hi+1} = n)
		//   (if this cannot be satisfied, the Rayleigh fallback path).
		//   For smallest_magnitude / largest_magnitude / target_*, the indices N_c are
		//   exposed in last_verify_info.veigs_index_lo / hi, and that they are the requested rank
		//   (the closest / the largest) is
		//   checked by inertia according to spi_opt.target_rank_check and
		//   recorded in last_verify_info.veigs_rank_certified (0 not checked / 1 certified /
		//   -1 could not be proved). With the default record, what is returned is not changed
		//   (only with require is -1 made a no-claim).
		//   The certified rank is non-strict (it is proved that there is no unreturned eigenvalue closer than the returned eigenvalues; equal distance is allowed).
		// Rounding discipline: no rounding mode operations (upper and lower bounds are kv intervals + endpoints).
		// ===============================================================
		{
			typedef spmats<_T, index_type> PM_;            // sparse point (base)
			const index_type n = this->rowsize();
			const base_type& IA = IAn;                     // [A'] after normalization
			// lambda_ratio [corresponds to veigs.m: 1E-5]. min_dist is not ported
			// because it is unused in veigs.m itself as well (see the comments in veigs.m).
			const _T ratio = _T(1e-5);
			const _T one_m_ratio = _T(1) - ratio;          // (1-ratio) (point computation for the threshold)
			// [MPFR-TODO] meps = 2^{-52} (MATLAB eps) is a lower limit of the search step
			// that assumes double. When MPFR is enabled, replace it with the machine epsilon of the target type
			// (search control only --- it takes no part in the claim).
			// In the search for lambda_B_min (the inlined RoughLower(B, I) below), the lower
			// limit of the step and the stopping test are relative to lb0 (meps*lb0) (with the absolute value
			// 2^{-52} kept, a negative shift would be tried when lambda_min(B) < 2^{-52}, is_spd would
			// pass trivially, and lambda_B_min < 0 would be established). The meps of
			// RoughLower / RoughUpper on the A side takes no part in the sign,
			// so it stays an absolute value.
			const _T meps = _T(std::ldexp(1.0, -52));      // the equivalent of MATLAB eps
			last_verify_info.stage = 1;                    // preprocessing stage

			// --- Lambdas local to this block ---
			// is_spd call (default spd_options<_T>() --- the same as the default of isspd in
			// veigs.m). The interval overload that takes the matrix C to be tested as an argument is called
			// through *this (so the _impl override of a derived policy takes effect from veigs.
			// The outer shell clears only the fields owned by is_spd, so the counts of veigs
			// are not lost). The number of calls is
			// counted in veigs_bisection_steps (diagnostics).
			auto check_spd = [&](const base_type& C) -> bool {
				last_verify_info.veigs_bisection_steps++;
				return this->is_spd(C, spd_options<_T>());   // virtual dispatch on *this
			};
			// [A] - lambda[B] (entrywise interval arithmetic. If A and B are exactly symmetric, the result is also
			// exactly symmetric --- the hull(M,M') symmetrization of veigs.m is
			// a defense against the rounding asymmetry of the MATLAB intval product and is not needed
			// here, where only entrywise operations are used)
			// The base policy_scalar_mul accepts
			// only const _T& (interval), so the promotion is needed. If an unpromoted mixed scalar is needed
			// in the future, implement it inside the spimats family as a spimats_base free function
			// templated without constraints on the point-type side (of the same form as the _TP scheme of the R2 kernel mul_v_im)
			// --- no gatekeeper and no reference to kv traits are placed
			auto pencil_AB = [&](const _T& lam) -> base_type {
				return this->policy_sub(IA, this->policy_scalar_mul(B, interval_type(lam)));
			};
			// lambda[B] - [A] (for RoughUpper)
			auto pencil_BA = [&](const _T& lam) -> base_type {
				return this->policy_sub(this->policy_scalar_mul(B, interval_type(lam)), IA);
			};
			// hull symmetrization [corresponds to hull(M,M') of veigs.m]:
			// S_ij = S_ji = [min(lo_ij,lo_ji), max(up_ij,up_ji)] (only min/max of the
			// endpoints --- exact, with no arithmetic. Preserves the enclosure of the symmetric members).
			// A matrix that comes from interval products (the diff_m family) loses endpoint symmetry through differences in the order of operations
			// and fails the R4 exact symmetry check of U1, so it is symmetrized here before being passed.
			auto sym_hull = [&](const base_type& M) -> base_type {
				const base_type Mc = M.as_csr();
				const std::vector<index_type>& outerv = Mc.outer_index();
				const std::vector<index_type>& innerv = Mc.inner_index();
				const std::vector<interval_type>& valv = Mc.values();
				// Fetch the mirror value (unstored = [0,0]). The same binary-search structure as R4.
				auto mirror_at = [&](index_type i, index_type j, interval_type& out) -> void {
					out = interval_type(_T(0));
					const index_type first = outerv[static_cast<std::size_t>(i)];
					const index_type last = outerv[static_cast<std::size_t>(i) + 1];
					typename std::vector<index_type>::const_iterator b0 = innerv.begin() + first;
					typename std::vector<index_type>::const_iterator e0 = innerv.begin() + last;
					typename std::vector<index_type>::const_iterator it = std::lower_bound(b0, e0, j);
					if (it != e0 && *it == j) {
						out = valv[static_cast<std::size_t>(it - innerv.begin())];
					}
				};
				base_type S;
				S.resize(Mc.rowsize(), Mc.columnsize());
				for (index_type i = 0; i < Mc.rowsize(); i++) {
					for (index_type p = outerv[static_cast<std::size_t>(i)];
					     p < outerv[static_cast<std::size_t>(i) + 1]; p++) {
						const index_type j = innerv[static_cast<std::size_t>(p)];
						const interval_type& a = valv[static_cast<std::size_t>(p)];
						if (i == j) {
							S.add(i, i, a);
							continue;
						}
						interval_type bm2;
						mirror_at(j, i, bm2);
						// The pair (i,j) and (j,i) is emitted only once, in the scan with i<j, when "both are
						// stored", and only once, in the scan of the stored side, when "only one side is
						// stored" (to prevent a duplicate add).
						const bool mirror_stored =
							!(bm2.lower() == _T(0) && bm2.upper() == _T(0));
						if (mirror_stored && i > j) continue;
						const _T lo = (a.lower() < bm2.lower()) ? a.lower() : bm2.lower();
						const _T up = (a.upper() > bm2.upper()) ? a.upper() : bm2.upper();
						const interval_type h(lo, up);
						S.add(i, j, h);
						S.add(j, i, h);
					}
				}
				S.finalize();
				return S;
			};

			// --- Entry: verification of the precondition that B is positive definite (header contract of veigs.m).
			// false = the precondition cannot be proved -> no-claim throw. ---
			if (!check_spd(B)) {
				vcp::throw_error<vcp::verification_error>(
					"spimats::policy_generalized_eigs_with_info: B could not be verified positive definite (no claim)");
			}

			// --- lambda_B_min: certified lower bound of lambda_min(B) [corresponds to veigs.m] ---
			// Approximate value: exactly 1 if B = I (spi_is_exact_identity_ --- the standard eigenvalue
			// problem of forwarding #2). Otherwise AP eigs (smallestabs).
			// Certification: search with is_spd([B] - lambda*I) [inlined port of
			// veigs_RoughLower(B, speye, lambda_0, lambda_0/2)].
			_T lambda_B_min;
			{
				_T lb0;
				if (spi_is_exact_identity_(B)) {
					lb0 = _T(1);
				}
				else {
					// The approximate value lambda~_B has been computed only once, before the approximation
					// stage (e1_lamB). That value is used for lb0 here.
					if (!e1_lamB_ok) {
						vcp::throw_error<vcp::verification_error>(
							"spimats::policy_generalized_eigs_with_info: lambda_min(B) approximation failed (no claim)");
					}
					lb0 = e1_lamB;
				}
				if (!(lb0 > _T(0))) {
					vcp::throw_error<vcp::verification_error>(
						"spimats::policy_generalized_eigs_with_info: lambda_min(B) approximation is not positive (no claim)");
				}
				// Inlined RoughLower(B, I) [corresponds to veigs.m. The search control may use
				// point computation (only the success of is_spd carries the claim)]
				base_type II;
				vcp::identity_interval(n, II);
				const _T tmin = lb0 / _T(2);               // eig_test_min = lambda_0/2
				// The lower limit of the step is relative to lb0 (meps*lb0). lb0 > 0 has been
				// checked, so every lam that is tried is at least tmin - meps*lb0 > 0
				// (for lb0 > 2^{-19} the step is identical to the one with max(eps, *)).
				const _T meps_rel = meps * lb0;
				_T delta = (lb0 - tmin) / _T(4294967296.0);   // (test-min)/2^32
				if (!(delta > meps_rel)) delta = meps_rel;   // max(eps*lb0, *) [relative version of the lower limit of the step of veigs.m]
				_T step = delta;
				_T lam = lb0 - step;                       // lambda = test - delta*2^{k-1}
				bool okB = false;
				int k = 1;
				while (true) {
					// The base policy_scalar_mul accepts
					// only const _T& (interval), so the promotion is needed. If an unpromoted mixed scalar is needed
					// in the future, implement it inside the spimats family as a spimats_base free function
					// templated without constraints on the point-type side (of the same form as the _TP scheme of the R2 kernel mul_v_im)
					// --- no gatekeeper and no reference to kv traits are placed
					const base_type Pm = this->policy_sub(B,
						this->policy_scalar_mul(II, interval_type(lam)));
					if (check_spd(Pm)) { okB = true; break; }   // certified lambda_min(B) > lam
					k++;
					step = step * _T(2);
					lam = lb0 - step;
					if (!(lam >= tmin - meps_rel) || k > 64) break;   // stop [relative version of the stopping test of veigs.m. The upper limit of k is a defensive constant local to this block]
				}
				if (!okB) {
					vcp::throw_error<vcp::verification_error>(
						"spimats::policy_generalized_eigs_with_info: failed to certify a lower bound of lambda_min(B) (no claim)");
				}
				lambda_B_min = lam;
				// Defensive gate for positivity. It should not be reached with the lb0-relative step
				// above. The signs of err = ||diff||/lambda_B_min and of
				// Err = ||e||^2/lambda_B_min of Lehmann depend on this positivity.
				if (!(lambda_B_min > _T(0))) {
					vcp::throw_error<vcp::verification_error>(
						"spimats::policy_generalized_eigs_with_info: certified lower bound of lambda_min(B) is not positive (no claim)");
				}
			}

			// --- Rough search range [corresponds to veigs.m] (point computation
			// for search control only. It takes no part in the claim) ---
			_T lambda_rough_min, lambda_rough_max;
			{
				base_type NB;
				IA.norminf(NB);                            // the equivalent of ||sup|A|||_inf
				const _T An = NB.get(0, 0).upper();
				lambda_rough_min = -(An / lambda_B_min);
				lambda_rough_max = (An / lambda_B_min);
			}

			// From here to the return at the end of the block is run as one pass for
			// the list of approximations ap (the body is not indented --- treated like the try below).
			// If the consistency check of the first pass (e4_pass = 0) finds a cluster whose width of inertia
			// indices is larger than its number of approximations, the request to the point solver is increased, ap is
			// obtained again, and the second pass is entered with continue [corresponds to the intent of the error
			// "Please consider increasing the value of EigNum" of veigs.m]. The redo is done
			// at most once. Every other path leaves this loop by return or throw
			// (the end of the body is not reached). The computations of the separators, the inertia, is_spd, Lehmann, and
			// the rank check are the same in the first and the second pass.
			for (int e4_pass = 0; ; e4_pass++) {
			// --- Sort of the approximate eigenvalues [corresponds to veigs.m: sort(diag(D))] ---
			std::vector<_T> ev = ap.eigenvalues;
			if (ev.empty()) {
				vcp::throw_error<vcp::verification_error>(
					"spimats::policy_generalized_eigs_with_info: AP returned no eigenvalues to verify (no claim)");
			}
			std::sort(ev.begin(), ev.end());
			const std::size_t m = ev.size();

			// --- Cluster partition [corresponds to veigs.m (right rule / left rule):
			// the same cluster if the relative gap < lambda_ratio*|neighboring value|] ---
			std::vector<std::size_t> clo, chi;             // [lo, hi] of each cluster (ev indices)
			{
				using std::abs;
				std::size_t s0 = 0;
				for (std::size_t j = 0; j + 1 <= m - 1; j++) {
					// same cluster <=> ev[j] >= ev[j+1] - ratio*|ev[j+1]|
					// (equal values --- including duplicates of exact zero --- are always in the same cluster)
					if (!(ev[j] >= ev[j + 1] - ratio * abs(ev[j + 1]))) {   // [negation = cluster boundary]
						clo.push_back(s0);
						chi.push_back(j);
						s0 = j + 1;
					}
				}
				clo.push_back(s0);
				chi.push_back(m - 1);
			}
			const std::size_t C = clo.size();
			last_verify_info.veigs_clusters = C;

			// --- Index permutation from the sorted order to the original order of ap (used for the V column correspondence of U5-b and
			// for fetching v in the Rayleigh fallback path) ---
			std::vector<std::size_t> ord(m);
			for (std::size_t t = 0; t < m; t++) ord[t] = t;
			std::sort(ord.begin(), ord.end(),
				[&](std::size_t x, std::size_t y) {
					return ap.eigenvalues[x] < ap.eigenvalues[y];
				});

			// --- Selected set S [corresponds to ind of veigs.m and
			// its extension]: in the target order (sa: ascending order / la: descending order / sm: ascending order of |ev| /
			// lm: descending order of |ev| / target_*: ascending order of |ev - sigma|. sigma is the mid of opt.shift ---
			// referenced regardless of use_shift, as in select_real_eigenpairs of AP),
			// the leading k (all of them if m < k) are taken, and S is the clusters from the smallest index
			// c_lo to the largest index c_hi among the clusters that contain them (S is contiguous. The clusters in between are also
			// verified and returned).
			const bool tg_sa = (opt.target == vcp::eig_target::smallest_algebraic);
			const bool tg_la = (opt.target == vcp::eig_target::largest_algebraic);
			std::size_t c_lo = 0, c_hi = C - 1;
			{
				using std::abs;
				std::vector<std::size_t> cl_of(m, 0);          // ev index -> cluster index
				for (std::size_t c = 0; c < C; c++)
					for (std::size_t t = clo[c]; t <= chi[c]; t++) cl_of[t] = c;
				std::vector<std::size_t> rank(m);              // indices of the sorted ev, in the target order
				for (std::size_t t = 0; t < m; t++) rank[t] = t;
				const _T sigma_t = mid(opt.shift);
				switch (opt.target) {
				case vcp::eig_target::smallest_algebraic:
					break;                                     // stays in ascending order
				case vcp::eig_target::largest_algebraic:
					std::reverse(rank.begin(), rank.end());
					break;
				case vcp::eig_target::smallest_magnitude:
					std::stable_sort(rank.begin(), rank.end(),
						[&](std::size_t x, std::size_t y) { return abs(ev[x]) < abs(ev[y]); });
					break;
				case vcp::eig_target::largest_magnitude:
					std::stable_sort(rank.begin(), rank.end(),
						[&](std::size_t x, std::size_t y) { return abs(ev[x]) > abs(ev[y]); });
					break;
				default:                                       // target_real / target_magnitude
					std::stable_sort(rank.begin(), rank.end(),
						[&](std::size_t x, std::size_t y) { return abs(ev[x] - sigma_t) < abs(ev[y] - sigma_t); });
					break;
				}
				const std::size_t ksel = (k < m) ? k : m;
				c_lo = C; c_hi = 0;
				for (std::size_t t = 0; t < ksel; t++) {
					const std::size_t c = cl_of[rank[t]];
					if (c < c_lo) c_lo = c;
					if (c > c_hi) c_hi = c;
				}
			}
			// Width h of the artificial anchor: if 0.01*|b| is 0, then
			// 0.01*max(|ev[0]|, |ev[m-1]|); if that is also 0, then max(meps, (lambda_rough_max -
			// lambda_rough_min)*2^-32) (so that the window does not collapse for an exact zero eigenvalue)
			auto anchor_width = [&](const _T& b) -> _T {
				using std::abs;
				_T h = abs(b) * _T(0.01);
				if (!(h > _T(0))) {
					const _T e0 = abs(ev[0]), e1 = abs(ev[m - 1]);
					h = ((e0 > e1) ? e0 : e1) * _T(0.01);
				}
				if (!(h > _T(0))) {
					h = (lambda_rough_max - lambda_rough_min) / _T(4294967296.0);
					if (!(h > meps)) h = meps;
				}
				return h;
			};

			// --- Yamamoto separator evaluation (lambda local to this block) ---
			// [corresponds to veigs.m: its right side and left side are two uses of the same
			//  evaluator --- this implementation merges them into one and evaluates, at each boundary,
			//  the two shifts "toward the lower cluster (left formula)" and "toward the upper cluster (right formula)"
			//  (the same two evaluations as the walk of veigs.m performs)]
			// Procedure: tmpM = [A] - lambda[B] -> certified BK LDL of the mid
			// [ldl of veigs.m. policy_ldl_with_info] -> certified inertia of the D
			// blocks [GetInertia of veigs.m <=>
			// policy_inertia_from_block_diagonal --- correspondence of the 1x1/2x2 counts] ->
			// interval evaluation of diff = P L D L^T P^T - tmpM [the same direction as the right side of veigs.m. On the left side
			// of veigs.m the sign is flipped, diff_m = tmpM - PLDL^T P^T, but this implementation keeps a single
			// diff and switches the sign on the side of the test matrix of the halving] ->
			// err_est = upper endpoint of ||diff||_inf / lambda_B_min [the unchecked acceptance of the initial
			// value is by the err*B domination that follows, for a symmetric diff, from ||diff||_2 <= ||diff||_inf and
			// lambda_min(B) >= lambda_B_min (inertia transfer of Yamamoto 2001)] -> halving refinement
			// [err is halved while is_spd(err/2*B -/+ diff) passes.
			// The sign depends on side].
			// upper_side: false = right side (lambda_R; dn = lambda_R - err is a lower bound of
			// lambda_{N+1}) / true = left side (lambda_L; up = lambda_L + err is an upper bound of lambda_N).
			// Mathematics: let N be the number of negative eigenvalues of K_pt = PLDL^T P^T. Then the claim of the right side is
			// F + err*B >= K_pt (positive semidefinite order) <=> err*B - (K_pt - F) >= 0, and the claim of the left side is
			// F - err*B <= K_pt <=> err*B + (K_pt - F) >= 0 (monotonicity of the eigenvalues of
			// symmetric matrices). Since diff = K_pt - F, the test matrix is err*B - diff on the right side and
			// err*B + diff on the left side. The initial value before the halving, err = ||diff||_inf/lambda_B_min,
			// holds in both directions by err*B >= ||diff||_inf*I >= +/-diff, and the change takes effect only on the left
			// side on which the halving ran. The reference veigs.m flips the sign of diff_m between the right and the left
			// and tests err*B - diff_m on both sides.
			// Return: 0 = count established / 1 = failure of the factorization or the inertia / 2 = insufficient gap.
			auto sep_eval = [&](const _T& lam, const _T& gap,
			                    index_type& neg_out, index_type& zero_out,
			                    _T& err_out, bool upper_side) -> int {
				const base_type tm = pencil_AB(lam);   // built for each lambda because the later-stage interval residual refers to it
				PM_ Lf, Df;
				std::vector<index_type> lperm;
				// The point LDL factorization is done by factor_at of the shift handle
				// [corresponds to ldl of veigs.m]. By the linearity of mid,
				// mid([A]-lambda[B]) = Amid - lambda*Bmid, what is executed for each lambda
				// is only the value assembly (O(nnz) axpy) + supernodal numeric.
				// The later-stage interval residual is a self-contained structure that evaluates "the obtained
				// factorization itself" against tm, so the choice of the factorization path does not change
				// the validity of the claim. factor_at is used, not
				// inertia_at (because the verification chain (interval residual) requires the actual L/D/perm).
				ldl_result<_T, index_type> lr =
					sh.factor_at(lam, Lf, Df, lperm, sh_ws);
				if (!(lr.status == vcp::sparse_ldl_status::success
				      || lr.status == vcp::sparse_ldl_status::zero_pivot)) {
					// Explicit retry (not a silent fallback --- the handle does not switch
					// automatically, and the retry is written explicitly at this call site). When the default
					// supernodal * none returns something other than success/zero_pivot,
					// the same lambda is refactored only once with baseline_dynamic * bk,
					// and the decision is made again on that status.
					// If that also fails,
					// return 1.
					lr = sh.factor_at_with(lam,
						vcp::sparse_ldl_method::baseline_dynamic,
						vcp::sparse_ldl_pivoting::bk, Lf, Df, lperm, sh_ws);
					if (!(lr.status == vcp::sparse_ldl_status::success
					      || lr.status == vcp::sparse_ldl_status::zero_pivot)) {
						return 1;                          // [corresponds to the error side of veigs.m]
					}
				}
				const inertia_result<index_type> ir =
					Df.policy_inertia_from_block_diagonal(_T(0));   // corresponds to GetInertia
				if (!(ir.status == vcp::inertia_status::success)) return 1;
				// The inertia uses the values recomputed with intervals (the (neg, zero) of the
				// shared kernel is used only for the success test and is not referenced for the count).
				// Not block diagonal / inconsistent counts are on the failure side.
				{
					index_type ipos = index_type(0), ineg = index_type(0), izero = index_type(0);
					if (!spi_inertia_interval_(Df, ipos, ineg, izero)) return 1;
					neg_out = ineg;
					zero_out = izero;
				}
				// diff_m = P*(L*D*L^T)*P^T - tmpM [corresponds to veigs.m. The LDL convention is
				// P^T AP = LDL^T with perm new->old [checked, corresponds to
				// spmats.hpp], so the (i,j) entry of the product is mapped to (perm[i], perm[j])]
				base_type LI, DI;
				vcp::point_to_interval(Lf, LI);
				vcp::point_to_interval(Df, DI);
				const base_type T1 = this->policy_mul(LI, DI);
				const base_type T2 = this->policy_mul(T1, LI.transpose());
				base_type Pm;
				Pm.resize(n, n);
				{
					const base_type T2c = T2.as_csr();
					const std::vector<index_type>& outerv = T2c.outer_index();
					const std::vector<index_type>& innerv = T2c.inner_index();
					const std::vector<interval_type>& valv = T2c.values();
					for (index_type i = 0; i < n; i++) {
						for (index_type p = outerv[static_cast<std::size_t>(i)];
						     p < outerv[static_cast<std::size_t>(i) + 1]; p++) {
							Pm.add(lperm[static_cast<std::size_t>(i)],
							       lperm[static_cast<std::size_t>(innerv[static_cast<std::size_t>(p)])],
							       valv[static_cast<std::size_t>(p)]);
						}
					}
				}
				Pm.finalize();
				const base_type diff = this->policy_sub(Pm, tm);
				// err_est = upper endpoint of ||diff||_inf / lambda_B_min (norminf;
				// the division is done in intervals and the upper endpoint is taken)
				base_type NB;
				diff.norminf(NB);
				const _T dnrm = NB.get(0, 0).upper();
				// Gate: dnrm is the upper endpoint of a norm, so a genuine
				// value is necessarily nonnegative. Only NaN falls to the failure side (return 1) by !(NaN >= 0);
				// +inf is passed through as it is and left to the conservativeness of the later stage (the failure
				// side of err > thr -> return 2) --- only one comparison is used, and no double
				// cast / isfinite is written (T-generic block).
				if (!(dnrm >= _T(0))) return 1;
				// [necessary promotion] A point/point division
				// in rounding to nearest leaves no directional guarantee of an upper bound, so both operands are converted to intervals and
				// the .upper() of the interval division is taken. This is not a redundant promotion but
				// the only way of writing that guarantees err_est >= ||diff||_inf/lambda_B_min.
				_T err = (interval_type(dnrm) / interval_type(lambda_B_min)).upper();
				// Halving refinement: while the gap is insufficient,
				// err is halved if is_spd(err/2*[B] - diff) (right side) / is_spd(err/2*[B] + diff)
				// (left side) passes as certified.
				// (the test matrix comes from interval products and loses endpoint symmetry, so it is hull-symmetrized
				// before being passed to U1)
				const _T thr = one_m_ratio * gap;
				if (err > thr) {
					int hk = 0;
					while (hk < 64) {                      // the upper limit is a defensive constant local to this block
						hk++;
						const _T err_t = err / _T(2);
						// The base policy_scalar_mul accepts
						// only const _T& (interval), so the promotion is needed. If an unpromoted mixed scalar is needed
						// in the future, implement it inside the spimats family as a spimats_base free function
						// templated without constraints on the point-type side (of the same form as the _TP scheme of the R2 kernel mul_v_im)
						// --- no gatekeeper and no reference to kv traits are placed
						const base_type errB = this->policy_scalar_mul(B, interval_type(err_t));
						const base_type tmpMx = upper_side
							? sym_hull(this->policy_add(errB, diff))      // left side: err*B + diff [reversal of veigs.m]
							: sym_hull(this->policy_sub(errB, diff));     // right side: err*B - diff
						if (!check_spd(tmpMx)) break;
						err = err_t;
						if (!(err > thr)) break;           // stop once it has shrunk enough
					}
				}
				err_out = err;
				if (err > thr) return 2;                   // not achievable
				return 0;
			};

			// --- Evaluation of each boundary ---
			// Boundary j = 0..C: N[j] = certified count of "the number of eigenvalues below the
			// boundary", dn[j] = lower bound of lambda_{N[j]+1}, up[j] = upper bound of lambda_{N[j]}.
			// Enclosure of cluster c = [dn[c], up[c+1]], indices = [N[c]+1, N[c+1]].
			std::vector<index_type> Nj(C + 1, index_type(0));
			std::vector<_T> dnj(C + 1, _T(0)), upj(C + 1, _T(0));
			std::vector<bool> have_dn(C + 1, false), have_up(C + 1, false);
			last_verify_info.stage = 2;                    // norm evaluation (separation) stage
			using std::abs;
			// --- The Rough paths (direct certified is_spd test) as lambdas local to this block
			// (shared by the end boundaries of the separator loop and the Rayleigh fallback path) ---
			// all eigenvalues > lambda_RL [corresponds to veigs_RoughLower(A,B)]
			auto rough_lower = [&](_T& lam_out) -> bool {
				_T delta = (ev[clo[0]] - lambda_rough_min) / _T(4294967296.0);
				if (!(delta > meps)) delta = meps;
				_T step = delta;
				_T lam = ev[clo[0]] - step;
				int kk = 1;
				while (true) {
					if (check_spd(pencil_AB(lam))) { lam_out = lam; return true; }
					kk++;
					step = step * _T(2);
					lam = ev[clo[0]] - step;
					if (!(lam >= lambda_rough_min - meps) || kk > 64) return false;
				}
			};
			// all eigenvalues < lambda_RU [corresponds to veigs_RoughUpper(A,B)]
			auto rough_upper = [&](_T& lam_out) -> bool {
				_T delta = (lambda_rough_max - ev[chi[C - 1]]) / _T(4294967296.0);
				if (!(delta > meps)) delta = meps;
				_T step = delta;
				_T lam = ev[chi[C - 1]] + step;
				int kk = 1;
				while (true) {
					if (check_spd(pencil_BA(lam))) { lam_out = lam; return true; }
					kk++;
					step = step * _T(2);
					lam = ev[chi[C - 1]] + step;
					if (!(lam <= lambda_rough_max + meps) || kk > 64) return false;
				}
			};
			// For sa / la, the no claim of the separation stage (boundary evaluation, rank check, consistency check)
			// is caught and the Rayleigh fallback path is tried. The result of the fallback path is these two variables.
			bool ray_fb = false;
			interval_type ray_encl(_T(0));
			try {
			// The boundaries evaluated are only the j in [c_lo, c_hi + 1] adjacent to S.
			// bottom / top (artificial anchor, Rough path) are reached only when S contains an end
			// cluster; a boundary that has a cluster on the outside of S is evaluated with the adjacent approximate value
			// as a real anchor.
			for (std::size_t j = c_lo; j <= c_hi + 1; j++) {
				const bool bottom = (j == 0);
				const bool top = (j == C);
				// Lower anchor a of the boundary (upper end of the lower cluster) and upper anchor b
				// (lower end of the upper cluster). The ends use an artificial anchor [+/-1%, the width h is anchor_width].
				_T a, b2;
				if (bottom) {
					b2 = ev[clo[0]];
					a = b2 - anchor_width(b2);             // eig_pre
				}
				else if (top) {
					a = ev[chi[C - 1]];
					b2 = a + anchor_width(a);              // eig_next
				}
				else {
					a = ev[chi[j - 1]];
					b2 = ev[clo[j]];
				}
				const _T gap = b2 - a;
				if (!(gap > _T(0))) {
					vcp::throw_error<vcp::verification_error>(
						"spimats::policy_generalized_eigs_with_info: degenerate separator gap (no claim)");
				}
				// --- Shift toward the upper side (right formula: lambda_R = ratio*a + (1-ratio)*b)
				//     -> dn[j] = inf(lambda_R - err) = lower bound of lambda_{N+1}.
				//     At the lowest boundary it is evaluated without being omitted, and if neg==0 it switches
				//     to the RoughLower path.
				// --- Shift toward the lower side (left formula: lambda_L = ratio*b + (1-ratio)*a)
				//     -> up[j] = sup(lambda_L + err) = upper bound of lambda_N.
				//     At the highest boundary it switches to the RoughUpper path
				//     when neg+zero==n.
				// Agreement of the counts of the two shifts is the consistency condition of the boundary (the consistency check below).
				index_type negR = 0, zeroR = 0, negL = 0, zeroL = 0;
				_T errR = _T(0), errL = _T(0);
				bool haveR = false, haveL = false;
				bool roughL = false, roughU = false;
				{
					const _T lamR = ratio * a + one_m_ratio * b2;
					const int rc = sep_eval(lamR, gap, negR, zeroR, errR, false);   // right side
					if (rc == 0) {
						if (bottom && negR == 0) {
							roughL = true;                 // smallest side [the equivalent in veigs.m]
						}
						else if (top && negR + zeroR == n) {
							roughU = true;                 // largest side
						}
						else if (zeroR != 0) {
							vcp::throw_error<vcp::verification_error>(
								"spimats::policy_generalized_eigs_with_info: zero inertia block at separator (no claim)");
						}
						else {
							haveR = true;
							Nj[j] = negR;                  // global_s = neg_num
							// [necessary promotion (one side only)] Conversion to an interval that gives
							// point - point a directional guarantee. The other operand is left to the kv mixed subtraction.
							// lamR/errR are
							// both of point type, and doing point - point in rounding to nearest loses the directional
							// guarantee. Converting to an interval and taking .lower() gives a verified lower
							// bound (not a redundant promotion).
							dnj[j] = (interval_type(lamR) - errR).lower();
							have_dn[j] = true;
						}
					}
					else if (rc == 2 && bottom) {
						roughL = true;                     // insufficient gap -> rough lower bound [degenerate form of veigs.m]
					}
					else if (rc == 2 && top) {
						roughU = true;                     // [degenerate form of veigs.m]
					}
					else {
						vcp::throw_error<vcp::verification_error>(
							"spimats::policy_generalized_eigs_with_info: separator certification failed (no claim)");
					}
				}
				if (!roughL && !roughU) {
					const _T lamL = ratio * b2 + one_m_ratio * a;
					const int rc = sep_eval(lamL, gap, negL, zeroL, errL, true);    // left side
					if (rc == 0 && zeroL == 0) {
						haveL = true;
						// [necessary promotion (one side only)] As above: upper-endpoint guarantee of point + point
						// lamL/errL are
						// both of point type, and doing point + point in rounding to nearest loses the directional
						// guarantee. Converting to an interval and taking .upper() gives a verified upper
						// bound (not a redundant promotion).
						upj[j] = (interval_type(lamL) + errL).upper();   // global_rho = sup(lambda+err)
						have_up[j] = true;
						// Agreement of the counts of the two shifts (the evaluations on both sides of a boundary should
						// see the same number --- if it breaks, the approximation is coarse = no claim)
						if (haveR && !(negL == negR)) {
							vcp::throw_error<vcp::verification_error>(
								"spimats::policy_generalized_eigs_with_info: inconsistent inertia counts at separator (no claim)");
						}
						if (!haveR) { Nj[j] = negL; }
					}
					else {
						vcp::throw_error<vcp::verification_error>(
							"spimats::policy_generalized_eigs_with_info: separator certification failed (lower-side shift, no claim)");
					}
				}
				// --- Rough path (direct certified is_spd test) ---
				if (roughL) {
					_T lam;
					if (!rough_lower(lam)) {
						vcp::throw_error<vcp::verification_error>(
							"spimats::policy_generalized_eigs_with_info: rough lower bound search failed (no claim)");
					}
					Nj[j] = 0;                             // certified: no eigenvalue below
					dnj[j] = lam;
					have_dn[j] = true;
					upj[j] = lam;                          // up of the bottom boundary is unused
				}
				if (roughU) {
					_T lam;
					if (!rough_upper(lam)) {
						vcp::throw_error<vcp::verification_error>(
							"spimats::policy_generalized_eigs_with_info: rough upper bound search failed (no claim)");
					}
					Nj[j] = n;                             // certified: no eigenvalue above
					upj[j] = lam;
					have_up[j] = true;
					dnj[j] = lam;                          // dn of the top boundary is unused
				}
			}

			// --- Check of the requested rank [corresponds to the end fixing and
			// the global_r / global_s check of veigs.m]: smallest_algebraic requires the inertia of the lowest boundary
			// N_{c_lo} = 0 (certified by the RoughLower path or by negR = 0), and
			// largest_algebraic requires N_{c_hi+1} = n. If this is not satisfied,
			// "the returned cluster is an end" has not been proved -> to the fallback path.
			last_verify_info.stage = 3;                    // decision stage
			if (tg_sa && !(Nj[c_lo] == index_type(0))) {
				vcp::throw_error<vcp::verification_error>(
					"spimats::policy_generalized_eigs_with_info: requested smallest eigenvalue but the lowest boundary is not certified as the bottom of the spectrum (no claim)");
			}
			if (tg_la && !(Nj[c_hi + 1] == n)) {
				vcp::throw_error<vcp::verification_error>(
					"spimats::policy_generalized_eigs_with_info: requested largest eigenvalue but the highest boundary is not certified as the top of the spectrum (no claim)");
			}

			// --- Consistency check [corresponds to the LDL Result check of veigs.m] ---
			// It is required that the certified index width of each cluster of S equals the number of approximate
			// eigenvalues of the cluster (mismatch = the approximation is coarse / something was missed -> no claim).
			// Handling of the first cluster c* whose index width and number of approximations
			// do not match (counted upward from the lower end c_lo for sa, downward from the upper end c_hi for la,
			// and upward from c_lo otherwise). The indices Nj and the enclosure ends dnj / upj are
			// certified independently for each cluster, so returning only the clusters that matched does not change
			// the claim of each cluster (the eigenvalues with indices [N_c+1, N_{c+1}] lie in
			// [dn_c, up_{c+1}]).
			{
				bool e4_found = false;
				std::size_t e4_c = 0;
				for (std::size_t q = 0; q + c_lo <= c_hi; q++) {
					const std::size_t c = tg_la ? (c_hi - q) : (c_lo + q);
					if (!(static_cast<std::size_t>(Nj[c + 1] - Nj[c]) == chi[c] - clo[c] + 1)) {
						e4_found = true;
						e4_c = c;
						break;
					}
				}
				if (e4_found) {
					// The inertia width is larger than the number of approximations by d -> increase the request by d
					// (not exceeding n) and redo only once from the approximation stage. It is adopted only when all
					// converge or when the extraction of the converged pairs yields k or more
					// (if not, go to the handling below with the current approximations).
					if (e4_pass == 0 && Nj[e4_c + 1] > Nj[e4_c]) {
						const std::size_t wd = static_cast<std::size_t>(Nj[e4_c + 1] - Nj[e4_c]);
						const std::size_t szs = chi[e4_c] - clo[e4_c] + 1;
						const std::size_t kr0 = last_verify_info.veigs_ap_request_count;
						if (wd > szs && kr0 < n_sz) {
							const std::size_t kr2 = (n_sz - kr0 < wd - szs) ? n_sz : kr0 + (wd - szs);
							eig_result<_T> ap2 = e4_solve(kr2);
							bool ok2 = ap2.converged;
							if (!ok2) {
								eig_result<_T> part2;
								if (e4_partial(ap2, part2) >= k) { ap2 = part2; ok2 = true; }
							}
							if (ok2 && !ap2.eigenvalues.empty()) {
								ap = ap2;
								last_verify_info.veigs_ap_request_count = kr2;
								last_verify_info.ap_eigenvalues = ap.eigenvalues;
								if (spi_opt.keep_ap_eigenvectors) {
									last_verify_info.ap_eigenvectors = ap.eigenvectors;
								}
								continue;                      // to the second pass (e4_pass = 1)
							}
						}
					}
					// Return up to the clusters that could be verified (sa / la only.
					// Behavior not present in veigs.m). sa shrinks S to c_lo to c*-1, la to c*+1 to c_hi.
					// The unit returned is the cluster. When the shrunk S is empty (c* is the end cluster)
					// and for other than sa / la, a no claim is thrown
					// (sa / la take the Rayleigh fallback path in the catch below).
					if (tg_sa && e4_c > c_lo) {
						c_hi = e4_c - 1;
					}
					else if (tg_la && e4_c < c_hi) {
						c_lo = e4_c + 1;
					}
					else {
						vcp::throw_error<vcp::verification_error>(
							"spimats::policy_generalized_eigs_with_info: certified index range does not match cluster size (no claim)");
					}
				}
			}
			for (std::size_t c = c_lo; c <= c_hi; c++) {
				const std::size_t szc = chi[c] - clo[c] + 1;
				if (!(static_cast<std::size_t>(Nj[c + 1] - Nj[c]) == szc)) {
					vcp::throw_error<vcp::verification_error>(
						"spimats::policy_generalized_eigs_with_info: certified index range does not match cluster size (no claim)");
				}
				if (!have_dn[c] || !have_up[c + 1]) {
					vcp::throw_error<vcp::verification_error>(
						"spimats::policy_generalized_eigs_with_info: missing separator bound (no claim)");
				}
				if (!(dnj[c] <= upj[c + 1])) {
					vcp::throw_error<vcp::verification_error>(
						"spimats::policy_generalized_eigs_with_info: empty separation interval (no claim)");
				}
			}
			}   // try (separation stage)
			catch (const vcp::verification_error&) {
				// Rayleigh fallback path [corresponds to veigs.m]: only for sa / la,
				// one eigenvalue at the end is returned as follows.
				//   sa: [lambda_RL, sup(v^T [A']v / v^T [B']v)], v = AP eigenvector (point) of the
				//       smallest approximate eigenvalue, lambda_RL = certified lower bound of RoughLower
				//   la: [inf(v^T [A']v / v^T [B']v), lambda_RU] (mirror image)
				// Basis: under B' > 0 (positive definite order; certified at entry), the Rayleigh quotient of any v != 0
				//   is at least lambda_1 and at most lambda_n [Rayleigh principle, source not checked verbatim]. The quotient is evaluated
				//   with v^T [A']v and v^T [B']v in intervals, and unless the lower endpoint of the denominator > 0 it is no claim.
				//   lambda_RL / lambda_RU are certified bounds by is_spd.
				// If the fallback path also fails, rethrow with the original exception message.
				if (!(tg_sa || tg_la)) throw;
				if (ap.eigenvectors.empty()) {
					vcp::throw_error<vcp::verification_error>(
						"spimats::policy_generalized_eigs_with_info: AP eigenvectors unavailable for Rayleigh fallback (no claim)");
				}
				const std::size_t vi = tg_sa ? ord[0] : ord[m - 1];
				if (vi >= ap.eigenvectors.size()
				    || ap.eigenvectors[vi].size() != static_cast<std::size_t>(n)) throw;
				const std::vector<_T>& v = ap.eigenvectors[vi];
				std::vector<interval_type> Av, Bv;
				vcp::spimats_kernel::mul_im_v(IA, v, Av);    // [A']v
				vcp::spimats_kernel::mul_im_v(B, v, Bv);     // [B']v
				interval_type num(_T(0)), den(_T(0));
				for (std::size_t i2 = 0; i2 < static_cast<std::size_t>(n); i2++) {
					num += v[i2] * Av[i2];
					den += v[i2] * Bv[i2];
				}
				if (!(den.lower() > _T(0))) throw;         // positivity of the denominator is not established -> the original no claim
				const interval_type rq = num / den;
				_T lam_r;
				if (tg_sa) {
					if (!rough_lower(lam_r)) throw;
					if (!(lam_r <= rq.upper())) throw;
					ray_encl = interval_type(lam_r, rq.upper());
				}
				else {
					if (!rough_upper(lam_r)) throw;
					if (!(rq.lower() <= lam_r)) throw;
					ray_encl = interval_type(rq.lower(), lam_r);
				}
				ray_fb = true;
			}
			if (ray_fb) {
				// One is returned (one even if k > 1 --- the strict version becomes a
				// state_error by the count check of the base: as the contract says)
				result.eigenvalues.clear();
				result.eigenvalues.push_back(ray_encl * restore_scale);   // to the original scale (interval multiplication)
				result.returned_count = 1;
				result.returned_real_count = 1;
				result.converged_count = 1;
				last_verify_info.veigs_index_lo.assign(1, tg_sa ? std::size_t(1) : static_cast<std::size_t>(n));
				last_verify_info.veigs_index_hi = last_verify_info.veigs_index_lo;
				result.index_lo = last_verify_info.veigs_index_lo;   // determined index (one)
				result.index_hi = last_verify_info.veigs_index_hi;
				last_verify_info.veigs_rayleigh_fallback = true;
				last_verify_info.veigs_rank_certified = 1;   // one eigenvalue at the end = rank certified
				result.rank_certified = last_verify_info.veigs_rank_certified;
				last_verify_info.stage = 4;                // success (fallback path)
				return result;
			}

			// ===============================================================
			// U5-b: Lehmann-Behnke refinement = delegation to eigsymge
			// Normative source: "Theorem 4.1.3": for X~, Y, Lambda~,
			//   let G := I - YBX~. If ||G||_inf < 1, then YBX~ is nonsingular, and with
			//   r := |Y(AX~-BX~Lambda~)|e + ||Y(AX~-BX~Lambda~)||_inf/(1-||G||_inf)*|G|e,
			//   the union of U_i := {z : |z-lambda~_i| <= r_i} contains all eigenvalues, and when a simply connected
			//   region consists of m of the U_i, m eigenvalues counted with multiplicity
			//   exist in it (multiplicity count of the connected components --- the basis of the cluster handling).
			//   Note that this has a structure of the same form as Corollary 3.2.1 of U3 (G = RA-I, row-sum norm,
			//   multiplier composition). The implementation is a delegation to the existing imats::eigsymge [checked
			//   vcp/imats.hpp, citing Miyajima 2012 Th.3].
			// Corresponding part: veigs.m (Lehmann_Behnke__). The ladder search,
			//   the doubling of err, and the index loop of veig.m are [not ported] (
			//   with the eigsymge delegation they are replaced by a one-shot evaluation of Theorem 4.1.3.
			//   veig.m is a reference for comparison only).
			// How _DP (interval dense policy) is used: the matrix<> wrapper is
			//   not in the include chain of this header, and the friend eigsymge of the wrapper is
			//   a thin forwarding of policy copy + member delegation [checked vcp/matrix.hpp],
			//   so the delegation is done by a direct policy call that gives the same
			//   computation (the derived override of _DP=pidblas is effective through the virtual
			//   mul_im_m/mul_m_im [checked pidblas.hpp]).
			// [Backend guideline]
			//   For eigenvalue use, the following should be used as _DP:
			//     double: vcp::pidblas (point side pdblas = LAPACK dsyev/dsygv)
			//     kv::dd: vcp::imats<kv::dd, vcp::pddblas>
			//     generic T (including mpfr): vcp::imats<_T, vcp::mats2<_T>>
			//       (eigsym/eigsymge of mats2 are tsyev/tsygv of tblas/tlapack
			//        + with the LAPACK info check --- a failure is a throw)
			//   The guideline of the above three families is recommended from the viewpoints of performance and
			//   the LAPACK info check.
			// ===============================================================
			std::vector<_T> flo(C), fhi(C);                // ends after refinement + intersection (valid only in the range of S)
			{
				using std::abs;
				// --- The V column correspondence (index permutation ord from the sorted order to the original order of ap) is
				// already built on the U5-a side (shared by the selected set S and the Rayleigh fallback path).
				// --- Fetching V [corresponds to V of veigs.m] ---
				// No additional eigenvalue solve: ap.eigenvectors in scope is used directly
				// (keep_ap_eigenvectors is a separate knob for keeping a snapshot and is unrelated).
				// Empty or dimension mismatch is a throw (no claim).
				if (ap.eigenvectors.size() < m) {
					vcp::throw_error<vcp::verification_error>(
						"spimats::policy_generalized_eigs_with_info: AP eigenvectors unavailable for refinement (no claim)");
				}
				for (std::size_t t = 0; t < m; t++) {
					if (ap.eigenvectors[t].size() != static_cast<std::size_t>(n)) {
						vcp::throw_error<vcp::verification_error>(
							"spimats::policy_generalized_eigs_with_info: AP eigenvector dimension mismatch (no claim)");
					}
				}
				// --- LU of Bmid (once overall; afterwards a solve for each column)
				// [corresponds to mid(B)\ ... of veigs.m] ---
				_AP Bm3;
				vcp::mid_for_approximation(B, Bm3);
				const vcp::lu_factor_handle<_T, index_type> bh =
					Bm3.policy_lu_factorize_with_info();
				if (!bh.valid()) {
					vcp::throw_error<vcp::verification_error>(
						"spimats::policy_generalized_eigs_with_info: LU factorization of mid(B) failed for refinement (no claim)");
				}
				// --- One round of refinement of a cluster (lambda local to this block) ---
				// Return false = S_B not PD / eigsymge did not succeed / breakdown of the approximation
				// (if there is a recovery candidate, retry with the next candidate).
				auto refine_once = [&](std::size_t c, std::size_t kc,
				                       const _T& rho_c, const _T& sigma_c,
				                       interval_type& lo_out, interval_type& hi_out) -> bool {
					// Shift (the equivalent of do_shift = 1) [corresponds to veigs.m]
					const _T shift = ev[clo[c]];               // lambda_shift = eig_list(r)
					// [necessary promotion (one side only)] directional guarantee of the endpoints of point - point
					const _T rho_s = (interval_type(rho_c) - shift).upper();
					const _T sigma_s = (interval_type(sigma_c) - shift).lower();
					// [A'] = [A] - shift*[B] (interval) [reuse of pencil_AB]
					const base_type IAsh = pencil_AB(shift);
					_AP Ash;
					vcp::mid_for_approximation(IAsh, Ash);     // approximate midpoint (for nV)
					// --- Construction of the column data ---
					std::vector<std::vector<_T> > Vc(kc), nV(kc);
					std::vector<std::vector<interval_type> > bv(kc), av(kc), anv(kc), errv(kc);
					for (std::size_t t = 0; t < kc; t++) {
						Vc[t] = ap.eigenvectors[ord[clo[c] + t]];
						// nV = Bmid^{-1}(Amid'*V~) --- point approximation (not used for the
						// verification: the interval evaluation of the residual err_vec carries everything)
						const linear_solve_result<_T> sres = bh.solve_with_info(
							Ash.policy_mul_vec(Ash, Vc[t]));
						if (!sres.converged) return false;
						nV[t] = sres.x;
						// Interval evaluation (R2 mixed kernel --- sparse * point column)
						vcp::spimats_kernel::mul_im_v(B, Vc[t], bv[t]);      // [B]V~
						vcp::spimats_kernel::mul_im_v(IAsh, Vc[t], av[t]);   // [A']V~
						vcp::spimats_kernel::mul_im_v(IAsh, nV[t], anv[t]);  // [A']nV
						vcp::spimats_kernel::mul_im_v(B, nV[t], errv[t]);    // [B]nV
						for (std::size_t i2 = 0; i2 < static_cast<std::size_t>(n); i2++) {
							errv[t][i2] -= av[t][i2];          // err_vec = [B]nV - [A']V~
						}
					}
					// --- k x k coefficient matrices ---
					// Err = (err_vec^T err_vec)/c (c = lambda_B_min --- conservative
					// residual energy [intent: rough domination by B >= c*I (positive semidefinite order)])
					// A0 = V~^T [B]V~/ A1 = V~^T [A']V~/
					// A2 = V~^T [A']nV - nV^T([B]nV - [A']V~) + Err
					// The inner products of point column * interval column are direct loops inside this block (kv mixed arithmetic)
					std::vector<std::vector<interval_type> > A0(kc), A1(kc), A2(kc);
					for (std::size_t p = 0; p < kc; p++) {
						A0[p].assign(kc, interval_type(_T(0)));
						A1[p].assign(kc, interval_type(_T(0)));
						A2[p].assign(kc, interval_type(_T(0)));
					}
					for (std::size_t p = 0; p < kc; p++) {
						for (std::size_t q = 0; q < kc; q++) {
							interval_type s0(_T(0)), s1(_T(0)), s2a(_T(0)), s2b(_T(0)), se(_T(0));
							for (std::size_t i2 = 0; i2 < static_cast<std::size_t>(n); i2++) {
								s0 += Vc[p][i2] * bv[q][i2];
								s1 += Vc[p][i2] * av[q][i2];
								s2a += Vc[p][i2] * anv[q][i2];
								s2b += nV[p][i2] * errv[q][i2];
								se += errv[p][i2] * errv[q][i2];
							}
							A0[p][q] = s0;
							A1[p][q] = s1;
							// [necessary promotion] Conversion to an interval that gives the division
							// by the point lambda_B_min a directional guarantee
							A2[p][q] = s2a - s2b + se / interval_type(lambda_B_min);
						}
					}
					// --- The two sides: the lower-bound side (sigma) and the upper-bound side (rho) ---
					interval_type low_end(_T(0)), up_end(_T(0));
					for (int side = 0; side < 2; side++) {
						// side 0: S_A = -A2 + sigma'A1, S_B = -A1 + sigma'A0
						// side 1: S_A = A2 - rho'A1, S_B = A1 - rho'A0
						std::vector<std::vector<interval_type> > SAe(kc), SBe(kc);
						for (std::size_t p = 0; p < kc; p++) {
							SAe[p].assign(kc, interval_type(_T(0)));
							SBe[p].assign(kc, interval_type(_T(0)));
							for (std::size_t q = 0; q < kc; q++) {
								if (side == 0) {
									SAe[p][q] = -A2[p][q] + sigma_s * A1[p][q];
									SBe[p][q] = -A1[p][q] + sigma_s * A0[p][q];
								}
								else {
									SAe[p][q] = A2[p][q] - rho_s * A1[p][q];
									SBe[p][q] = A1[p][q] - rho_s * A0[p][q];
								}
							}
						}
						// hull symmetrization (endpoint min/max --- the same method as sym_hull of U5-a.
						// A defense against the endpoint asymmetry caused by differences in the order of operations of the interval inner products)
						// [corresponds to hull(*,*')]
						for (std::size_t p = 0; p < kc; p++) {
							for (std::size_t q = p + 1; q < kc; q++) {
								for (int w = 0; w < 2; w++) {
									std::vector<std::vector<interval_type> >& M2 =
										(w == 0) ? SAe : SBe;
									const _T lo2 = (M2[p][q].lower() < M2[q][p].lower())
										? M2[p][q].lower() : M2[q][p].lower();
									const _T up2 = (M2[p][q].upper() > M2[q][p].upper())
										? M2[p][q].upper() : M2[q][p].upper();
									M2[p][q] = interval_type(lo2, up2);
									M2[q][p] = M2[p][q];
								}
							}
						}
						// Unless both endpoints of all entries of the small matrices S_A / S_B passed to eigsymge
						// are finite, it is no claim (return false -> at the caller, "Lehmann refinement
						// failed after recovery (no claim)"). Non-finite quantities (intermediate overflow for
						// large-scale input) are not used as a basis of the verification. The test uses comparisons only
						// (!(x - x == 0) sends NaN / +/-inf to the failure side. T-generic, no double cast).
						for (std::size_t p = 0; p < kc; p++) {
							for (std::size_t q = 0; q < kc; q++) {
								const _T& al = SAe[p][q].lower(); const _T& au = SAe[p][q].upper();
								const _T& bl = SBe[p][q].lower(); const _T& bu = SBe[p][q].upper();
								if (!(al - al == _T(0)) || !(au - au == _T(0))) return false;
								if (!(bl - bl == _T(0)) || !(bu - bu == _T(0))) return false;
							}
						}
						// Pre-check of the positive definiteness of S_B [corresponds to
						// isspd(hull(SB,SB'))]: for k=1, a certified positive lower endpoint;
						// for k>=2, eigsymge is applied to (S_B, I) and the lower endpoints of all enclosures > 0
						// (reuse of the tool).
						if (kc == 1) {
							if (!(SBe[0][0].lower() > _T(0))) return false;
						}
						else {
							_DP SBc, Ik;
							SBc.zeros(static_cast<int>(kc), static_cast<int>(kc));
							Ik.zeros(static_cast<int>(kc), static_cast<int>(kc));
							for (std::size_t p = 0; p < kc; p++) {
								for (std::size_t q = 0; q < kc; q++) {
									SBc.v[p + kc * q] = SBe[p][q];
								}
								Ik.v[p + kc * p] = interval_type(_T(1));
							}
							bool pd = true;
							try {
								SBc.eigsymge(Ik);          // enclosures of all eigenvalues of (S_B, I)
								for (std::size_t p = 0; p < kc; p++) {
									if (!(SBc.v[p + kc * p].lower() > _T(0))) pd = false;
								}
							}
							catch (const vcp::verification_error&) { pd = false; }
							catch (const std::exception&) { pd = false; }   // non-vcp exceptions (e.g. division by zero in an interval division) also go to no claim
							if (!pd) return false;
						}
						// Fetch the end value
						interval_type endv(_T(0));
						if (kc == 1) {
							// degenerate case of k = 1
							// (ratio of interval scalars)
							endv = SAe[0][0] / SBe[0][0];
						}
						else {
							// Delegation to eigsymge((S_A, S_B)) [corresponds to the
							// replacement of veig]. The returned enclosures have their overlaps already merged
							// [checked imats.hpp] --- the multiplicity count of the connected
							// components (the latter part of Theorem 4.1.3) gives the guarantee of the number
							// in the cluster. The lower-bound side takes the smallest lower endpoint, and the upper-bound side
							// takes the largest upper endpoint.
							_DP SAc, SBc2;
							SAc.zeros(static_cast<int>(kc), static_cast<int>(kc));
							SBc2.zeros(static_cast<int>(kc), static_cast<int>(kc));
							for (std::size_t p = 0; p < kc; p++) {
								for (std::size_t q = 0; q < kc; q++) {
									SAc.v[p + kc * q] = SAe[p][q];
									SBc2.v[p + kc * q] = SBe[p][q];
								}
							}
							try {
								SAc.eigsymge(SBc2);
							}
							catch (const vcp::verification_error&) { return false; }
							catch (const std::exception&) { return false; }
							endv = SAc.v[0];
							for (std::size_t p = 1; p < kc; p++) {
								const interval_type& dv2 = SAc.v[p + kc * p];
								if (side == 0) {
									if (dv2.lower() < endv.lower()) endv = dv2;
								}
								else {
									if (dv2.upper() > endv.upper()) endv = dv2;
								}
							}
						}
						// Unless the endpoints of the adopted end value are finite, it is no claim
						if (!(endv.lower() - endv.lower() == _T(0)) || !(endv.upper() - endv.upper() == _T(0))) return false;
						if (side == 0) low_end = endv; else up_end = endv;
					}
					// Composition: undo the shift (mixed addition of point + interval.
					// The endpoints are taken at the caller)
					lo_out = low_end + shift;
					hi_out = up_end + shift;
					return true;
				};
				// --- Refinement + recovery for each cluster.
				// Applied only to the clusters c in [c_lo, c_hi] of S ---
				for (std::size_t c = c_lo; c <= c_hi; c++) {
					const std::size_t kc = chi[c] - clo[c] + 1;
					// Candidate 1 (faithful to veigs.m): to the separation values of U5-a, the push-out of
					// veigs.m is applied for the end clusters (that there is no eigenvalue outside the end is
					// certified by the Rough test of U5-a --- the push-out is sound).
					// Candidate 2 (recovery): the raw separation values before the push-out (they differ only for the
					// end clusters --- an inner boundary cannot be pushed out and there is one candidate).
					const _T rho_raw = upj[c];
					const _T sigma_raw = dnj[c + 1];
					_T rho_push = rho_raw;
					_T sigma_push = sigma_raw;
					if (c == 0 && Nj[0] == index_type(0)) {
						const _T cand = ev[clo[0]] - abs(ev[clo[0]]);
						if (cand < rho_push) rho_push = cand;
					}
					if (c == C - 1 && Nj[C] == n) {
						const _T cand = ev[chi[C - 1]] + abs(ev[chi[C - 1]]);
						if (cand > sigma_push) sigma_push = cand;
					}
					interval_type lo_i(_T(0)), hi_i(_T(0));
					bool done = refine_once(c, kc, rho_push, sigma_push, lo_i, hi_i);
					if (!done && !(rho_push == rho_raw && sigma_push == sigma_raw)) {
						// Recovery: retake sigma/rho (second candidate)
						done = refine_once(c, kc, rho_raw, sigma_raw, lo_i, hi_i);
					}
					if (!done) {
						vcp::throw_error<vcp::verification_error>(
							"spimats::policy_generalized_eigs_with_info: Lehmann refinement failed after recovery (no claim)");
					}
					// Intersection with the separation interval of U5-a: only the width is tightened while the guarantee of
					// the number from the separation is kept. Empty intersection = implementation contradiction -> no claim.
					const _T lo_r = lo_i.lower();
					const _T hi_r = hi_i.upper();
					flo[c] = (dnj[c] > lo_r) ? dnj[c] : lo_r;
					fhi[c] = (upj[c + 1] < hi_r) ? upj[c + 1] : hi_r;
					if (!(flo[c] <= fhi[c])) {
						vcp::throw_error<vcp::verification_error>(
							"spimats::policy_generalized_eigs_with_info: refinement/separation intersection is empty (no claim)");
					}
				}
			}

			// ===============================================================
			// Check of the requested rank (sm / lm / target_*).
			// After the consistency check and the Lehmann refinement, before the output restoration (restore_scale). Let the
			// determined indices of S be [N_lo+1, N_hi] (N_lo = Nj[c_lo], N_hi = Nj[c_hi+1]), the union of the returned
			// intervals be [L, U] (the scale after normalization = flo / fhi), and sigma' be the shift after normalization
			// (0 for sm). The eigenvalues not returned are the two groups of indices <= N_lo and > N_hi.
			// One-directional predicates (both call sep_eval as it is):
			//   U(x): the right-side sep_eval is evaluated at lambda = x + delta. If rc = 0, zero = 0, and
			//         err <= inf(lambda - x), then "lambda_{N+1} > lambda - err >= x" is certified
			//         (N = neg).
			//   L(x): the left-side sep_eval is evaluated at lambda = x - delta. If rc = 0, zero = 0, and
			//         err <= inf(x - lambda), then "lambda_N < lambda + err <= x" is certified.
			//   delta = max(ratio*|x|, ratio*w, meps) (w = window width d / m), and the gap argument is
			//   delta/(1-ratio) (thr = delta. err > thr is return 2 = failure). zero = 0 is
			//   the same requirement as in the separator loop (with a zero-inertia block the attribution of N is not determined).
			//   The comparison with inf(lambda - x) instead of err <= delta is to absorb the rounding of the point
			//   computation of lambda = x +/- delta [necessary promotion].
			// Conditions:
			//   sm / target_*: d = sup max(|L - sigma'|, |U - sigma'|) (upper bound of the distance of the returned eigenvalues).
			//     (N_lo == 0 or L(sigma' - d) >= N_lo) and (N_hi == n or U(sigma' + d) <= N_hi).
			//     sigma' -/+ d is taken with directed rounding (inf / sup).
			//   lm: m = min |endpoints of the returned intervals| (lower bound of |lambda| of the returned eigenvalues. If any
			//     interval contains 0, it cannot be proved: -1).
			//     (N_lo == 0 or (U(-m) <= 0 and L(m) >= N_lo)) and
			//     (N_hi == n or (U(-m) <= N_hi and L(m) >= n))
			//     (U(-m) / L(m) are evaluated only once and shared by both clauses --- at most 2 sep_eval calls).
			// Mathematics: by Sylvester's law of inertia, N is an index count common to all members, and the err of
			//   sep_eval is certified in the direction of the side of sep_eval. If the eigenvalues not returned lie strictly outside (sm / target)
			//   or inside (lm) the window, the rank follows by comparison with the upper bound d (or the lower bound m)
			//   of the distance of the returned eigenvalues [independent derivation, source not checked verbatim].
			// A failure (return 1 / 2 of sep_eval, a condition not satisfied, an exception during the check) writes -1 and
			//   continues under record, and is no claim under require. For sa / la, being the end is already proved by the inertia (1).
			// The returned intervals and their number are not changed under off / record. The number of added sep_eval
			//   calls is recorded in veigs_rank_check_factorizations.
			// ===============================================================
			last_verify_info.veigs_rank_certified = 0;
			last_verify_info.veigs_rank_check_factorizations = 0;
			if (tg_sa || tg_la) {
				last_verify_info.veigs_rank_certified = 1;   // being the end is already proved by the inertia
			}
			else if (spi_opt.target_rank_check != spimats_options::target_rank_check_mode::off) {
				auto rank_check_ = [&]() -> int {
					const index_type N_lo = Nj[c_lo];
					const index_type N_hi = Nj[c_hi + 1];
					const bool tg_lm = (opt.target == vcp::eig_target::largest_magnitude);
					const _T sigma_p = (opt.target == vcp::eig_target::smallest_magnitude) ? _T(0) : mid(opt.shift);
					// Union [L, U] of the returned intervals and the window width w (sm / target: d, lm: m)
					_T Lb = flo[c_lo], Ub = fhi[c_lo];
					for (std::size_t c = c_lo + 1; c <= c_hi; c++) {
						if (flo[c] < Lb) Lb = flo[c];
						if (fhi[c] > Ub) Ub = fhi[c];
					}
					_T w = _T(0);
					if (tg_lm) {
						for (std::size_t c = c_lo; c <= c_hi; c++) {
							if (!(flo[c] > _T(0)) && !(fhi[c] < _T(0))) return -1;   // 0 in [flo, fhi]
							const _T e0 = abs(flo[c]), e1 = abs(fhi[c]);
							const _T mc = (e0 < e1) ? e0 : e1;
							if (c == c_lo || mc < w) w = mc;
						}
					}
					else {
						const _T d0 = abs(interval_type(Lb) - interval_type(sigma_p)).upper();
						const _T d1 = abs(interval_type(Ub) - interval_type(sigma_p)).upper();
						w = (d0 > d1) ? d0 : d1;
					}
					auto delta_of = [&](const _T& x) -> _T {
						_T dl = ratio * abs(x);
						const _T dw = ratio * w;
						if (dw > dl) dl = dw;
						if (!(dl > meps)) dl = meps;
						return dl;
					};
					// U(x): the N that certifies lambda_{N+1} > x (true on success)
					auto pred_U = [&](const _T& x, index_type& N_out) -> bool {
						const _T dl = delta_of(x);
						const _T lam = x + dl;
						const _T slack = (interval_type(lam) - interval_type(x)).lower();
						index_type neg = 0, zero = 0;
						_T err = _T(0);
						last_verify_info.veigs_rank_check_factorizations++;
						const int rc = sep_eval(lam, dl / one_m_ratio, neg, zero, err, false);
						if (rc != 0 || zero != index_type(0) || !(err <= slack)) return false;
						N_out = neg;
						return true;
					};
					// L(x): the N that certifies lambda_N < x
					auto pred_L = [&](const _T& x, index_type& N_out) -> bool {
						const _T dl = delta_of(x);
						const _T lam = x - dl;
						const _T slack = (interval_type(x) - interval_type(lam)).lower();
						index_type neg = 0, zero = 0;
						_T err = _T(0);
						last_verify_info.veigs_rank_check_factorizations++;
						const int rc = sep_eval(lam, dl / one_m_ratio, neg, zero, err, true);
						if (rc != 0 || zero != index_type(0) || !(err <= slack)) return false;
						N_out = neg;
						return true;
					};
					if (tg_lm) {
						bool haveU = false, haveL = false;
						index_type nU = 0, nL = 0;
						if (N_lo != index_type(0)) {
							if (!pred_U(-w, nU)) return -1;
							haveU = true;
							if (!(nU == index_type(0))) return -1;
							if (!pred_L(w, nL)) return -1;
							haveL = true;
							if (!(nL >= N_lo)) return -1;
						}
						if (N_hi != n) {
							if (!haveU && !pred_U(-w, nU)) return -1;
							if (!(nU <= N_hi)) return -1;
							if (!haveL && !pred_L(w, nL)) return -1;
							if (!(nL >= n)) return -1;
						}
					}
					else {
						if (N_lo != index_type(0)) {
							const _T x = (interval_type(sigma_p) - interval_type(w)).lower();
							index_type N = 0;
							if (!pred_L(x, N)) return -1;
							if (!(N >= N_lo)) return -1;
						}
						if (N_hi != n) {
							const _T x = (interval_type(sigma_p) + interval_type(w)).upper();
							index_type N = 0;
							if (!pred_U(x, N)) return -1;
							if (!(N <= N_hi)) return -1;
						}
					}
					return 1;
				};
				int certified = -1;
				try { certified = rank_check_(); }
				catch (const vcp::verification_error&) { certified = -1; }
				catch (const std::exception&) { certified = -1; }   // an exception during the check is also "could not be proved" (what is returned is not changed)
				last_verify_info.veigs_rank_certified = certified;
				if (certified != 1
				    && spi_opt.target_rank_check == spimats_options::target_rank_check_mode::require) {
					vcp::throw_error<vcp::verification_error>(
						"spimats::policy_generalized_eigs_with_info: requested rank could not be certified (no claim)");
				}
			}

			// --- Output (U5-a separation interval intersect U5-b refinement interval) ---
			// The interval after the intersection, [flo_c, fhi_c], is returned for all members of cluster c
			// (indices N_c+1..N_{c+1}). The order is ascending (the same order as the sorted ev).
			// What is returned is the clusters of S (ascending order). The determined indices
			// [N_c+1, N_{c+1}] (1-based) of each cluster are exposed in veigs_index_lo / hi.
			result.eigenvalues.clear();
			result.eigenvalues.reserve(m);
			last_verify_info.veigs_index_lo.clear();
			last_verify_info.veigs_index_hi.clear();
			std::size_t n_out = 0;
			for (std::size_t c = c_lo; c <= c_hi; c++) {
				// to the original scale: lambda = mu*2^(a-b) (interval multiplication --- enclosure)
				const interval_type encl = interval_type(flo[c], fhi[c]) * restore_scale;
				for (std::size_t t = clo[c]; t <= chi[c]; t++) {
					result.eigenvalues.push_back(encl);
					result.index_lo.push_back(static_cast<std::size_t>(Nj[c]) + 1);   // the determined indices for each member
					result.index_hi.push_back(static_cast<std::size_t>(Nj[c + 1]));
					n_out++;
				}
				last_verify_info.veigs_index_lo.push_back(static_cast<std::size_t>(Nj[c]) + 1);
				last_verify_info.veigs_index_hi.push_back(static_cast<std::size_t>(Nj[c + 1]));
			}
			result.returned_count = n_out;                 // "the number of enclosures returned" = |S|
			result.returned_real_count = n_out;
			result.converged_count = n_out;
			result.rank_certified = last_verify_info.veigs_rank_certified;   // the decision of the check of the requested rank, as it is
			last_verify_info.stage = 4;                    // success
			return result;
			}   // for e4_pass
		}
		// >>> END [SPI-U5] <<<
		return result;   // not reached
	}
};

// alias template: for users who want to replace only DP.
//   vcp::spimats_dp<double, vcp::pdblas> == spimats<double, spmats<double>, pdblas>
template <typename _T, class _DP>
using spimats_dp = spimats<_T, vcp::spmats<_T>, _DP>;

} // namespace vcp

#endif // VCP_SPIMATS_HPP
