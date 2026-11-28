// VCP Library
// http ://verified.computation.jp
//
// VCP Library is licensed under the BSD 3 - clause "New" or "Revised" License
//
// vcp/tsparse/tsparse_honest_termination.hpp
//
// The single core implementation of the termination check.
// The TRL, public lanczos, and shift-invert paths share this core (do not copy it).
// tsparse_restart.hpp has thin overloads for ritz_pair/locked_pair, which
// delegate to the core in this header.
//
// Depends only on tsparse_scalar / tsparse_eigs / tsparse_eigen_selection
// (including it from tsparse_lanczos.hpp creates no include cycle to spmatrix.hpp).

#pragma once

#ifndef VCP_TSPARSE_HONEST_TERMINATION_HPP
#define VCP_TSPARSE_HONEST_TERMINATION_HPP

#include <algorithm>
#include <complex>
#include <cstddef>
#include <vector>

#include <vcp/tsparse/tsparse_scalar.hpp>
#include <vcp/tsparse/tsparse_eigs.hpp>
#include <vcp/tsparse/tsparse_eigen_selection.hpp>

namespace vcp {
namespace tsparse {

// ---------------------------------------------------------------------------
// honest_termination_check_
//
// The single implementation of the stopping rule, called just before declaring converged.
//
// Returns false (termination withheld) when a not-converged active candidate "certainly" exists
// on the target side (inside) of the worst value of the set to be returned (the prefix k of
// locked_values in target order). Otherwise true (no visible contradiction -- termination is allowed).
//
// Comparison convention: the plain comparison operators of T are certainly
// comparisons for interval. The result falls to the continue (false) side only when "there is a
// not-converged candidate that is verified to be inside"; indeterminate falls to the allow-termination (true) side.
// (converged is the decision of each solver itself.)
//
// Note: this is not a verification of completeness. It is the rule "do not ignore a contradiction
// that is visible in the current subspace". The caller must separately ensure freshness (that the
// candidate set was computed in a subspace that knows the current locked prefix).
// ---------------------------------------------------------------------------
template <class T>
bool honest_termination_check_(
	const std::vector<T>& active_values,
	const std::vector<bool>& active_converged,
	const std::vector<T>& locked_values,
	const std::size_t k,
	const eig_target target,
	const typename vcp::tsparse_scalar::real_type<T>::type& shift)
{
	typedef typename vcp::tsparse_scalar::real_type<T>::type real_type;
	typedef std::complex<real_type> complex_type;

	if (k == 0) return true;
	// A converged declaration with fewer than k values to return is not allowed (a guard
	// against miscounting on the caller side).
	if (locked_values.size() < k) return false;

	// Worst value of the prefix k to be returned: the k-th of locked in target order.
	// The order uses the same selection function as at return time (select_eigen_indices_from_real).
	const std::vector<std::size_t> order =
		vcp::tsparse_eigen_selection::select_eigen_indices_from_real(
			locked_values, locked_values.size(), target, shift);
	if (order.size() < k) return false;
	const T worst_returned = locked_values[order[k - 1]];

	const real_type worst_key = vcp::tsparse_eigen_selection::target_distance(
		complex_type(vcp::tsparse_scalar::real_part(worst_returned), real_type(0)),
		target, shift);
	const bool prefer_large =
		(target == eig_target::largest_magnitude ||
		 target == eig_target::largest_algebraic);

	const std::size_t n_active =
		(active_values.size() < active_converged.size())
			? active_values.size() : active_converged.size();
	for (std::size_t i = 0; i < n_active; i++) {
		if (active_converged[i]) continue;   // converged candidates are handled on the lock side
		const real_type key = vcp::tsparse_eigen_selection::target_distance(
			complex_type(vcp::tsparse_scalar::real_part(active_values[i]), real_type(0)),
			target, shift);
		// fall to the continue side (false) only when certainly-inner
		const bool certainly_inner = prefer_large ? (key > worst_key)
		                                          : (key < worst_key);
		if (certainly_inner) return false;
	}
	return true;
}

// ---------------------------------------------------------------------------
// honest_termination_check_complex_
//
// Termination check that supports complex candidates. The implementation is the same certainly-inner
// rule as the real version above; only the target metric of a candidate is taken on the complex value (re, im)
// (algebraic targets = real part, magnitude targets = hypot. Delegated to tsparse_eigen_selection::target_distance).
// The returned set (locked_values) is real only (complex pairs are not returned as converged).
//
// When active_imag is all zero, this function returns the same decision as the real version
// honest_termination_check_.
// The TRL/lanczos/si_lanczos paths do not call
// this overload.
// ---------------------------------------------------------------------------
template <class R>
bool honest_termination_check_complex_(
	const std::vector<R>& active_real,
	const std::vector<R>& active_imag,
	const std::vector<bool>& active_converged,
	const std::vector<R>& locked_values,
	const std::size_t k,
	const eig_target target,
	const R& shift)
{
	typedef std::complex<R> complex_type;

	if (k == 0) return true;
	if (locked_values.size() < k) return false;

	const std::vector<std::size_t> order =
		vcp::tsparse_eigen_selection::select_eigen_indices_from_real(
			locked_values, locked_values.size(), target, shift);
	if (order.size() < k) return false;
	const R worst_returned = locked_values[order[k - 1]];

	const R worst_key = vcp::tsparse_eigen_selection::target_distance(
		complex_type(worst_returned, R(0)), target, shift);
	const bool prefer_large =
		(target == eig_target::largest_magnitude ||
		 target == eig_target::largest_algebraic);

	std::size_t n_active = active_real.size();
	if (active_imag.size() < n_active) n_active = active_imag.size();
	if (active_converged.size() < n_active) n_active = active_converged.size();
	for (std::size_t i = 0; i < n_active; i++) {
		if (active_converged[i]) continue;
		const R key = vcp::tsparse_eigen_selection::target_distance(
			complex_type(active_real[i], active_imag[i]), target, shift);
		const bool certainly_inner = prefer_large ? (key > worst_key)
		                                          : (key < worst_key);
		if (certainly_inner) return false;
	}
	return true;
}

// ---------------------------------------------------------------------------
// honest_termination_check_complex_pairs_
//
// Termination check for the case where the returned set (locked) contains complex conjugate pairs. Each item
// of locked is a real eigenvalue (im = 0, 1 slot) or a complex pair (one representative entry with im > 0,
// 2 slots). The worst key is the target_distance(complex(re, im)) of "the last item when locked, in target
// order, is filled up to the slot count k_slots".
// The certainly-inner rule on the active side is the same as honest_termination_check_complex_.
//
// The ordering is done by an own selection loop that tolerates a partial order (the module scalar R is not
// passed to algorithms that assume a strict weak ordering (SWO), such as std::sort). The comparisons are certainly, and
// indeterminate falls to the "cannot be said to be preferred" side (the selection only becomes more conservative
// and never falls to the side of a false claim -- the last defense is the exact residual).
// ---------------------------------------------------------------------------
template <class R>
bool honest_termination_check_complex_pairs_(
	const std::vector<R>& active_real,
	const std::vector<R>& active_imag,
	const std::vector<bool>& active_converged,
	const std::vector<R>& locked_real,
	const std::vector<R>& locked_imag,
	const std::size_t k_slots,
	const eig_target target,
	const R& shift)
{
	typedef std::complex<R> complex_type;

	if (k_slots == 0) return true;
	if (locked_real.size() != locked_imag.size()) return false;

	const bool prefer_large =
		(target == eig_target::largest_magnitude ||
		 target == eig_target::largest_algebraic);

	// key and slot count of each locked item
	const std::size_t m = locked_real.size();
	std::vector<R> key(m, R(0));
	std::vector<std::size_t> slots(m, 1);
	std::size_t total_slots = 0;
	for (std::size_t i = 0; i < m; i++) {
		key[i] = vcp::tsparse_eigen_selection::target_distance(
			complex_type(locked_real[i], locked_imag[i]), target, shift);
		if (locked_imag[i] > R(0)) slots[i] = 2;
		total_slots += slots[i];
	}
	if (total_slots < k_slots) return false;   // a declaration with too few values to return is not allowed

	// own selection in target order (linear scan. Ties go to the smallest index)
	std::vector<bool> used(m, false);
	std::size_t filled = 0;
	R worst_key = R(0);
	bool have_worst = false;
	while (filled < k_slots) {
		std::size_t best = m;
		for (std::size_t i = 0; i < m; i++) {
			if (used[i]) continue;
			if (best == m) { best = i; continue; }
			const bool better = prefer_large ? (key[i] > key[best])
			                                 : (key[i] < key[best]);
			if (better) best = i;
		}
		if (best == m) break;   // all consumed (not reached, because total_slots was checked)
		used[best] = true;
		filled += slots[best];
		worst_key = key[best];
		have_worst = true;
	}
	if (!have_worst) return false;

	std::size_t n_active = active_real.size();
	if (active_imag.size() < n_active) n_active = active_imag.size();
	if (active_converged.size() < n_active) n_active = active_converged.size();
	for (std::size_t i = 0; i < n_active; i++) {
		if (active_converged[i]) continue;
		const R akey = vcp::tsparse_eigen_selection::target_distance(
			complex_type(active_real[i], active_imag[i]), target, shift);
		const bool certainly_inner = prefer_large ? (akey > worst_key)
		                                          : (akey < worst_key);
		if (certainly_inner) return false;
	}
	return true;
}

// ---------------------------------------------------------------------------
// locked_prefix_indices_   (helper for the freshness guard)
//
// The locked indices (ascending order) that form the target-order prefix k to be returned.
// Used to decide "whether the current subspace was built after the last change of the prefix".
// A lock outside the prefix does not change this set, which prevents successive locks of outer
// candidates from requesting the verification again forever (runaway).
// ---------------------------------------------------------------------------
template <class T>
std::vector<std::size_t> locked_prefix_indices_(
	const std::vector<T>& locked_values,
	const std::size_t k,
	const eig_target target,
	const typename vcp::tsparse_scalar::real_type<T>::type& shift)
{
	std::vector<std::size_t> order =
		vcp::tsparse_eigen_selection::select_eigen_indices_from_real(
			locked_values, locked_values.size(), target, shift);
	if (order.size() > k) order.resize(k);
	std::sort(order.begin(), order.end());
	return order;
}

// ---------------------------------------------------------------------------
// The single definition of the acceptance scale of the residual (scattered or duplicated
// scale definitions are forbidden. It must not be redefined on the solver side).
//
//   scale(|theta|, ||A||_est) = max(1 + |theta|, ||A||_est)
//
// It is used by the lambda-form lock gate passed to the Krylov-Schur core
// (KsLambdaGate in spmats_eigs.hpp); the criterion is res_abs <= tol*scale.
//
// Definition of ||A||_est per path (gathered and documented in this one place):
//   - dispatch layer that holds the matrix (lambda-form lock gate): the exact value of ||A||_inf
//     (O(nnz), deterministic)
//   - TRL (apply abstraction, does not hold the matrix): the running maximum of the inf norm of the
//     projected tridiagonal observed over the whole run, max_i(|beta_{i-1}| + |alpha_i| + |beta_i|). Since
//     |alpha_i|,|beta_i| <= ||A||_2, this is a deterministic estimate of at most 3||A||_2 (<= 3||A||_inf when
//     symmetric), and it does not equal the exact value of ||A||_inf (the scale values are not the same across paths).
//     No additional apply, and the trajectory of the run is unchanged.
//   - the in-run acceptance of the KS driver stays at scale (1 + |theta|) (the side stricter than the
//     contract does not break the implication of the acceptance condition)
//   - the acceptance scale of the dense path is max(tol, tol*10n)
// ---------------------------------------------------------------------------
// Internal use only; not meant to be called by users.
template <class R>
R c1_revised_scale_(const R& theta_abs, const R& anorm_est)
{
	R s = R(1) + theta_abs;
	if (anorm_est > s) s = anorm_est;
	return s;
}

// ---------------------------------------------------------------------------
// The single definition of the acceptance scale of the generalized problem (local reimplementation
// is forbidden. It must not be redefined on the solver side).
//
//   scale(|theta|, ||A||_est, ||B||_est) = max(1 + |theta|, ||A||_est + |theta|*||B||_est)
//
// The backward-stability floor of the generalized residual r = ||A x - theta B x|| is ~eps*(||A|| + |theta|*||B||),
// which has the same origin as the revised scale of the standard problem. The implementation reuses the standard
// helper c1_revised_scale_, which fixes the single definition structurally. The standard problem (B = I, no ||B|| term)
// degenerates, as the specialization bnorm_est = 0, to a bit-identical match with c1_revised_scale_.
// Pass the exact values of ||.||_inf for ||A||_est and ||B||_est (the same as the dispatch-layer convention).
// ---------------------------------------------------------------------------
template <class R>
R c1_generalized_scale_(const R& theta_abs, const R& anorm_est, const R& bnorm_est)
{
	return c1_revised_scale_<R>(theta_abs, anorm_est + theta_abs * bnorm_est);
}

// ---------------------------------------------------------------------------
// Audit of duplicated directions among the returned pairs (detection only).
//
// The signature of a ghost duplicate (a simple eigenvalue returned twice) is "a pair of returned
// vectors that is nearly parallel (|cos| ~= 1 - direction error^2 ~= 1 - 1e-12)".
// The |cos| of true multiplicity copies (orthogonal system) or of a legitimate non-orthogonal eigensystem
// (non-normal, B!=I) does not reach 1 - 1e-6 (only an extreme system of the kappa(B) ~ 1e6 class can be
// falsely detected, and even then the result is demote-only = the NONCONV side -- never a false claim).
// All-pairs Gram check (stronger than grouping by value). The threshold 1 - 1e-6 has a margin of ~6 digits
// on both sides, to the ghost signature (1 - 1e-12) and to legitimate pairs.
// The comparison is a failure-side gate (!(x < thr) -- an indeterminate interval falls to the detection side =
// the demote side). On detection the caller only demotes to converged=false
// (no thinning, no automatic repair).
// ---------------------------------------------------------------------------
template <class T>
bool returned_pair_duplicate_direction_found_(
	const std::vector<std::vector<T> >& eigenvectors)
{
	typedef typename vcp::tsparse_scalar::real_type<T>::type R;
	const R thr = R(1) - vcp::tsparse_scalar::decimal_power_negative<R>(6);
	const std::size_t m = eigenvectors.size();
	for (std::size_t i = 0; i < m; i++) {
		const R ni = vcp::tsparse_scalar::real_norm_value(eigenvectors[i]);
		if (!(ni > R(0))) continue;
		for (std::size_t j = i + 1; j < m; j++) {
			if (eigenvectors[j].size() != eigenvectors[i].size()) continue;
			const R nj = vcp::tsparse_scalar::real_norm_value(eigenvectors[j]);
			if (!(nj > R(0))) continue;
			const R c = vcp::tsparse_scalar::abs_value(
				vcp::tsparse_scalar::real_dot_value(eigenvectors[i], eigenvectors[j]))
				/ (ni * nj);
			if (!(c < thr)) return true;   // failure-side gate
		}
	}
	return false;
}

} // namespace tsparse
} // namespace vcp

#endif // VCP_TSPARSE_HONEST_TERMINATION_HPP
