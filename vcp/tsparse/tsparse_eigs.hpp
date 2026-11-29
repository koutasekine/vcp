// VCP Library
// http ://verified.computation.jp
//
// VCP Library is licensed under the BSD 3 - clause "New" or "Revised" License

#pragma once

#ifndef VCP_TSPARSE_EIGS_HPP
#define VCP_TSPARSE_EIGS_HPP

#include <cstddef>

namespace vcp {

// ---------------------------------------------------------------------------
// Solver method
// ---------------------------------------------------------------------------
enum class eig_solver_method {
	lanczos,
	// NOTE: `arnoldi` is an alias of the Krylov-Schur
	// driver (used_method = "arnoldi(krylov_schur)").
	arnoldi,
	shift_invert_lanczos,
	shift_invert_arnoldi,
	dense_fallback_explicit,
	// Explicit low-level selection of the solvers.
	thick_restart_lanczos,
	krylov_schur,
	// Automatic routing -- the eig_options<T> default.
	//   use_shift == true                  -> shift-invert
	//   n <= eig_auto_dense_threshold      -> dense (jacobi / real Schur)
	//   certainly symmetric                -> thick_restart_lanczos
	//   otherwise (incl. uncertifiable)    -> krylov_schur
	auto_select
};

// ---------------------------------------------------------------------------
// Tuning constants of the automatic routing (single named definition, no per-solver
// hardcoding)
// ---------------------------------------------------------------------------
// auto_select routes to the dense fallback when n <= this threshold.  There is
// no wall-clock crossover vs the iterative solvers (they are faster whenever
// they converge); the threshold bounds the region where the default path is
// CERTAIN to produce an answer at acceptable worst-case cost (~4.4s at n=300).
constexpr std::size_t eig_auto_dense_threshold = 300;
// Jacobi rotation-budget floor for the auto dense SYMMETRIC branch:
// budget = max(options.max_iter, eig_auto_jacobi_budget_factor * n * n).
// (~10 sweeps; measured need at n=300 is <= 2e5 rotations, floor = 4.5e5.)
// The dense route is mv-free (outside the matrix-vector budget); on
// adversarial dense spectra exceeding the floor the outcome is reported as
// not converged.  The explicit dense_fallback_explicit path keeps the legacy
// max_iter interpretation unchanged.
constexpr std::size_t eig_auto_jacobi_budget_factor = 5;

// backward compat alias
typedef eig_solver_method eig_method;

// ---------------------------------------------------------------------------
// Eigenvalue target
// ---------------------------------------------------------------------------
enum class eig_target {
	largest_magnitude,
	smallest_magnitude,
	largest_algebraic,
	smallest_algebraic,
	target_magnitude,
	target_real
};

// backward compat alias
typedef eig_target eigs_target;

// ---------------------------------------------------------------------------
// Orthogonalization method (extended)
// ---------------------------------------------------------------------------
enum class orthogonalization_method {
	modified_gram_schmidt,
	classical_gram_schmidt_twice
};

// ---------------------------------------------------------------------------
// Matrix structure hint
// ---------------------------------------------------------------------------
enum class matrix_structure_hint {
	auto_detect,
	general,
	symmetric,
	hermitian
};

// ---------------------------------------------------------------------------
// Generalized eig method (kept for backward compat)
// ---------------------------------------------------------------------------
enum class generalized_eig_method {
	diagonal_or_operator
};

} // namespace vcp

#endif
