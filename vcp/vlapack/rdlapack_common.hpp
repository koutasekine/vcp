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
// rdblas, rounding-mode argument added, workspace arguments removed.
// ----------------------------------------------------------------------------

#pragma once

#ifndef VBLAS_RDLAPACK_COMMON_HPP
#define VBLAS_RDLAPACK_COMMON_HPP

// Common foundation of rdlapack (double LAPACK with a specified rounding mode).
// This is reference LAPACK 3.12.1 (BSD license, http://www.netlib.org/lapack/)
// ported to C++ with the BLAS calls replaced by rdblas.
//
// - The convention for rounding_mode is the same as rdblas: 1 upward, -1 downward, otherwise to nearest
// - On entry, each routine saves the rounding mode of the calling thread, changes it to the specified rounding,
//   and restores it on exit (RoundingGuard). The O(N^3) part is executed by rdblas, and
//   rdblas performs the same save, change and restore for each OpenMP worker thread as well.
// - Matrices are column-major and indices (ipiv etc.) are 0-based.
// - The LAPACK INFO is returned as the return value (int). Argument errors corresponding to INFO < 0
//   throw vcp::invalid_argument as in rdblas (xerbla is not called).
// - There are no LAPACK WORK/LWORK arguments; workspace of the optimal size is allocated internally
//   with std::vector.

#include <cfloat>
#include <cmath>
#include <cstddef>
#include <cstring>
#include <stdexcept>
#include <vector>

#include <vcp/vblas/rdblas.hpp>

#pragma STDC FENV_ACCESS ON

namespace vblas_rdlapack_detail {

using vblas_rdblas_detail::RoundingGuard;
using vblas_rdblas_detail::fe_rounding;
using vblas_rdblas_detail::option_is;

inline void rdlapack_error(const char* message) {
	vblas_rdblas_detail::rdblas_error(message);
}

// Fortran SIGN(a, b): attach the sign of b (IEEE, -0 is negative) to |a|
inline double f_sign(const double a, const double b) {
	return std::signbit(b) ? -std::fabs(a) : std::fabs(a);
}

// Equivalent of LAPACK ILAENV (double real routines only, default values of reference LAPACK 3.12.1).
// name is the upper-case name without the precision letter ("GETRF" and so on).
// ispec = 1: block size NB, 2: minimum block size NBMIN, 3: crossover point NX
inline int ilaenv(const int ispec, const char* name, const int n1, const int n2, const int n3, const int n4) {
	(void)n1;
	(void)n3;
	if (ispec == 1) {
		if (std::strcmp(name, "GETRF") == 0 || std::strcmp(name, "GETRI") == 0) {
			return 64;
		}
		if (std::strcmp(name, "GEQRF") == 0 || std::strcmp(name, "GERQF") == 0 ||
			std::strcmp(name, "GELQF") == 0 || std::strcmp(name, "GEQLF") == 0) {
			return 32;
		}
		if (std::strcmp(name, "GEHRD") == 0 || std::strcmp(name, "GEBRD") == 0) {
			return 32;
		}
		if (std::strcmp(name, "POTRF") == 0 || std::strcmp(name, "SYTRF") == 0 ||
			std::strcmp(name, "SYGST") == 0) {
			return 64;
		}
		if (std::strcmp(name, "SYTRD") == 0) {
			return 32;
		}
		if (std::strncmp(name, "ORG", 3) == 0 || std::strncmp(name, "ORM", 3) == 0) {
			return 32;
		}
		if (std::strcmp(name, "GBTRF") == 0) {
			return n4 <= 64 ? 1 : 32;
		}
		if (std::strcmp(name, "PBTRF") == 0) {
			return n2 <= 64 ? 1 : 32;
		}
		if (std::strcmp(name, "TRTRI") == 0 || std::strcmp(name, "LAUUM") == 0 ||
			std::strcmp(name, "TREVC") == 0) {
			return 64;
		}
		return 1;
	}
	if (ispec == 2) {
		if (std::strcmp(name, "SYTRF") == 0) {
			return 8;
		}
		return 2;
	}
	if (ispec == 3) {
		if (std::strcmp(name, "GEQRF") == 0 || std::strcmp(name, "GERQF") == 0 ||
			std::strcmp(name, "GELQF") == 0 || std::strcmp(name, "GEQLF") == 0 ||
			std::strcmp(name, "GEHRD") == 0 || std::strcmp(name, "GEBRD") == 0) {
			return 128;
		}
		if (std::strcmp(name, "SYTRD") == 0) {
			return 32;
		}
		if (std::strncmp(name, "ORG", 3) == 0) {
			return 128;
		}
		return 0;
	}
	return -1;
}

} // namespace vblas_rdlapack_detail

namespace vcp {

// LAPACK DLAMCH: returns machine parameters (constants only, independent of the rounding mode)
//   'E' eps (relative machine epsilon, 2^-53), 'S' safe minimum, 'B' base,
//   'P' eps*base, 'N' number of mantissa bits, 'R' rounding (1.0), 'M' emin,
//   'U' underflow threshold, 'L' emax, 'O' overflow threshold
inline double dlamch(const char cmach) {
	using vblas_rdlapack_detail::option_is;
	if (option_is(cmach, 'E')) {
		return DBL_EPSILON * 0.5;
	}
	if (option_is(cmach, 'S')) {
		return DBL_MIN;
	}
	if (option_is(cmach, 'B')) {
		return 2.0;
	}
	if (option_is(cmach, 'P')) {
		return DBL_EPSILON;
	}
	if (option_is(cmach, 'N')) {
		return 53.0;
	}
	if (option_is(cmach, 'R')) {
		return 1.0;
	}
	if (option_is(cmach, 'M')) {
		return -1021.0;
	}
	if (option_is(cmach, 'U')) {
		return DBL_MIN;
	}
	if (option_is(cmach, 'L')) {
		return 1024.0;
	}
	if (option_is(cmach, 'O')) {
		return DBL_MAX;
	}
	vblas_rdlapack_detail::rdlapack_error("dlamch: invalid cmach");
	return 0.0;
}

} // namespace vcp

#endif // VBLAS_RDLAPACK_COMMON_HPP
