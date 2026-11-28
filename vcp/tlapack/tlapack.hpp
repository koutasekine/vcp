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
// Modified by Kouta Sekine (2026): translated to C++ templates over a generic
// element type T, BLAS calls replaced by tblas (no rounding-mode control),
// workspace arguments removed.
// ----------------------------------------------------------------------------

#pragma once

#ifndef TLAPACK_TLAPACK_HPP
#define TLAPACK_TLAPACK_HPP

// tlapack: LAPACK with the element type T as a template parameter
// (template version of vlapack/rdlapack, which derives from reference LAPACK 3.12.1)
//
// - Function names are those of double LAPACK with d replaced by t (dgesv -> tgesv<T> and so on).
//   The arguments are those of rdlapack without rounding_mode (= the same order as reference LAPACK).
// - Rounding modes are not handled. Use vlapack/rdlapack when a specified rounding mode is needed.
// - The requirements on the element type T are in docs/kernels/tlapack.md:
//   in addition to R1-R4 of tblas (the four arithmetic operations, comparisons, abs/sqrt through ADL),
//   R5: a specialization of std::numeric_limits<T> (epsilon/min/max/radix/digits),
//   R6: == with NaN is false (so that the default tisnan = !(x == x) works).
//   double / float / long double / kv::dd / kv::mpfr<N> can be used without additional work.
//   Interval types are out of scope (many branches; mathematically inappropriate).
// - Matrices are column-major and indices are 0-based (exceptions: ipiv of the tsytrf family is
//   1-based and signed as in LAPACK, and ilo/ihi of the tgebal/tgehrd family are 1-based).
// - The LAPACK INFO is the return value (int). Argument errors throw vcp::invalid_argument.
// - There are no WORK/LWORK arguments; workspace is allocated internally.
//
// Provided routines (driver routines):
//   tgesv  tposv  tsysv  tgbsv  tpbsv      (systems of linear equations)
//   tgels                                  (least squares)
//   tgetri tpotri ttrtri                   (inverse matrix)
//   tsyev  tsygv                           (symmetric eigenvalues)
//   tsyevd tsygvd                          (symmetric eigenvalues, divide and conquer)
//   tgeev                                  (nonsymmetric eigenvalues)
//   tgesvd                                 (singular value decomposition)
// For the factorization and auxiliary routines, see each header.

#include "tlapack_common.hpp"
#include "tlapack_aux.hpp"
#include "tlapack_lu.hpp"
#include "tlapack_chol.hpp"
#include "tlapack_qr.hpp"
#include "tlapack_eig.hpp"
#include "tlapack_svd.hpp"
#include "tlapack_geev.hpp"
#include "tlapack_sy.hpp"
#include "tlapack_band.hpp"
#include <vcp/tlapack/tlapack_eigdc.hpp>

#endif // TLAPACK_TLAPACK_HPP
