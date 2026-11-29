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

#ifndef VBLAS_RDLAPACK_HPP
#define VBLAS_RDLAPACK_HPP

// rdlapack: double LAPACK with a specified rounding mode (port of reference LAPACK 3.12.1)
//
// - Routines that contain FP operations have r prepended to the LAPACK name and
//   rounding_mode appended as the last argument (1: upward, -1: downward, otherwise: to nearest).
//   Example: dgesv -> rdgesv(n, nrhs, A, lda, ipiv, B, ldb, rounding_mode)
// - All floating-point operations (the four arithmetic operations and square roots, in both the BLAS part and the scalar part) are
//   executed in the same specified rounding mode, and on exit the rounding mode in effect before the call is
//   restored (for the BLAS part, rdblas guarantees this for all OpenMP worker threads as well).
// - Note that this only "computes all operations in the same rounding mode";
//   it is not verified numerical computation (rigorous error bounds by interval arithmetic).
// - Matrices are column-major and indices are 0-based (exceptions: ipiv of the rdsytrf family is
//   1-based and signed as in LAPACK, and ilo/ihi of the rdgebal/rdgehrd family are 1-based).
// - The LAPACK INFO is the return value (int). Argument errors throw vcp::invalid_argument.
// - There are no WORK/LWORK arguments; workspace is allocated internally.
//
// Provided routines (driver routines):
//   rdgesv  rdposv  rdsysv  rdgbsv  rdpbsv      (systems of linear equations)
//   rdgels                                      (least squares)
//   rdgetri rdpotri rdtrtri                     (inverse matrix)
//   rdsyev  rdsygv                              (symmetric eigenvalues)
//   rdsyevd rdsygvd                             (symmetric eigenvalues, divide and conquer)
//   rdgeev                                      (nonsymmetric eigenvalues)
//   rdgesvd                                     (singular value decomposition)
// For the factorization and auxiliary routines, see each header.

#include "rdlapack_common.hpp"
#include "rdlapack_aux.hpp"
#include "rdlapack_lu.hpp"
#include "rdlapack_chol.hpp"
#include "rdlapack_qr.hpp"
#include "rdlapack_eig.hpp"
#include "rdlapack_svd.hpp"
#include "rdlapack_geev.hpp"
#include "rdlapack_sy.hpp"
#include "rdlapack_band.hpp"
#include <vcp/vlapack/rdlapack_eigdc.hpp>

#endif // VBLAS_RDLAPACK_HPP
