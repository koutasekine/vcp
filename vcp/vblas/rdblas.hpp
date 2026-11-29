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

#ifndef VBLAS_RDBLAS_HPP
#define VBLAS_RDBLAS_HPP

// rdblas: double BLAS with a specified rounding mode (all routines needed to build LAPACK)
//
// - A routine that contains FP operations has r prepended to its BLAS name and rounding_mode
//   added at the end of its arguments (1: rounding upward, -1: rounding downward, otherwise: rounding to nearest).
//   Example: dgemm -> rdgemm(transa, transb, m, n, k, alpha, A, lda, B, ldb,
//                       beta, C, ldc, rounding_mode)
// - A routine that contains no FP operations keeps the same name as in BLAS: dcopy, dswap, idamax
//   (the return value of idamax is a 0-based index)
// - Matrices are column-major. For every routine, the rounding modes of the calling thread and of
//   each OpenMP worker thread are saved before the computation, changed to the specified rounding for the computation,
//   and restored to the original rounding mode in each thread on exit.
// - O(N^3) routine (rdgemm / rdgemmtr / rdsymm / rdsyrk / rdsyr2k / rdtrmm /
//   rdtrsm) use rmatmul as their core (AVX-512 / AVX2+FMA / NEON / no-SIMD is selected
//   automatically at compile time).
//
// Level 1: rdscal rdaxpy rddot rdasum rdnrm2 rdrot rdrotg rdrotm rdrotmg
//          dcopy dswap idamax
// Level 2: rdgemv rdgbmv rdsymv rdsbmv rdspmv rdtrmv rdtbmv rdtpmv
//          rdtrsv rdtbsv rdtpsv rdger rdsyr rdspr rdsyr2 rdspr2
// Level 3: rdgemm rdgemmtr rdsymm rdsyrk rdsyr2k rdtrmm rdtrsm
//          (rdgemmtr corresponds to GEMMTR, which was added in LAPACK 3.12.1)

#include "rdblas_common.hpp"
#include "rdblas_level1.hpp"
#include "rdblas_level2.hpp"
#include "rdblas_level3.hpp"

#endif // VBLAS_RDBLAS_HPP
