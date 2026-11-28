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

#ifndef TBLAS_TBLAS_HPP
#define TBLAS_TBLAS_HPP

// tblas: BLAS with the element type T as a template parameter (umbrella header)
//
// - Function names are those of double BLAS with d replaced by t (dgemm -> tgemm<T> and so on,
//   idamax -> itamax). Arguments are in the same order as reference BLAS (there is no rounding_mode)
// - Matrices are column-major, indices are 0-based, scalars are passed as const T&
// - The rounding mode is not handled. Use vblas/rdblas when a specified rounding mode is needed
// - For the requirements on the element type T (R1-R4) and how each routine relates to them, see docs/kernels/tblas.md
//
// Provided routines:
//   Level 1: tcopy tswap itamax tscal taxpy tdot tasum tnrm2
//            trot trotg trotm trotmg
//   Level 2: tgemv tgbmv tsymv tsbmv tspmv ttrmv ttbmv ttpmv ttrsv ttbsv ttpsv
//            tger tsyr tspr tsyr2 tspr2
//   Level 3: tgemm tgemmtr tsymm tsyrk tsyr2k ttrmm ttrsm

#include "tblas_common.hpp"
#include "tblas_level1.hpp"
#include "tblas_level2.hpp"
#include "tblas_level3.hpp"

#endif // TBLAS_TBLAS_HPP
