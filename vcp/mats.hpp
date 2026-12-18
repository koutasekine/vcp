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

#ifndef VCP_MATS_HPP
#define VCP_MATS_HPP

#ifdef VCP_NOMP
#ifndef VCP_MATS_NOMP
#define VCP_MATS_NOMP
#endif
#endif

//If you define Micro of rand_debug, then the function rand display a 'warning'.
//#define rand_debug

#include <iostream>
#include <algorithm>
#include <vector>
#include <cmath>
#include <limits>
#include <random>
#include <initializer_list>
#include <utility>
#include <cstddef>

#include <vcp/error.hpp>

#include <vcp/mbool.hpp>
#include <atomic>
#include <exception>

namespace vcp{
	typedef std::ptrdiff_t index_t;   // 64-bit element index / element count type

	template <typename _T> class mats {
	public:
		vcp::index_t row;
		vcp::index_t column;
		vcp::index_t n;
		char type;      //'N':NULL  'S':Scala  'R' Row Vector 'C':Column Vector 'M':Matrix
		std::vector< _T > v;

		mats() {
			this->row = 0;
			this->column = 0;
			this->n = 0;
			this->type = 'N';
		}
		virtual ~mats() = default;
		mats(const mats&) = default;
		mats(mats&&) = default;
		mats& operator=(const mats& A) = default;
		mats& operator=(mats&& A) = default;

		// A = A+B
		void addmm(const mats< _T >& B) {
			if (row != B.row || column != B.column) {
				vcp::throw_error<vcp::dimension_error>("addmm: dimension mismatch");
			}
			if (type == 'S') {
				v[0] += B.v[0];
				return;
			}
			else {
				{ // capture exceptions thrown inside the OpenMP region
				std::atomic<bool> omp_caught(false);
				std::exception_ptr omp_eptr;
#ifdef _OPENMP
#ifndef VCP_MATS_NOMP
				#pragma omp parallel for
#endif
#endif	
				for (vcp::index_t i = 0; i < n; i++) {
					try {
					v[i] += B.v[i];
					}
					catch (...) {
						bool omp_expected = false;
						if (omp_caught.compare_exchange_strong(omp_expected, true)) omp_eptr = std::current_exception();
					}
				}
				if (omp_caught.load()) std::rethrow_exception(omp_eptr);
				} // end of the exception-capturing block
				return;
			}
		}
		// A = a+A
		void addsm(const _T a) {
			if (type == 'S') {
				v[0] = a + v[0];
				return;
			}
			else {
				{ // capture exceptions thrown inside the OpenMP region
				std::atomic<bool> omp_caught(false);
				std::exception_ptr omp_eptr;
#ifdef _OPENMP
#ifndef VCP_MATS_NOMP
				#pragma omp parallel for
#endif
#endif	
				for (vcp::index_t i = 0; i < n; i++) {
					try {
					v[i] = a + v[i];
					}
					catch (...) {
						bool omp_expected = false;
						if (omp_caught.compare_exchange_strong(omp_expected, true)) omp_eptr = std::current_exception();
					}
				}
				if (omp_caught.load()) std::rethrow_exception(omp_eptr);
				} // end of the exception-capturing block
				return;
			}
		}
		// A = A+a
		void addms(const _T a) {
			if (type == 'S') {
				v[0] = v[0] + a;
				return;
			}
			else {
				{ // capture exceptions thrown inside the OpenMP region
				std::atomic<bool> omp_caught(false);
				std::exception_ptr omp_eptr;
#ifdef _OPENMP
#ifndef VCP_MATS_NOMP
				#pragma omp parallel for
#endif
#endif
				for (vcp::index_t i = 0; i < n; i++) {
					try {
					v[i] = v[i] + a;
					}
					catch (...) {
						bool omp_expected = false;
						if (omp_caught.compare_exchange_strong(omp_expected, true)) omp_eptr = std::current_exception();
					}
				}
				if (omp_caught.load()) std::rethrow_exception(omp_eptr);
				} // end of the exception-capturing block
				return;
			}
		}
		// A = +A
		void plusm() {
			return;
		}

		// A = A-B
		void subsmmA(const mats< _T >& B) {
			if (row != B.row || column != B.column) {
				vcp::throw_error<vcp::dimension_error>("subsmmA: dimension mismatch");
			}
			if (type == 'S') {
				v[0] = v[0] - B.v[0];
				return;
			}
			else {
				{ // capture exceptions thrown inside the OpenMP region
				std::atomic<bool> omp_caught(false);
				std::exception_ptr omp_eptr;
#ifdef _OPENMP
#ifndef VCP_MATS_NOMP
				#pragma omp parallel for
#endif
#endif
				for (vcp::index_t i = 0; i < n; i++) {
					try {
					v[i] = v[i] - B.v[i];
					}
					catch (...) {
						bool omp_expected = false;
						if (omp_caught.compare_exchange_strong(omp_expected, true)) omp_eptr = std::current_exception();
					}
				}
				if (omp_caught.load()) std::rethrow_exception(omp_eptr);
				} // end of the exception-capturing block
				return;
			}
		}
		// A = B-A
		void subsmmB(const mats< _T >& B) {
			if (row != B.row || column != B.column) {
				vcp::throw_error<vcp::dimension_error>("subsmmB: dimension mismatch");
			}
			if (type == 'S') {
				v[0] = B.v[0] - v[0];
				return;
			}
			else {
				{ // capture exceptions thrown inside the OpenMP region
				std::atomic<bool> omp_caught(false);
				std::exception_ptr omp_eptr;
#ifdef _OPENMP
#ifndef VCP_MATS_NOMP
				#pragma omp parallel for
#endif
#endif
				for (vcp::index_t i = 0; i < n; i++) {
					try {
					v[i] = B.v[i] - v[i];
					}
					catch (...) {
						bool omp_expected = false;
						if (omp_caught.compare_exchange_strong(omp_expected, true)) omp_eptr = std::current_exception();
					}
				}
				if (omp_caught.load()) std::rethrow_exception(omp_eptr);
				} // end of the exception-capturing block
				return;
			}
		}
		// A = a-A
		void subssm(const _T a) {
			if (type == 'S') {
				v[0] = a - v[0];
				return;
			}
			else {
				{ // capture exceptions thrown inside the OpenMP region
				std::atomic<bool> omp_caught(false);
				std::exception_ptr omp_eptr;
#ifdef _OPENMP
#ifndef VCP_MATS_NOMP
				#pragma omp parallel for
#endif
#endif
				for (vcp::index_t i = 0; i < n; i++) {
					try {
					v[i] = a - v[i];
					}
					catch (...) {
						bool omp_expected = false;
						if (omp_caught.compare_exchange_strong(omp_expected, true)) omp_eptr = std::current_exception();
					}
				}
				if (omp_caught.load()) std::rethrow_exception(omp_eptr);
				} // end of the exception-capturing block
				return;
			}
		}
		// A = A-a
		void subsms(const _T a) {
			if (type == 'S') {
				v[0] = v[0] - a;
				return;
			}
			else {
				{ // capture exceptions thrown inside the OpenMP region
				std::atomic<bool> omp_caught(false);
				std::exception_ptr omp_eptr;
#ifdef _OPENMP
#ifndef VCP_MATS_NOMP
				#pragma omp parallel for
#endif
#endif
				for (vcp::index_t i = 0; i < n; i++) {
					try {
					v[i] = v[i] - a;
					}
					catch (...) {
						bool omp_expected = false;
						if (omp_caught.compare_exchange_strong(omp_expected, true)) omp_eptr = std::current_exception();
					}
				}
				if (omp_caught.load()) std::rethrow_exception(omp_eptr);
				} // end of the exception-capturing block
				return;
			}
		}
		// A = -A
		void minusm() {
			if (type == 'S') {
				v[0] = -v[0];
				return;
			}
			else {
				{ // capture exceptions thrown inside the OpenMP region
				std::atomic<bool> omp_caught(false);
				std::exception_ptr omp_eptr;
#ifdef _OPENMP
#ifndef VCP_MATS_NOMP
				#pragma omp parallel for
#endif
#endif
				for (vcp::index_t i = 0; i < n; i++) {
					try {
					v[i] = -v[i];
					}
					catch (...) {
						bool omp_expected = false;
						if (omp_caught.compare_exchange_strong(omp_expected, true)) omp_eptr = std::current_exception();
					}
				}
				if (omp_caught.load()) std::rethrow_exception(omp_eptr);
				} // end of the exception-capturing block
				return;
			}
		}

		// C = A*B
		virtual void mulmm(const mats< _T >& B, mats< _T >& c)const {
			if (type == 'S' && (B.type == 'C' || B.type == 'R' || B.type == 'M')) {
				c = B;
				for (vcp::index_t i = 0; i < B.n; i++) {
					c.v[i] *= v[0];
				}
				return;
			}
			else if ((type == 'C' || type == 'R' || type == 'M') && B.type == 'S') {
				c = *this;
				for (vcp::index_t i = 0; i < n; i++) {
					c.v[i] *= B.v[0];
				}
				return;
			}
			c.row = row;
			c.column = B.column;
			c.n = c.row * c.column;
			c.v.resize(c.n);
			if (type == 'S' && B.type == 'S') {
				c.type = 'S';
				c.v[0] = v[0] * B.v[0];
				return;
			}
			else if (type == 'R' && B.type == 'C' && column == B.row) {
				c.type = 'S';
				c.v[0] = v[0] * B.v[0];
				for (vcp::index_t i = 1; i < n; i++) {
					c.v[0] = v[i] * B.v[i] + c.v[0];
				}
				return;
			}
			else if (type == 'C' && B.type == 'R') {
				c.type = 'M';
				vcp::index_t k = 0;
				for (vcp::index_t j = 0; j < B.n; j++) {
					for (vcp::index_t i = 0; i < n; i++) {
						c.v[k] = v[i] * B.v[j];
						k++;
					}
				}
				return;
			}
			else if (type == 'M' && B.type == 'C' && column == B.row) {
				c.type = 'C';
				for (int i = 0; i < row; i++) {
					c.v[i] = v[i] * B.v[0];
					for (int j = 1; j < column; j++) {
						c.v[i] += v[i + row*j] * B.v[j];
					}
				}
				return;
			}
			else if (type == 'R' && B.type == 'M' && column == B.row) {
				c.type = 'R';
				for (int i = 0; i < B.column; i++) {
					c.v[i] = v[0] * B.v[B.row*i];
					for (int j = 1; j < B.row; j++) {
						c.v[i] += v[j] * B.v[j + B.row*i];
					}
				}
				return;
			}
			else if (type == 'M' && B.type == 'M' && column == B.row) {
				c.type = 'M';

				for (vcp::index_t i = 0; i < c.n; i++) {
					c.v[i] = _T(0);
				}
				{ // capture exceptions thrown inside the OpenMP region
				std::atomic<bool> omp_caught(false);
				std::exception_ptr omp_eptr;
#ifdef _OPENMP
#ifndef VCP_MATS_NOMP
				#pragma omp parallel for
#endif
#endif
				for (int k = 0; k < B.column; k++) {
					try {
					for (int j = 0; j < B.row; j++) {
						for (int i = 0; i < row; i++) {
							c.v[i + c.row*k] += v[i + row*j] * B.v[j + B.row*k];
						}
					}
					}
					catch (...) {
						bool omp_expected = false;
						if (omp_caught.compare_exchange_strong(omp_expected, true)) omp_eptr = std::current_exception();
					}
				}
				if (omp_caught.load()) std::rethrow_exception(omp_eptr);
				} // end of the exception-capturing block
				return;
			}
			else {
				vcp::throw_error<vcp::dimension_error>(
					"mulmm: unsupported matrix product: type ",
					this->type, " * ", B.type, ", size (", this->row, ", ", this->column,
					") * (", B.row, ", ", B.column, ")");
			}
		}
		// C = transpose(A)*A : multiplication left side transpose
		virtual void mulltmm(mats< _T >& c)const {
			c.zeros(static_cast<int>(column));
			if (this->type == 'S') {
				using std::pow;
				c.type = 'S';
				c.v[0] = pow(this->v[0],2);
				return;
			}
			else if (this->type == 'C') {
				using std::pow;
				c.type = 'S';
				c.v[0] = _T(0);
				for (vcp::index_t i = 0; i < this->n; i++) {
					c.v[0] += pow(this->v[i], 2);
				}
			}
			else if (this->type == 'R') {
				c.type = 'M';
				for (int i = 0; i < this->column; i++) {
					for (int j = i; j < this->column; j++) {
						c.v[i + this->column*j] = this->v[i] * this->v[j];
					}
				}
				for (int i = 0; i < this->column; i++) {
					for (int j = i+1; j < this->column; j++) {
						c.v[j + this->column*i] = c.v[i + this->column*j];
					}
				}
			}
			else if (this->type == 'M') {
				c.type = 'M';
				for (int i = 0; i < this->column; i++) {
					for (int j = i; j < this->column; j++) {
						for (int k = 0; k < this->row; k++) {
							c.v[i + this->column*j] += this->v[k + this->row*i] * this->v[k + this->row*j];
						}
					}
				}
				for (int i = 0; i < this->column; i++) {
					for (int j = i+1; j < this->column; j++) {
						c.v[j + this->column*i] = c.v[i + this->column*j];
					}
				}
			}
			else {
				vcp::throw_error<vcp::state_error>("mulltmm: unsupported matrix type: ", this->type);
			}
		}
		// A = a*A
		void mulsm(const _T a) {
			if (type == 'S') {
				v[0] = a * v[0];
				return;
			}
			else {
				{ // capture exceptions thrown inside the OpenMP region
				std::atomic<bool> omp_caught(false);
				std::exception_ptr omp_eptr;
#ifdef _OPENMP
#ifndef VCP_MATS_NOMP
				#pragma omp parallel for
#endif
#endif
				for (vcp::index_t i = 0; i < n; i++) {
					try {
					v[i] = a * v[i];
					}
					catch (...) {
						bool omp_expected = false;
						if (omp_caught.compare_exchange_strong(omp_expected, true)) omp_eptr = std::current_exception();
					}
				}
				if (omp_caught.load()) std::rethrow_exception(omp_eptr);
				} // end of the exception-capturing block
				return;
			}
		}
		// A = A*a
		void mulms(const _T a) {
			if (type == 'S') {
				v[0] = v[0] * a;
				return;
			}
			else {
				{ // capture exceptions thrown inside the OpenMP region
				std::atomic<bool> omp_caught(false);
				std::exception_ptr omp_eptr;
#ifdef _OPENMP
#ifndef VCP_MATS_NOMP
				#pragma omp parallel for
#endif
#endif
				for (vcp::index_t i = 0; i < n; i++) {
					try {
					v[i] = v[i] * a;
					}
					catch (...) {
						bool omp_expected = false;
						if (omp_caught.compare_exchange_strong(omp_expected, true)) omp_eptr = std::current_exception();
					}
				}
				if (omp_caught.load()) std::rethrow_exception(omp_eptr);
				} // end of the exception-capturing block
				return;
			}
		}

		// A = a/A
		void divsm(const _T a) {
			if (type == 'S') {
				v[0] = a / v[0];
				return;
			}
			else {
				{ // capture exceptions thrown inside the OpenMP region
				std::atomic<bool> omp_caught(false);
				std::exception_ptr omp_eptr;
#ifdef _OPENMP
#ifndef VCP_MATS_NOMP
				#pragma omp parallel for
#endif
#endif
				for (vcp::index_t i = 0; i < n; i++) {
					try {
					v[i] = a / v[i];
					}
					catch (...) {
						bool omp_expected = false;
						if (omp_caught.compare_exchange_strong(omp_expected, true)) omp_eptr = std::current_exception();
					}
				}
				if (omp_caught.load()) std::rethrow_exception(omp_eptr);
				} // end of the exception-capturing block
				return;
			}
		}
		// A = A/a
		void divms(const _T a) {
			if (type == 'S') {
				v[0] = v[0] / a;
				return;
			}
			else {
				{ // capture exceptions thrown inside the OpenMP region
				std::atomic<bool> omp_caught(false);
				std::exception_ptr omp_eptr;
#ifdef _OPENMP
#ifndef VCP_MATS_NOMP
				#pragma omp parallel for
#endif
#endif
				for (vcp::index_t i = 0; i < n; i++) {
					try {
					v[i] = v[i] / a;
					}
					catch (...) {
						bool omp_expected = false;
						if (omp_caught.compare_exchange_strong(omp_expected, true)) omp_eptr = std::current_exception();
					}
				}
				if (omp_caught.load()) std::rethrow_exception(omp_eptr);
				} // end of the exception-capturing block
				return;
			}
		}

		// C = A > B
		void gt(const mats< _T >& B, mbool& C) const {
			if (this->row != B.row || this->column != B.column) {
				vcp::throw_error<vcp::dimension_error>("gt: dimension mismatch");
			}
			C.allfalse(static_cast<int>(this->row), static_cast<int>(this->column));
			for (vcp::index_t i = 0; i < this->n; i++) {
				C.v[i] = this->v[i] > B.v[i];
			}
		}
		// C = A >= B
		void ge(const mats< _T >& B, mbool& C) const {
			if (this->row != B.row || this->column != B.column) {
				vcp::throw_error<vcp::dimension_error>("ge: dimension mismatch");
			}
			C.allfalse(static_cast<int>(this->row), static_cast<int>(this->column));
			for (vcp::index_t i = 0; i < this->n; i++) {
				C.v[i] = this->v[i] >= B.v[i];
			}
		}
		// C = A < B
		void lt(const mats< _T >& B, mbool& C) const {
			if (this->row != B.row || this->column != B.column) {
				vcp::throw_error<vcp::dimension_error>("lt: dimension mismatch");
			}
			C.allfalse(static_cast<int>(this->row), static_cast<int>(this->column));
			for (vcp::index_t i = 0; i < this->n; i++) {
				C.v[i] = this->v[i] < B.v[i];
			}
		}
		// C = A <= B
		void le(const mats< _T >& B, mbool& C) const {
			if (this->row != B.row || this->column != B.column) {
				vcp::throw_error<vcp::dimension_error>("le: dimension mismatch");
			}
			C.allfalse(static_cast<int>(this->row), static_cast<int>(this->column));
			for (vcp::index_t i = 0; i < this->n; i++) {
				C.v[i] = this->v[i] <= B.v[i];
			}
		}
		// C = A == B
		void eq(const mats< _T >& B, mbool& C) const {
			if (this->row != B.row || this->column != B.column) {
				vcp::throw_error<vcp::dimension_error>("eq: dimension mismatch");
			}
			C.allfalse(static_cast<int>(this->row), static_cast<int>(this->column));
			for (vcp::index_t i = 0; i < this->n; i++) {
				C.v[i] = this->v[i] == B.v[i];
			}
		}
		// C = A != B
		void neq(const mats< _T >& B, mbool& C) const {
			if (this->row != B.row || this->column != B.column) {
				vcp::throw_error<vcp::dimension_error>("neq: dimension mismatch");
			}
			C.allfalse(static_cast<int>(this->row), static_cast<int>(this->column));
			for (vcp::index_t i = 0; i < this->n; i++) {
				C.v[i] = this->v[i] != B.v[i];
			}
		}

		// A = pow(A,B)
		void powmmA(const mats< _T >& B) {
			if (row != B.row || column != B.column) {
				vcp::throw_error<vcp::dimension_error>("powmmA: dimension mismatch");
			}
			if (type == 'S') {
				using std::pow;
				v[0] = pow(v[0], B.v[0]);
				return;
			}
			else {
				using std::pow;
				{ // capture exceptions thrown inside the OpenMP region
				std::atomic<bool> omp_caught(false);
				std::exception_ptr omp_eptr;
#ifdef _OPENMP
#ifndef VCP_MATS_NOMP
				#pragma omp parallel for
#endif
#endif
				for (vcp::index_t i = 0; i < n; i++) {
					try {
					v[i] = pow(v[i], B.v[i]);
					}
					catch (...) {
						bool omp_expected = false;
						if (omp_caught.compare_exchange_strong(omp_expected, true)) omp_eptr = std::current_exception();
					}
				}
				if (omp_caught.load()) std::rethrow_exception(omp_eptr);
				} // end of the exception-capturing block
				return;
			}
		}
		// A = pow(B,A)
		void powmmB(const mats< _T >& B) {
			if (row != B.row || column != B.column) {
				vcp::throw_error<vcp::dimension_error>("powmmB: dimension mismatch");
			}
			if (type == 'S') {
				using std::pow;
				v[0] = pow(B.v[0], v[0]);
				return;
			}
			else {
				using std::pow;
				{ // capture exceptions thrown inside the OpenMP region
				std::atomic<bool> omp_caught(false);
				std::exception_ptr omp_eptr;
#ifdef _OPENMP
#ifndef VCP_MATS_NOMP
				#pragma omp parallel for
#endif
#endif
				for (vcp::index_t i = 0; i < n; i++) {
					try {
					v[i] = pow(B.v[i], v[i]);
					}
					catch (...) {
						bool omp_expected = false;
						if (omp_caught.compare_exchange_strong(omp_expected, true)) omp_eptr = std::current_exception();
					}
				}
				if (omp_caught.load()) std::rethrow_exception(omp_eptr);
				} // end of the exception-capturing block
				return;
			}
		}
		// A = pow(A,a)
		void powms(const _T a) {
			if (type == 'S') {
				using std::pow;
				v[0] = pow(v[0], a);
				return;
			}
			else {
				{ // capture exceptions thrown inside the OpenMP region
				std::atomic<bool> omp_caught(false);
				std::exception_ptr omp_eptr;
#ifdef _OPENMP
#ifndef VCP_MATS_NOMP
				#pragma omp parallel for
#endif
#endif
				for (vcp::index_t i = 0; i < n; i++) {
					try {
					using std::pow;
					v[i] = pow(v[i], a);
					}
					catch (...) {
						bool omp_expected = false;
						if (omp_caught.compare_exchange_strong(omp_expected, true)) omp_eptr = std::current_exception();
					}
				}
				if (omp_caught.load()) std::rethrow_exception(omp_eptr);
				} // end of the exception-capturing block
				return;
			}
		}
		// A = pow(A,a) with an int exponent: the exponent stays int so
		// that the scalar type's pow(x, int) is used -- kv::interval / dd /
		// mpfr / affine / complex all provide an exact repeated-multiplication
		// pow(x, int), whereas _T(a) would select pow(x, _T) = exp(a log x)
		// (wider for intervals, throws on negative entries).  For double,
		// std::pow(double, int) promotes to std::pow(double, double), so the
		// result is bit-identical to powms(_T(a)).
		void powmi(const int a) {
			if (type == 'S') {
				using std::pow;
				v[0] = pow(v[0], a);
				return;
			}
			else {
				{ // capture exceptions thrown inside the OpenMP region
				std::atomic<bool> omp_caught(false);
				std::exception_ptr omp_eptr;
#ifdef _OPENMP
#ifndef VCP_MATS_NOMP
				#pragma omp parallel for
#endif
#endif
				for (vcp::index_t i = 0; i < n; i++) {
					try {
					using std::pow;
					v[i] = pow(v[i], a);
					}
					catch (...) {
						bool omp_expected = false;
						if (omp_caught.compare_exchange_strong(omp_expected, true)) omp_eptr = std::current_exception();
					}
				}
				if (omp_caught.load()) std::rethrow_exception(omp_eptr);
				} // end of the exception-capturing block
				return;
			}
		}
		// A = pow(a,A)
		void powsm(const _T a) {
			if (type == 'S') {
				using std::pow;
				v[0] = pow(a, v[0]);
				return;
			}
			else {
				{ // capture exceptions thrown inside the OpenMP region
				std::atomic<bool> omp_caught(false);
				std::exception_ptr omp_eptr;
#ifdef _OPENMP
#ifndef VCP_MATS_NOMP
				#pragma omp parallel for
#endif
#endif
				for (vcp::index_t i = 0; i < n; i++) {
					try {
					using std::pow;
					v[i] = pow(a, v[i]);
					}
					catch (...) {
						bool omp_expected = false;
						if (omp_caught.compare_exchange_strong(omp_expected, true)) omp_eptr = std::current_exception();
					}
				}
				if (omp_caught.load()) std::rethrow_exception(omp_eptr);
				} // end of the exception-capturing block
				return;
			}
		}

		// A = abs(A)
		void abs() {
			using std::abs;
			{ // capture exceptions thrown inside the OpenMP region
			std::atomic<bool> omp_caught(false);
			std::exception_ptr omp_eptr;
#ifdef _OPENMP
#ifndef VCP_MATS_NOMP
			#pragma omp parallel for
#endif
#endif
			for (vcp::index_t i = 0; i < n; i++) {
				try {
				v[i] = abs(v[i]);
				}
				catch (...) {
					bool omp_expected = false;
					if (omp_caught.compare_exchange_strong(omp_expected, true)) omp_eptr = std::current_exception();
				}
			}
			if (omp_caught.load()) std::rethrow_exception(omp_eptr);
			} // end of the exception-capturing block
		}
		// A = sqrt(A)
		void sqrt() {
			using std::sqrt;
			{ // capture exceptions thrown inside the OpenMP region
			std::atomic<bool> omp_caught(false);
			std::exception_ptr omp_eptr;
#ifdef _OPENMP
#ifndef VCP_MATS_NOMP
			#pragma omp parallel for
#endif
#endif
			for (vcp::index_t i = 0; i < n; i++) {
				try {
				v[i] = sqrt(v[i]);
				}
				catch (...) {
					bool omp_expected = false;
					if (omp_caught.compare_exchange_strong(omp_expected, true)) omp_eptr = std::current_exception();
				}
			}
			if (omp_caught.load()) std::rethrow_exception(omp_eptr);
			} // end of the exception-capturing block
		}
		// A = sin(A)
		void sin() {
			using std::sin;
			{ // capture exceptions thrown inside the OpenMP region
			std::atomic<bool> omp_caught(false);
			std::exception_ptr omp_eptr;
#ifdef _OPENMP
#ifndef VCP_MATS_NOMP
			#pragma omp parallel for
#endif
#endif
			for (vcp::index_t i = 0; i < n; i++) {
				try {
				v[i] = sin(v[i]);
				}
				catch (...) {
					bool omp_expected = false;
					if (omp_caught.compare_exchange_strong(omp_expected, true)) omp_eptr = std::current_exception();
				}
			}
			if (omp_caught.load()) std::rethrow_exception(omp_eptr);
			} // end of the exception-capturing block
		}
		// A = cos(A)
		void cos() {
			using std::cos;
			{ // capture exceptions thrown inside the OpenMP region
			std::atomic<bool> omp_caught(false);
			std::exception_ptr omp_eptr;
#ifdef _OPENMP
#ifndef VCP_MATS_NOMP
			#pragma omp parallel for
#endif
#endif
			for (vcp::index_t i = 0; i < n; i++) {
				try {
				v[i] = cos(v[i]);
				}
				catch (...) {
					bool omp_expected = false;
					if (omp_caught.compare_exchange_strong(omp_expected, true)) omp_eptr = std::current_exception();
				}
			}
			if (omp_caught.load()) std::rethrow_exception(omp_eptr);
			} // end of the exception-capturing block
		}
		// A = exp(A)
		void exp() {
			using std::exp;
			{ // capture exceptions thrown inside the OpenMP region
			std::atomic<bool> omp_caught(false);
			std::exception_ptr omp_eptr;
#ifdef _OPENMP
#ifndef VCP_MATS_NOMP
			#pragma omp parallel for
#endif
#endif
			for (vcp::index_t i = 0; i < n; i++) {
				try {
				v[i] = exp(v[i]);
				}
				catch (...) {
					bool omp_expected = false;
					if (omp_caught.compare_exchange_strong(omp_expected, true)) omp_eptr = std::current_exception();
				}
			}
			if (omp_caught.load()) std::rethrow_exception(omp_eptr);
			} // end of the exception-capturing block
		}
		// A = log(A)
		void log() {
			using std::log;
			{ // capture exceptions thrown inside the OpenMP region
			std::atomic<bool> omp_caught(false);
			std::exception_ptr omp_eptr;
#ifdef _OPENMP
#ifndef VCP_MATS_NOMP
			#pragma omp parallel for
#endif
#endif
			for (vcp::index_t i = 0; i < n; i++) {
				try {
				v[i] = log(v[i]);
				}
				catch (...) {
					bool omp_expected = false;
					if (omp_caught.compare_exchange_strong(omp_expected, true)) omp_eptr = std::current_exception();
				}
			}
			if (omp_caught.load()) std::rethrow_exception(omp_eptr);
			} // end of the exception-capturing block
		}

		void diag(mats< _T >& B)const {
			if (type == 'S') {
				B = *this;
				return;
			}
			else if (type == 'R' || type == 'C') {
				B.zeros(static_cast<int>(n));
				for (vcp::index_t i = 0; i < n; i++) {
					B.v[i + B.row*i] = v[i];
				}
				return;
			}
			else if (type == 'M') {
				using std::min;
				int nn = static_cast<int>(min(column, row));
				B.zeros(nn, 1);
				for (int i = 0; i < nn; i++) {
					B.v[i] = v[i + row*i];
				}
				return;
			}
			else {
				vcp::throw_error<vcp::state_error>("diag: unsupported matrix type: ", this->type);
			}
		}
		void transpose(mats< _T >& B)const {
			if (type == 'S') {
				B = *this;
				return;
			}
			else if (type == 'R') {
				B = *this;
				B.row = this->column;
				B.column = this->row;
				B.type = 'C';
			}
			else if (type == 'C') {
				B = *this;
				B.row = this->column;
				B.column = this->row;
				B.type = 'R';
			}
			else if (type == 'M') {
				B.zeros(static_cast<int>(column), static_cast<int>(row));
				for (int i = 0; i < row; i++) {
					for (int j = 0; j < column; j++) {
						B.v[j + B.row*i] = v[i + row*j];
					}
				}
			}
			else {
				vcp::throw_error<vcp::state_error>("transpose: unsupported matrix type: ", this->type);
			}
		}

		// matlab C = [A,B]
		void horzcat(const mats< _T >& B, mats< _T >& C)const {
			int An, Am, Bn, Bm;
			An = static_cast<int>(row);
			Am = static_cast<int>(column);
			Bn = static_cast<int>(B.row);
			Bm = static_cast<int>(B.column);

			if (An != Bn) {
				vcp::throw_error<vcp::dimension_error>(
					"horzcat: row size mismatch: ", An, " != ", Bn);
			}
			C.zeros(An, Am);
			for (vcp::index_t i = 0; i < n; i++) {
				C.v[i] = v[i];
			}
			C.resize(An, Am + Bm);
			for (int i = 0; i < An; i++) {
				for (int j = 0; j < Bm; j++) {
					C.v[i + C.row*(j + Am)] = B.v[i + B.row*j];
				}
			}
			return;
		}
		// matlab [A;B]
		void vercat(const mats< _T >& B, mats< _T >& C)const {
			int An, Am, Bn, Bm;
			An = static_cast<int>(row);
			Am = static_cast<int>(column);
			Bn = static_cast<int>(B.row);
			Bm = static_cast<int>(B.column);

			if (Am != Bm) {
				vcp::throw_error<vcp::dimension_error>(
					"vercat: column size mismatch: ", Am, " != ", Bm);
			}
			C.zeros(An, Am);
			for (vcp::index_t i = 0; i < n; i++) {
				C.v[i] = v[i];
			}
			C.resize(An + Bn, Am);
			for (int i = 0; i < Bn; i++) {
				for (int j = 0; j < Am; j++) {
					C.v[(i + An) + C.row*j] = B.v[i + B.row*j];
				}
			}
			return;
		}

		void submat(mats< _T >& B, const std::initializer_list<int>& list1, const std::initializer_list<int>& list2) const {
			std::vector<int> l1 = list1;
			std::vector<int> l2 = list2;

			if (list1.size() > 3 || list2.size() > 3 || list1.size() < 0 || list2.size() < 0) {
				vcp::throw_error<vcp::index_error>(
					"submat: invalid selector size: ", list1.size(), ", ", list2.size());
			}
			if (list1.size() == 0 ) {
				if (list2.size() == 0) {
					B = (*this);
					return;
				}
				else if (list2.size() == 1) {
					if (l2[0] < 0 || l2[0] >= this->column) {
						vcp::throw_error<vcp::index_error>("submat: column index out of range: ", l2[0]);
					}
					B.zeros(static_cast<int>(this->row), 1);
					for (int i = 0; i < this->row; i++) {
						B.v[i] = this->v[i + this->row*l2[0]];
					}
					return;
				}
				else if (list2.size() == 2) {
					if (l2[0] > l2[1] || l2[0] < 0 || l2[1] >= this->column) {
						vcp::throw_error<vcp::index_error>(
							"submat: invalid column range: ", l2[0], ":", l2[1]);
					}
					int l2i = l2[1] - l2[0] + 1;
					B.zeros(static_cast<int>(this->row), l2i);
					int k = 0;
					for (int i = 0; i < this->row; i++) {
						for (int j = l2[0]; j <= l2[1]; j++) {
							B.v[i + B.row*k] = this->v[i + this->row*j];
							k++;
						}
						k = 0;
					}
					return;
				}
				else if (list2.size() == 3) {
					if (l2[0] > l2[2] || l2[0] < 0 || l2[1] < 1 || l2[2] >= this->column) {
						vcp::throw_error<vcp::index_error>(
							"submat: invalid column range: ", l2[0], ":", l2[1], ":", l2[2]);
					}
					int k = 0;
					for (int i = l2[0]; i <= l2[2]; i += l2[1]) {
						k++;
					}

					B.zeros(static_cast<int>(this->row), k);
					k = 0;
					for (int i = 0; i < this->row; i++) {
						for (int j = l2[0]; j <= l2[2]; j += l2[1]) {
							B.v[i + B.row*k] = this->v[i + this->row*j];
							k++;
						}
						k = 0;
					}
					return;
				}
			}
			else if (list1.size() == 1) {
				if (l1[0] < 0 || l1[0] >= this->row) {
					vcp::throw_error<vcp::index_error>("submat: row index out of range: ", l1[0]);
				}
				if (list2.size() == 0) {
					B.zeros(1, static_cast<int>(this->column));
					for (int i = 0; i < this->column; i++) {
						B.v[i] = this->v[l1[0] + this->row*i];
					}
					return;
				}
				else if (list2.size() == 1) {
					if (l2[0] < 0 || l2[0] >= this->column) {
						vcp::throw_error<vcp::index_error>("submat: column index out of range: ", l2[0]);
					}
					B.zeros(1, 1);
					B.v[0] = this->v[l1[0] + this->row*l2[0]];
					return;
				}
				else if (list2.size() == 2) {
					if (l2[0] > l2[1] || l2[0] < 0 || l2[1] >= this->column) {
						vcp::throw_error<vcp::index_error>(
							"submat: invalid column range: ", l2[0], ":", l2[1]);
					}
					int l2i = l2[1] - l2[0] + 1;
					B.zeros(1, l2i);
					int k = 0;
					for (int j = l2[0]; j <= l2[1]; j++) {
						B.v[k] = this->v[l1[0] + this->row*j];
						k++;
					}
					return;
				}
				else if (list2.size() == 3) {
					if (l2[0] > l2[2] || l2[0] < 0 || l2[1] < 1 || l2[2] >= this->column) {
						vcp::throw_error<vcp::index_error>(
							"submat: invalid column range: ", l2[0], ":", l2[1], ":", l2[2]);
					}
					int k = 0;
					for (int i = l2[0]; i <= l2[2]; i += l2[1]) {
						k++;
					}

					B.zeros(1, k);
					k = 0;
					for (int j = l2[0]; j <= l2[2]; j += l2[1]) {
						B.v[k] = this->v[l1[0] + this->row*j];
						k++;
					}
					return;
				}
			}
			else if (list1.size() == 2) {
				if (l1[0] > l1[1] || l1[0] < 0 || l1[1] >= this->row) {
					vcp::throw_error<vcp::index_error>(
						"submat: invalid row range: ", l1[0], ":", l1[1]);
				}
				int l1i = l1[1] - l1[0] + 1;
				if (list2.size() == 0) {
					B.zeros(l1i, static_cast<int>(this->column));
					int k = 0;
					for (int i = l1[0]; i <= l1[1]; i++) {
						for (int j = 0; j < this->column; j++) {
							B.v[k + B.row*j] = this->v[i + this->row*j];	
						}
						k++;
					}
					return;
				}
				else if (list2.size() == 1) {
					if (l2[0] < 0 || l2[0] >= this->column) {
						vcp::throw_error<vcp::index_error>("submat: column index out of range: ", l2[0]);
					}
					B.zeros(l1i, 1);
					int k = 0;
					for (int i = l1[0]; i <= l1[1]; i++) {
						B.v[k] = this->v[i + this->row*l2[0]];
						k++;
					}
					return;
				}
				else if (list2.size() == 2) {
					if (l2[0] > l2[1] || l2[0] < 0 || l2[1] >= this->column) {
						vcp::throw_error<vcp::index_error>(
							"submat: invalid column range: ", l2[0], ":", l2[1]);
					}
					int l2i = l2[1] - l2[0] + 1;
					B.zeros(l1i, l2i);
					int ki = 0;
					int kj = 0;
					for (int i = l1[0]; i <= l1[1]; i++) {
						for (int j = l2[0]; j <= l2[1]; j++) {
							B.v[ki + B.row*kj] = this->v[i + this->row*j];
							kj++;
						}
						kj = 0;
						ki++;
					}
					return;
				}
				else if (list2.size() == 3) {
					if (l2[0] > l2[2] || l2[0] < 0 || l2[1] < 1 || l2[2] >= this->column) {
						vcp::throw_error<vcp::index_error>(
							"submat: invalid column range: ", l2[0], ":", l2[1], ":", l2[2]);
					}
					int ki = 0;
					for (int i = l2[0]; i <= l2[2]; i += l2[1]) {
						ki++;
					}

					B.zeros(l1i, ki);
					ki = 0;
					int kj = 0;
					for (int i = l1[0]; i <= l1[1]; i++) {
						for (int j = l2[0]; j <= l2[2]; j += l2[1]) {
							B.v[ki + B.row*kj] = this->v[i + this->row*j];
							kj++;
						}
						kj = 0;
						ki++;
					}
					return;
				}
			}
			else if (list1.size() == 3) {
				if (l1[0] > l1[2] || l1[0] < 0 || l1[1] < 1 || l1[2] >= this->row) {
					vcp::throw_error<vcp::index_error>(
						"submat: invalid row range: ", l1[0], ":", l1[1], ":", l1[2]);
				}
				int l1i = 0;
				for (int i = l1[0]; i <= l1[2]; i += l1[1]) {
					l1i++;
				}
				if (list2.size() == 0) {
					B.zeros(l1i, static_cast<int>(this->column));
					int k = 0;
					for (int i = l1[0]; i <= l1[2]; i += l1[1]) {
						for (int j = 0; j < this->column; j++) {
							B.v[k + B.row*j] = this->v[i + this->row*j];
						}
						k++;
					}
					return;
				}
				else if (list2.size() == 1) {
					if (l2[0] < 0 || l2[0] >= this->column) {
						vcp::throw_error<vcp::index_error>("submat: column index out of range: ", l2[0]);
					}
					B.zeros(l1i, 1);
					int k = 0;
					for (int i = l1[0]; i <= l1[2]; i += l1[1]) {
						B.v[k] = this->v[i + this->row*l2[0]];
						k++;
					}
					return;
				}
				else if (list2.size() == 2) {
					if (l2[0] > l2[1] || l2[0] < 0 || l2[1] >= this->column) {
						vcp::throw_error<vcp::index_error>(
							"submat: invalid column range: ", l2[0], ":", l2[1]);
					}
					int l2i = l2[1] - l2[0] + 1;
					B.zeros(l1i, l2i);
					int ki = 0;
					int kj = 0;
					for (int i = l1[0]; i <= l1[2]; i += l1[1]) {
						for (int j = l2[0]; j <= l2[1]; j++) {
							B.v[ki + B.row*kj] = this->v[i + this->row*j];
							kj++;
						}
						kj = 0;
						ki++;
					}
					return;
				}
				else if (list2.size() == 3) {
					if (l2[0] > l2[2] || l2[0] < 0 || l2[1] < 1 || l2[2] >= this->column) {
						vcp::throw_error<vcp::index_error>(
							"submat: invalid column range: ", l2[0], ":", l2[1], ":", l2[2]);
					}
					int ki = 0;
					for (int i = l2[0]; i <= l2[2]; i += l2[1]) {
						ki++;
					}

					B.zeros(l1i, ki);
					ki = 0;
					int kj = 0;
					for (int i = l1[0]; i <= l1[2]; i += l1[1]) {
						for (int j = l2[0]; j <= l2[2]; j += l2[1]) {
							B.v[ki + B.row*kj] = this->v[i + this->row*j];
							kj++;
						}
						kj = 0;
						ki++;
					}
					return;
				}
			}
		}

		void sum(mats< _T >& B)const {
			if (type == 'S') {
				B.zeros(1);
				B.v[0] = v[0];
				return;
			}
			else if (type == 'C' || type == 'R') {
				B.zeros(1);
				B.v[0] = v[0];
				for (vcp::index_t i = 1; i < n; i++) {
					B.v[0] += v[i];
				}
				return;
			}
			else if (type == 'M') {
				B.zeros(1, static_cast<int>(column));
				for (int i = 0; i < column; i++) {
					vcp::index_t ii = row*i;
					B.v[i] = v[ii];
					for (int j = 1; j < row; j++) {
						B.v[i] = B.v[i] + v[j + ii];
					}
				}
				return;
			}
			else {
				vcp::throw_error<vcp::state_error>("sum: unsupported matrix type: ", this->type);
			}
		}
		void max(mats< _T >& B)const {
			if (type == 'S') {
				B.zeros(1);
				B.v[0] = v[0];
				return;
			}
			else if (type == 'C' || type == 'R') {
				B.zeros(1);
				B.v[0] = v[0];
				using std::max;
				for (vcp::index_t i = 1; i < n; i++) {
					B.v[0] = max(v[i], B.v[0]);
				}
				return;
			}
			else if (type == 'M') {
				B.zeros(1, static_cast<int>(column));
				using std::max;
				for (int i = 0; i < column; i++) {
					vcp::index_t ii = row*i;
					B.v[i] = v[ii];
					for (int j = 1; j < row; j++) {
						B.v[i] = max(B.v[i], v[j + ii]);
					}
				}
				return;
			}
			else {
				vcp::throw_error<vcp::state_error>("max: unsupported matrix type: ", this->type);
			}
		}
		void min(mats< _T >& B)const {
			if (type == 'S') {
				B.zeros(1);
				B.v[0] = v[0];
				return;
			}
			else if (type == 'C' || type == 'R') {
				B.zeros(1);
				B.v[0] = v[0];
				using std::min;
				for (vcp::index_t i = 1; i < n; i++) {
					B.v[0] = min(v[i], B.v[0]);
				}
				return;
			}
			else if (type == 'M') {
				B.zeros(1, static_cast<int>(column));
				using std::min;
				for (int i = 0; i < column; i++) {
					vcp::index_t ii = row*i;
					B.v[i] = v[ii];
					for (int j = 1; j < row; j++) {
						B.v[i] = min(B.v[i], v[j + ii]);
					}
				}
				return;
			}
			else {
				vcp::throw_error<vcp::state_error>("min: unsupported matrix type: ", this->type);
			}
		}
		void normone(mats< _T >& B)const {
			if (type == 'S') {
				B.zeros(1);
				using std::abs;
				B.v[0] = abs(v[0]);
				return;
			}
			else if (type == 'C' || type == 'R') {
				B.zeros(1);
				using std::max;
				using std::abs;
				B.v[0] = abs(v[0]);
				for (vcp::index_t i = 1; i < n; i++) {
					B.v[0] += abs(v[i]);
				}
				return;
			}
			else if (type == 'M') {
				B.zeros(1, static_cast<int>(column));
				using std::max;
				using std::abs;
				for (int i = 0; i < column; i++) {
					vcp::index_t ii = row*i;
					B.v[i] = abs(v[ii]);
					for (int j = 1; j < row; j++) {
						B.v[i] += abs(v[j + ii]);
					}
				}
				mats< _T > C;
				C.ones(1, 1);
				C.v[0] = B.v[0];
				for (vcp::index_t i = 1; i < B.n; i++) {
					C.v[0] = max(B.v[i], C.v[0]);
				}
				B = C;
				return;
			}
			else {
				vcp::throw_error<vcp::state_error>("normone: unsupported matrix type: ", this->type);
			}
		}
		void normtwo(){
			if (type == 'S') {
				using std::abs;
				v[0] = abs(v[0]);
				return;
			}
			else if (type == 'C' || type == 'R') {
				_T B;
				using std::sqrt;
				using std::pow;
				B = pow(v[0],2);
				for (vcp::index_t i = 1; i < n; i++) {
					B += pow(v[i],2);
				}
				B = sqrt(B);
				this->zeros(1);
				this->v[0] = B;
				return;
			}
			else if (type == 'M') {
				using std::sqrt;
				using std::max;
				mats< _T > A;
				this->mulltmm(A); // A = A^T*A
				(*this) = A;
				A.clear();
				this->eigsym();
				
				_T B = this->v[0];
				for (int i = 1; i < this->row; i++) {
					B = max(B, this->v[i + row*i]);
				}
				B = sqrt(B);
				this->zeros(1);
				this->v[0] = B;
				return;
			}
			else {
				vcp::throw_error<vcp::state_error>("normtwo: unsupported matrix type: ", this->type);
			}
		}
		void norminf(mats< _T >& B)const {
			if (type == 'S') {
				B.zeros(1);
				using std::abs;
				B.v[0] = abs(v[0]);
				return;
			}
			else if (type == 'C' || type == 'R') {
				B.zeros(1);
				using std::max;
				using std::abs;
				B.v[0] = abs(v[0]);
				for (vcp::index_t i = 1; i < n; i++) {
					B.v[0] = max(abs(v[i]), B.v[0]);
				}
				return;
			}
			else if (type == 'M') {
				B.zeros(static_cast<int>(row), 1);
				using std::max;
				using std::abs;
				for (int i = 0; i < row; i++) {
					B.v[i] = abs(v[i]);
					for (int j = 1; j < column; j++) {
						B.v[i] += abs(v[i + row*j]);
					}
				}
				mats< _T > C;
				C.ones(1, 1);
				C.v[0] = B.v[0];
				for (vcp::index_t i = 1; i < B.n; i++) {
					C.v[0] = max(B.v[i], C.v[0]);
				}
				B = C;
				return;
			}
			else {
				vcp::throw_error<vcp::state_error>("norminf: unsupported matrix type: ", this->type);
			}
		}
		int length()const {
			using std::max;
			return static_cast<int>(max(column, row));
		}

		void tril() {
			_T T0 = _T(0);
			if (row <= column) {
				for (int i = 0; i < row; i++) {
					for (int j = i + 1; j < column; j++) {
						v[i + row*j] = T0;
					}
				}
			}
			else {
				for (int i = 0; i < column; i++) {
					for (int j = i + 1; j < column; j++) {
						v[i + row*j] = T0;
					}
				}


			}
		}
		void triu() {
			_T T0 = _T(0);
			if (row <= column) {
				for (int i = 1; i < row; i++) {
					for (int j = 0; j < i; j++) {
						v[i + row*j] = T0;
					}
				}
			}
			else {
				for (int i = 1; i < column; i++) {
					for (int j = 0; j < i; j++) {
						v[i + row*j] = T0;
					}
				}
				for (int i = static_cast<int>(column); i < row; i++) {
					for (int j = 0; j < column; j++) {
						v[i + row*j] = T0;
					}
				}

			}
		}
		virtual void LUtoLandU(mats< _T >& L, mats< int >& ipiv) {
			if (column != row) {
				vcp::throw_error<vcp::dimension_error>(
					"LUtoLandU: matrix must be square: ", row, " != ", column);
			}
			L = *this;
			for (int i = 0; i < row; i++) {
				for (int j = 0; j < row; j++) {
					L.v[i + row*j] = v[ipiv.v[i] + row*j];
				}
			}
			for (int i = 0; i < row; i++) {
				for (int j = 0; j < row; j++) {
					v[i + row*j] = L.v[i + row*j];
				}
			}
			L.tril();
			_T T1 = _T(1);
			for (int i = 0; i < row; i++) {
				L.v[i + row*i] = T1;
			}
			this->triu();
		}
		void ludecomposition(mats< int >& ipiv) {
			if (column != row) {
				vcp::throw_error<vcp::dimension_error>(
					"ludecomposition: matrix must be square: ", row, " != ", column);
			}
			int nn = static_cast<int>(row);
			ipiv.zeros(nn, 1);
			for (int i = 0; i < nn; i++) {
				ipiv.v[i] = i;
			}

			_T amax, dd;
			int j, imax;
			using std::abs;
			for (int k = 0; k < nn - 1; k++) {
				amax = abs(v[ipiv.v[k] + row*k]);
				imax = k;
				for (int i = k + 1; i < nn; i++) {
					if (amax < abs(v[ipiv.v[i] + row*k])) {
						amax = abs(v[ipiv.v[i] + row*k]);
						imax = i;
					}
				}
				if (imax != k) {
					j = ipiv.v[k];
					ipiv.v[k] = ipiv.v[imax];
					ipiv.v[imax] = j;
				}
				for (int i = k + 1; i < nn; i++) {
					dd = v[ipiv.v[i] + row*k] / v[ipiv.v[k] + row*k];
					for (j = k + 1; j < nn; j++) {
						v[ipiv.v[i] + row*j] = v[ipiv.v[i] + row*j] - dd * v[ipiv.v[k] + row*j];
					}
					v[ipiv.v[i] + row*k] = dd;
				}
			}
		}
		void luonedsolve(mats< _T >& b, mats< _T >& x, mats< int >& ipiv) const {
			if (row != column || b.column != 1 || b.row != row) {
				vcp::throw_error<vcp::dimension_error>(
					"luonedsolve: invalid dimensions: A=(", row, ", ", column,
					"), b=(", b.row, ", ", b.column, ")");
			}
			x.zeros(static_cast<int>(row), 1);
			for (int j = 0; j < row - 1; j++) {
				for (int i = j + 1; i < row; i++) {
					b.v[ipiv.v[i]] = b.v[ipiv.v[i]] - v[ipiv.v[i] + row*j] * b.v[ipiv.v[j]];
				}
			}
			_T dd;
			x.v[row - 1] = b.v[ipiv.v[row - 1]] / v[ipiv.v[row - 1] + row*(row - 1)];
			for (int i = static_cast<int>(row - 2); i >= 0; i--) {
				dd = b.v[ipiv.v[i]];
				for (int j = i + 1; j < row; j++) {
					dd = dd - v[ipiv.v[i] + row*j] * x.v[j];
				}
				x.v[i] = dd / v[ipiv.v[i] + row*i];
			}
		}
		void linearsolve(mats< _T >& b, mats< _T >& x) {
			if (row != column || b.row != row) {
				vcp::throw_error<vcp::dimension_error>(
					"linearsolve: invalid dimensions: A=(", row, ", ", column,
					"), b=(", b.row, ", ", b.column, ")");
			}
			mats< int > ipiv;
			this->ludecomposition(ipiv);
			mats< _T > bb, xx;
			x.zeros(static_cast<int>(row), static_cast<int>(b.column));
			bb.zeros(static_cast<int>(row), 1);
			xx.ones(static_cast<int>(row), 1);
			for (int j = 0; j < b.column; j++) {
				for (int i = 0; i < b.row; i++) {
					bb.v[i] = b.v[i + row*j];
				}
				this->luonedsolve(bb, xx, ipiv);
				for (int i = 0; i < b.row; i++) {
					x.v[i + row*j] = xx.v[i];
				}
			}
		}
		virtual void inv() {
			if (row != column) {
				vcp::throw_error<vcp::dimension_error>(
					"inv: matrix must be square: ", row, " != ", column);
			}
			mats< int > ipiv;
			this->ludecomposition(ipiv);
			mats< _T > b;
			b.eye(static_cast<int>(row));
			mats< _T > bb, xx;
			bb.zeros(static_cast<int>(row), 1);
			xx.ones(static_cast<int>(row), 1);
			for (int j = 0; j < b.column; j++) {
				for (int i = 0; i < b.row; i++) {
					bb.v[i] = b.v[i + row*j];
				}
				this->luonedsolve(bb, xx, ipiv);
				for (int i = 0; i < b.row; i++) {
					b.v[i + row*j] = xx.v[i];
				}
			}
			for (int j = 0; j < b.column; j++) {
				for (int i = 0; i < b.row; i++) {
					v[i + row*j] = b.v[i + row*j];
				}
			}
		}
		// Cholesky decomposition (Cholesky factor : upper triangular)
		virtual void Cholesky() {
			if (!this->is_symmetric()) {
				vcp::throw_error<vcp::domain_error>("Cholesky: matrix must be symmetric");
			}
			using std::sqrt;

			for (int i = 0; i < row; i++) {
				v[i + row * i] = v[i + row * i];
				for (int k = 0; k < i; k++)
					v[i + row * i] -= v[k + row * i] * v[k + row * i];
				if (v[i + row * i] < _T(0)) {
					std::cout << "error : negative value in sqrt" << std::endl;
				}
				v[i + row * i] = sqrt(v[i + row * i]);
				for (int j = i + 1; j < row; j++) {
					v[i + row * j] = v[i + row * j];
					for (int k = 0; k < i; k++)
						v[i + row * j] -= v[k + row * i] * v[k + row * j];
					v[i + row * j] /= v[i + row * i];
				}
			}

			for (int i = 0; i < row; i++) {
				for (int j = 0; j < i; j++) {
					v[i + row * j] = _T(0);
				}
			}

		}
		void TriLudecomposition(mats< int >& ipiv) {
			if (column != row) {
				vcp::throw_error<vcp::dimension_error>(
					"TriLudecomposition: matrix must be square: ", row, " != ", column);
			}
			int nn = static_cast<int>(row);
			ipiv.zeros(nn, 1);
			for (int i = 0; i < nn; i++) {
				ipiv.v[i] = i;
			}

			_T amax, dd;
			int j, imax;
			using std::abs;
			using std::min;
			for (int k = 0; k < nn - 1; k++) {
				amax = abs(v[ipiv.v[k] + row*k]);
				imax = k;
				for (int i = k + 1; i < min(k + 2, nn); i++) {
					if (amax < abs(v[ipiv.v[i] + row*k])) {
						amax = abs(v[ipiv.v[i] + row*k]);
						imax = i;
					}
				}
				if (imax != k) {
					j = ipiv.v[k];
					ipiv.v[k] = ipiv.v[imax];
					ipiv.v[imax] = j;
				}
				for (int i = k + 1; i < min(k + 3, nn); i++) {
					dd = v[ipiv.v[i] + row*k] / v[ipiv.v[k] + row*k];
					for (j = k + 1; j < min(k + 3, nn); j++) {
						v[ipiv.v[i] + row*j] = v[ipiv.v[i] + row*j] - dd * v[ipiv.v[k] + row*j];
					}
					v[ipiv.v[i] + row*k] = dd;
				}
			}
		}

		// Householder tansformation for a Symmetric Matrix
		void SymTridiagonalization() {
			if (row != column) {
				vcp::throw_error<vcp::dimension_error>(
					"SymTridiagonalization: matrix must be square: ", row, " != ", column);
			}
			_T s = _T(0);
			_T c, tmp;
			mats< _T > w, q;
			q.zeros(static_cast<int>(row), 1);
			using std::sqrt;
			for (int i = 0; i < row - 1; i++) {
				// make s and s2
				_T s2 = _T(0);
				for (int j = i + 1; j < row; j++) {
					s2 += v[j + row*i] * v[j + row*i];
				}
				s = sqrt(s2);
				if (v[(i + 1) + row*i] < 0) {
					s = -s;
				}
				// make c
				c = _T(1) / (s2 + v[(i + 1) + row*i] * s);
				// make w
				w.zeros(static_cast<int>(row), 1);
				w.v[i + 1] = v[(i + 1) + row*i] + s;
				for (int k = i + 2; k < row; k++) {
					w.v[k] = v[k + row*i];
				}
				// make q = c*A*w
				for (int ii = 0; ii < row; ii++) {
					q.v[ii] = v[ii] * w.v[0];
					for (int jj = 1; jj < column; jj++) {
						q.v[ii] += v[ii + row*jj] * w.v[jj];
					}
				}
				for (int ii = 0; ii < row; ii++) {
					q.v[ii] *= c;
				}
				// make tmp = q^T * w
				tmp = q.v[0] * w.v[0];
				for (int ii = 1; ii < row; ii++) {
					tmp += q.v[ii] * w.v[ii];
				}
				tmp *= c / _T(2);
				for (int ii = 0; ii < row; ii++) {
					q.v[ii] = q.v[ii] - tmp*w.v[ii];
				}
				for (int jj = 0; jj < row; jj++) {
					for (int ii = 0; ii < row; ii++) {
						v[ii + row*jj] = v[ii + row*jj] - (q.v[ii] * w.v[jj] + w.v[ii] * q.v[jj]);
					}
				}
			}
			s = _T(0);
			for (int ii = 2; ii < row; ii++) {
				for (int jj = 0; jj < ii - 1; jj++) {
					v[ii + row*jj] = s;
					v[jj + row*ii] = s;
				}
			}
		}
		// Householder tansformation for a Symmetric Matrix with Orthogonal Matrix
		//TriA = P*A*transpose(P)
		void SymTridiagonalization(mats< _T >& P) {
			if (row != column) {
				vcp::throw_error<vcp::dimension_error>(
					"SymTridiagonalization: matrix must be square: ", row, " != ", column);
			}
			_T s = _T(0);
			_T c, tmp;
			mats< _T > w, q, PP, Ptmp;
			q.zeros(static_cast<int>(row), 1);
			P.eye(static_cast<int>(row));
			using std::sqrt;
			for (int i = 0; i < row - 1; i++) {
				// make s and s2
				_T s2 = _T(0);
				for (int j = i + 1; j < row; j++) {
					s2 += v[j + row*i] * v[j + row*i];
				}
				s = sqrt(s2);
				if (v[(i + 1) + row*i] < 0) {
					s = -s;
				}
				// make c
				c = _T(1) / (s2 + v[(i + 1) + row*i] * s);
				// make w
				w.zeros(static_cast<int>(row), 1);
				w.v[i + 1] = v[(i + 1) + row*i] + s;
				for (int k = i + 2; k < row; k++) {
					w.v[k] = v[k + row*i];
				}
				// make P = I-cw*w^T
				PP.eye(static_cast<int>(row - i));
				for (int jj = 0; jj < row - i; jj++) {
					for (int ii = 0; ii < row - i; ii++) {
						PP.v[ii + (row - i)*jj] -= c*w.v[ii + i] * w.v[jj + i];
					}
				}
				Ptmp.zeros(static_cast<int>(row - i), static_cast<int>(row));
				for (int kk = 0; kk < row; kk++) {
					for (int jj = i; jj < row; jj++) {
						for (int ii = i; ii < row; ii++) {
							Ptmp.v[ii - i + (row - i)*kk] += PP.v[ii - i + (row - i)*(jj - i)] * P.v[jj + row*kk];
						}
					}
				}
				for (int kk = 0; kk < row; kk++) {
					for (int ii = i; ii < row; ii++) {
						P.v[ii + row*kk] = Ptmp.v[ii - i + (row - i)*kk];
					}
				}

				// make q = c*A*w
				for (int ii = 0; ii < row; ii++) {
					q.v[ii] = v[ii] * w.v[0];
					for (int jj = 1; jj < column; jj++) {
						q.v[ii] += v[ii + row*jj] * w.v[jj];
					}
				}
				for (int ii = 0; ii < row; ii++) {
					q.v[ii] *= c;
				}
				// make tmp = q^T * w
				tmp = q.v[0] * w.v[0];
				for (int ii = 1; ii < row; ii++) {
					tmp += q.v[ii] * w.v[ii];
				}
				tmp *= c / _T(2);
				for (int ii = 0; ii < row; ii++) {
					q.v[ii] = q.v[ii] - tmp*w.v[ii];
				}
				for (int jj = 0; jj < row; jj++) {
					for (int ii = 0; ii < row; ii++) {
						v[ii + row*jj] = v[ii + row*jj] - (q.v[ii] * w.v[jj] + w.v[ii] * q.v[jj]);
					}
				}
			}
			s = _T(0);
			for (int ii = 2; ii < row; ii++) {
				for (int jj = 0; jj < ii - 1; jj++) {
					v[ii + row*jj] = s;
					v[jj + row*ii] = s;
				}
			}
		}
		// Householder tansformation for a General Matrix
		void HessenbergTrans() {
			if (row != column) {
				vcp::throw_error<vcp::dimension_error>(
					"HessenbergTrans: matrix must be square: ", row, " != ", column);
			}
			_T s = _T(0);
			_T c;
			mats< _T > w, P;
			using std::sqrt;
			for (int i = 0; i < row - 1; i++) {
				// make s and s2
				_T s2 = _T(0);
				for (int j = i + 1; j < row; j++) {
					s2 += v[j + row*i] * v[j + row*i];
				}
				s = sqrt(s2);
				if (v[(i + 1) + row*i] < 0) {
					s = -s;
				}
				// make c
				c = _T(1) / (s2 + v[(i + 1) + row*i] * s);
				// make w
				w.zeros(static_cast<int>(row), 1);
				w.v[i + 1] = v[(i + 1) + row*i] + s;
				for (int k = i + 2; k < row; k++) {
					w.v[k] = v[k + row*i];
				}
				// make P = I-cw*w^T
				P.eye(static_cast<int>(row));
				for (int ii = 0; ii < row; ii++) {
					for (int jj = 0; jj < row; jj++) {
						P.v[ii + row*jj] -= c*w.v[ii] * w.v[jj];
					}
				}
				//Please correct
				P.mulmm((*this), w);
				w.mulmm(P, (*this));
//				(*this) = P*(*this)*P;
			}
			s = _T(0);
			for (int ii = 2; ii < row; ii++) {
				for (int jj = 0; jj < ii - 1; jj++) {
					v[ii + row*jj] = s;
				}
			}
		}

		// QR deconposition for a General Matrix using Householder tansformation
		void Householder_qrdecomposition(mats< _T >& Q) {
			if (row != column) {
				vcp::throw_error<vcp::dimension_error>(
					"Householder_qrdecomposition: matrix must be square: ", row, " != ", column);
			}
			using std::pow;
			using std::sqrt;
			mats< _T > V, H, QRs;
			mats< _T > u;
			Q.eye(static_cast<int>(row));
			_T xynorm, xynorm2;
			_T zero = _T(0);

			for (int j = 0; j < row - 1; j++) {
				xynorm = zero;
				xynorm2 = zero;
				for (int i = j + 1; i < row; i++) {
					xynorm2 += pow(v[i + row*j], 2);
				}
				xynorm = xynorm2 + pow(v[j + row*j], 2);
				u.zeros(static_cast<int>(row - j), 1);

				if (v[j + row*j] >= 0) {
					u.v[0] = v[j + row*j] + sqrt(xynorm);
				}
				else if (v[j + row*j] < 0) {
					u.v[0] = v[j + row*j] - sqrt(xynorm);
				}
				xynorm = sqrt(xynorm2 + pow(u.v[0], 2));
				u.v[0] /= xynorm;
				for (int i = 1; i < row - j; i++) {
					u.v[i] = v[j + i + row*j] / xynorm;
				}
				H.eye(static_cast<int>(row - j));
				for (int i = 0; i < row - j; i++) {
					for (int k = 0; k < row - j; k++) {
						H.v[i + (row - j)*k] -= 2 * u.v[i] * u.v[k];
					}
				}
				QRs.zeros(static_cast<int>(row - j), static_cast<int>(row));
				for (int k = 0; k < row; k++) {
					for (int i = 0; i < row - j; i++) {
						QRs.v[i + (row - j) * k] = v[i + j + row*k];
						v[i + j + row*k] = zero;
					}
				}
				for (int ii = 0; ii < row - j; ii++) {
					for (int jj = 0; jj < row - j; jj++) {
						for (int kk = j; kk < row; kk++) {
							v[ii + j + row*kk] += H.v[ii + (row - j)*jj] * QRs.v[jj + (row - j)*kk];
						}
					}
				}

				for (int k = 0; k < row; k++) {
					for (int i = 0; i < row - j; i++) {
						QRs.v[i + (row - j) * k] = Q.v[i + j + row*k];
						Q.v[i + j + row*k] = zero;
					}
				}
				for (int kk = 0; kk < row; kk++) {
					for (int jj = 0; jj < row - j; jj++) {
						for (int ii = 0; ii < row - j; ii++) {
							Q.v[ii + j + row*kk] += H.v[ii + (row - j)*jj] * QRs.v[jj + (row - j)*kk];
						}
					}
				}

			}
			_T tmp;
			for (int ii = 0; ii < row; ii++) {
				for (int jj = ii + 1; jj < row; jj++) {
					tmp = Q.v[ii + row* jj];
					Q.v[ii + row* jj] = Q.v[jj + row* ii];
					Q.v[jj + row* ii] = tmp;
				}
			}
			v[row - 1 + row*(row - 2)] = zero;
		}
		// QR deconposition for a Hessenberg Matrix using Householder tansformation
		void Householder_qrdecomposition_Hessenberg(mats< _T >& Q) {
			if (row != column) {
				vcp::throw_error<vcp::dimension_error>(
					"Householder_qrdecomposition_Hessenberg: matrix must be square: ",
					row, " != ", column);
			}
			using std::pow;
			using std::sqrt;
			mats< _T > H, QRs;
			mats< _T > u;
			Q.eye(static_cast<int>(row));
			H.zeros(2, 2);
			QRs.zeros(2, static_cast<int>(row));
			u.zeros(2, 1);
			_T xynorm, xynorm2;
			_T zero = _T(0);
			_T one = _T(1);
			_T two = _T(2);

			for (int j = 0; j < row - 1; j++) {
				xynorm2 = pow(v[j + 1 + row*j], 2);
				xynorm = xynorm2 + pow(v[j + row*j], 2);

				if (v[j + row*j] >= 0) {
					u.v[0] = v[j + row*j] + sqrt(xynorm);
				}
				else if (v[j + row*j] < 0) {
					u.v[0] = v[j + row*j] - sqrt(xynorm);
				}
				xynorm = sqrt(xynorm2 + pow(u.v[0], 2));
				u.v[0] /= xynorm;
				u.v[1] = v[j + 1 + row*j] / xynorm;

				H.v[0] = one - two * u.v[0] * u.v[0];
				H.v[1] = -two * u.v[1] * u.v[0];
				H.v[2] = -two * u.v[0] * u.v[1];
				H.v[3] = one - two * u.v[1] * u.v[1];

				for (int k = 0; k < row; k++) {
					for (int i = 0; i < 2; i++) {
						QRs.v[i + 2 * k] = v[i + j + row*k];
						v[i + j + row*k] = zero;
					}
				}
				for (int ii = 0; ii < 2; ii++) {
					for (int jj = 0; jj < 2; jj++) {
						for (int kk = j; kk < row; kk++) {
							v[ii + j + row*kk] += H.v[ii + 2 * jj] * QRs.v[jj + 2 * kk];
						}
					}
				}

				for (int k = 0; k < row; k++) {
					for (int i = 0; i < 2; i++) {
						QRs.v[i + 2 * k] = Q.v[i + j + row*k];
						Q.v[i + j + row*k] = zero;
					}
				}

				for (int kk = 0; kk < row; kk++) {
					for (int jj = 0; jj < 2; jj++) {
						for (int ii = 0; ii < 2; ii++) {
							Q.v[ii + j + row*kk] += H.v[ii + 2 * jj] * QRs.v[jj + 2 * kk];
						}
					}
				}

			}
			_T tmp;
			for (int ii = 0; ii < row; ii++) {
				for (int jj = ii + 1; jj < row; jj++) {
					tmp = Q.v[ii + row* jj];
					Q.v[ii + row* jj] = Q.v[jj + row* ii];
					Q.v[jj + row* ii] = tmp;
				}
			}
			v[row - 1 + row*(row - 2)] = zero;
		}
		// QR deconposition for a Tridiagonal Matrix using Householder tansformation
		void Householder_qrdecomposition_Tridiag(mats< _T >& Q) {
			if (row != column) {
				vcp::throw_error<vcp::dimension_error>(
					"Householder_qrdecomposition_Tridiag: matrix must be square: ",
					row, " != ", column);
			}
			using std::pow;
			using std::sqrt;
			using std::min;
			mats< _T > H, QRs;
			mats< _T > u;
			Q.eye(static_cast<int>(row));
			H.zeros(2, 2);
			QRs.zeros(2, static_cast<int>(row));
			u.zeros(2, 1);
			_T xynorm, xynorm2;
			_T zero = _T(0);
			_T one = _T(1);
			_T two = _T(2);

			for (int j = 0; j < row - 1; j++) {
				xynorm2 = pow(v[j + 1 + row*j], 2);
				xynorm = xynorm2 + pow(v[j + row*j], 2);

				if (v[j + row*j] >= 0) {
					u.v[0] = v[j + row*j] + sqrt(xynorm);
				}
				else if (v[j + row*j] < 0) {
					u.v[0] = v[j + row*j] - sqrt(xynorm);
				}
				xynorm = sqrt(xynorm2 + pow(u.v[0], 2));
				u.v[0] /= xynorm;
				u.v[1] = v[j + 1 + row*j] / xynorm;

				H.v[0] = one - two * u.v[0] * u.v[0];
				H.v[1] = -two * u.v[1] * u.v[0];
				H.v[2] = -two * u.v[0] * u.v[1];
				H.v[3] = one - two * u.v[1] * u.v[1];

				for (int k = 0; k < row; k++) {
					for (int i = 0; i < 2; i++) {
						QRs.v[i + 2 * k] = v[i + j + row*k];
						v[i + j + row*k] = zero;
					}
				}

				for (int ii = 0; ii < 2; ii++) {
					for (int jj = 0; jj < 2; jj++) {
						for (int kk = j; kk < min(static_cast<vcp::index_t>(j + 3), row); kk++) {
							v[ii + j + row*kk] += H.v[ii + 2 * jj] * QRs.v[jj + 2 * kk];
						}
					}
				}
				for (int k = 0; k < row; k++) {
					for (int i = 0; i < 2; i++) {
						QRs.v[i + 2 * k] = Q.v[i + j + row*k];
						Q.v[i + j + row*k] = zero;
					}
				}
				for (int kk = 0; kk < row; kk++) {
					for (int jj = 0; jj < 2; jj++) {
						for (int ii = 0; ii < 2; ii++) {
							Q.v[ii + j + row*kk] += H.v[ii + 2 * jj] * QRs.v[jj + 2 * kk];
						}
					}
				}

			}
			_T tmp;
			for (int ii = 0; ii < row; ii++) {
				for (int jj = ii + 1; jj < row; jj++) {
					tmp = Q.v[ii + row* jj];
					Q.v[ii + row* jj] = Q.v[jj + row* ii];
					Q.v[jj + row* ii] = tmp;
				}
			}
			v[row - 1 + row*(row - 2)] = zero;
		}

		void eigtrisym(int itep = 1) {
			using std::min;
			using std::max;
			using std::abs;
			using std::pow;
			using std::sqrt;
			mats< _T > E, Q, C;
			mats< _T > evo;
			mats< _T > I;
			mats< _T > Tmp;
			_T zero = _T(0);
			_T two = _T(2);
			_T four = _T(4);
			_T epsilon = std::numeric_limits< _T >::epsilon();
			epsilon *= _T(static_cast<double>(n));
			_T tr, det, e1, e2, shift;
			E = (*this);
			vcp::index_t N = row; // N is size of E      
			int ite = 0; // iteration times


			I.eye(static_cast<int>(N));
			evo.zeros(static_cast<int>(row), 1);


			while (N > 1) {

				ite++;

//				std::cout << evo << std::endl;
//				std::cout << "\nstep : " << ite << std::endl;

				if (abs(E.v[N - 2 + E.row*(N - 1)]) < epsilon) {
//				if (abs(E(N - 2, N - 1)) < epsilon) {

					evo.v[N - 1] = E.v[(N - 1) + N * (N - 1)];
					N--;
//					std::cout << "\ndeflation n = " << N + 1 << " to " << N << std::endl;

					// iteration finish if N=1
					if (N == 1) {
						evo.v[0] = E.v[0];
//						std::cout << "\n" << std::endl;
						break;
					}

					// resize E (N+1 to N)
					Tmp = E; // temporal copy
					E.zeros(static_cast<int>(N));
					for (vcp::index_t ii = 0; ii < N; ii++) {
						for (vcp::index_t jj = 0; jj < N; jj++) {
							E.v[ii + N * jj] = Tmp.v[ii + (N + 1) * jj];
						}
					}

					I.eye(static_cast<int>(N));
				}


				// Wilkinson shift

				tr = E.v[(N - 2) + N * (N - 2)] + E.v[(N - 1) + N * (N - 1)];
				det = E.v[(N - 2) + N * (N - 2)] * E.v[(N - 1) + N * (N - 1)] - E.v[(N - 2) + N * (N - 1)] * E.v[(N - 1) + N * (N - 2)];

				// eigenvalues of 2-by-2 matrix (solve quadratic equation)
				if (tr > 0) {
					e1 = (tr + sqrt(tr * tr - four * det)) / two;
					e2 = det / e1;
				}
				else {
					e1 = (tr - sqrt(tr * tr - four * det)) / two;
					e2 = det / e1;
				}


				if (abs(e1 - E.v[(N - 1) + N * (N - 1)]) < abs(e2 - E.v[(N - 1) + N * (N - 1)])) {
					shift = e1;
				}
				else {
					shift = e2;
				}

//				std::cout << "\nshift = " << shift << std::endl;

				// QR method

				// E = E - shift * I (E -= shift * I)
				for (vcp::index_t ii = 0; ii < N; ii++) {
					E.v[ii + N * ii] -= shift;
				}

				// QR decomposition of E (E = Q*E)
				E.Householder_qrdecomposition(Q);

				// E = E * Q + shift * I;
				C = E;
				C.mulmm(Q,E);
//				E = E * Q;
				for (vcp::index_t ii = 0; ii < N; ii++) {
					E.v[ii + N * ii] += shift;
				}

			}

			// A's diagonal elements are eigenvalues    
			for (int ii = 0; ii < row; ii++) {
				for (int jj = 0; jj < row; jj++) {
					if (ii != jj) {
						v[ii + row * jj] = zero;
					}
					else v[ii + row * jj] = evo.v[ii];
				}
			}


		}
		virtual void eigsym(int itep = 1) {
			if (!this->is_symmetric()) {
				vcp::throw_error<vcp::domain_error>("eigsym: matrix must be symmetric");
			}
			this->SymTridiagonalization();
			this->eigtrisym(itep);
		}
		void eigsym(mats< _T >& V, int itep = 1) {
			if (!this->is_symmetric()) {
				vcp::throw_error<vcp::domain_error>("eigsym: matrix must be symmetric");
			}
			using std::abs;
			using std::pow;
			using std::sqrt;
			mats< _T > TriA, Eigval, Tritmp, Vtmp, tmpeig1, tmpeig2;
			mats< int > ipiv;
			_T ynorm;
			_T zero = _T(0);
			_T one = _T(1);
			_T epsilon = std::numeric_limits< _T >::epsilon();
			epsilon *= _T(n);

			_T rate = _T(0.6); // rate for setting mu

//			std::cout << "Check1" << std::endl;
			this->SymTridiagonalization(V);

			// transpose V
			Vtmp = V;
			for (int i = 0; i < row; i++) {
				for (int j = 0; j < row; j++) {
					V.v[i + V.row*j] = Vtmp.v[j + Vtmp.row*i];
//					V(i, j) = Vtmp(j, i);
				}
			}
			Vtmp = V;

//			std::cout << "Check2" << std::endl;
			TriA = (*this);
			this->eigtrisym(itep);

//			std::cout << "Check3" << std::endl;
			this->diag(Eigval);
			tmpeig1 = Eigval; // eigenvalues by QR method
//			std::cout << "eigenvalues by QR method" << std::endl;
//			std::cout << Eigval << std::endl;


//			std::cout << "sign of eigenvalues" << std::endl;
			mats< _T > sign;
			sign.ones(static_cast<int>(row), 1); // one : positive eigenvalue
			for (int i = 0; i < row; i++) {
				if (Eigval.v[i] < 0) {
					sign.v[i] = -one; // negative eigenvalue
				}
			}
//			std::cout << sign << std::endl;


			Eigval.abs();

			tmpeig2 = Eigval; // absolute eigenvalues         
			std::sort(Eigval.v.begin(), Eigval.v.end()); // sort (ascending order)
//			std::cout << "absolute eigenvalues" << std::endl;
//			std::cout << Eigval << std::endl;


//			std::cout << "absolute mu" << std::endl;
			mats< _T > mu;
			mu.zeros(static_cast<int>(row), 1);
			for (int i = 0; i < row; i++) {
				if (i == 0) {
					mu.v[i] = rate * Eigval.v[i];
				}
				else {
					mu.v[i] = Eigval.v[i - 1] + rate * (Eigval.v[i] - Eigval.v[i - 1]);
				}
			}
//			std::cout << mu << std::endl;


			_T d;
			mats< int > iarray;
			iarray.zeros(static_cast<int>(row), 1);
			int flag;
			for (int j = 0; j < row; j++) {
				d = abs(mu.v[j] - tmpeig2.v[0]);
				flag = 0;
				for (int i = 1; i < row; i++) {
					if (abs(mu.v[j] - tmpeig2.v[i]) < d) {
						d = abs(mu.v[j] - tmpeig2.v[i]);
						flag = i;
					}
				}
				iarray.v[j] = flag;
			}
			// iarray should be replacement of 1,2,...,row
//			std::cout << iarray << std::endl;


			// set sign of mu
			for (int i = 0; i < row; i++) {
				if (tmpeig1.v[iarray.v[i]] < 0) {
					mu.v[i] *= -one;
				}
			}
//			std::cout << "mu" << std::endl;
//			std::cout << mu << std::endl;


			// inverse iterative method
			mats < _T > A, I, Tmp, vv, y, eig;
			eig.zeros(static_cast<int>(row), 1);


			for (int l = 0; l < row; l++) {

				I.eye(static_cast<int>(row));
				A = TriA;

				// A -= mu.v[l] * I;
				for (int i = 0; i < row; i++) {
					A.v[i + row * i] -= mu.v[l];
				}

				Tmp = A;
				vv.rand(static_cast<int>(row), 1); // random vector (as initial vector)
				_T d, dold;
				d = zero;

				int k = 0; // counter of iteration

				// calculate eigenvectors (of transformed matrix)
				do {

					dold = d;
					k++;

					// Solve Ax = v
					A = Tmp;
					A.TriLudecomposition(ipiv);
					A.luonedsolve(vv, y, ipiv);

					// normalization of y
					ynorm = zero;
					for (int i = 0; i < row; i++) {
						ynorm += pow(y.v[i], 2);
					}
					ynorm = sqrt(ynorm);
					
					//y /= ynorm;
					y.divms(ynorm);

					d = abs(y.v[0]);
					for (int j = 1; j < row; j++) {
						if (abs(y.v[j])>d) {
							d = abs(y.v[j]);
						}
					}

					// renew v
					vv = y;

				} while (abs((dold - d) / d) > epsilon);

//				std::cout << "iteration : " << k << std::endl;
				_T a1, a2, lambda;
				a1 = zero;
				a2 = zero;
				mats < _T > x1, x2;
				TriA.mulmm(vv, x1);
//				x1 = TriA * v;
				x2 = vv;

				// calculate norm
				for (int i = 0; i < row; i++) {
					a1 += pow(x1.v[i], 2);
					a2 += pow(x2.v[i], 2);
				}

				// eigenvalue
				lambda = sqrt(a1 / a2);
				if (mu.v[l] < 0) {
					lambda *= -_T(1);
				}

//				std::cout << "lambda" << std::endl;
//				std::cout << lambda << "\n" << std::endl;

				eig.v[l] = lambda;

				for (int i = 0; i < row; i++) {
					V.v[i + row * l] = vv.v[i];
				}

			}

			vv = V;
			// eigenvectors of original matrix
//			V = Vtmp * V;
			Vtmp.mulmm(vv, V);
			// eigenvalues (diagonal elements)
			this->zeros(static_cast<int>(row));
			for (int i = 0; i < row; i++) {
				this->v[i + row * i] = eig.v[i];
			}

		}
		void eigsymge(mats< _T >& B, int itep = 1) {
			if (!this->is_symmetric()) {
				vcp::throw_error<vcp::domain_error>("eigsymge: matrix A must be symmetric");
			}
			if (!B.is_symmetric()) {
				vcp::throw_error<vcp::domain_error>("eigsymge: matrix B must be symmetric");
			}
			if (this->row != B.row || this->column != B.column) {
				vcp::throw_error<vcp::dimension_error>(
					"eigsymge: dimension mismatch: A=(", this->row, ", ", this->column,
					"), B=(", B.row, ", ", B.column, ")");
			}
			B.Cholesky();
			B.inv();
			mats< _T > C;
			this->mulmm(B, C);
			(*this) = B;
			this->transpose(B);
			B.mulmm(C, (*this));
			
			for (int i = 0; i < this->row; i++) {
				for (int j = i + 1; j < this->column; j++) {
					this->v[i + row*j] = this->v[j + row*i];
				}
			}

			this->eigsym();
		}
		void eigsymge(mats< _T >& B, mats< _T >& V, int itep = 1) {
			if (!this->is_symmetric()) {
				vcp::throw_error<vcp::domain_error>("eigsymge: matrix A must be symmetric");
			}
			if (!B.is_symmetric()) {
				vcp::throw_error<vcp::domain_error>("eigsymge: matrix B must be symmetric");
			}
			if (this->row != B.row || this->column != B.column) {
				vcp::throw_error<vcp::dimension_error>(
					"eigsymge: dimension mismatch: A=(", this->row, ", ", this->column,
					"), B=(", B.row, ", ", B.column, ")");
			}
			B.Cholesky();
			B.inv();
			mats< _T > C;
			this->mulmm(B, C);
			(*this) = B;
			this->transpose(B);
			B.mulmm(C, (*this));

			for (int i = 0; i < this->row; i++) {
				for (int j = i + 1; j < this->column; j++) {
					this->v[i + row*j] = this->v[j + row*i];
				}
			}

			this->eigsym(V);
			B.transpose(C);
			B = V;
			C.mulmm(B, V);
		}

		std::ostream& display(std::ostream& os)const {
			if (type == 'S') {
				os << v[0] << "\n";
			}
			else if (type == 'C') {
				for (int i = 0; i <= row - 1; i++) {
					os << v[i] << "\n";
				}
			}
			else if (type == 'R') {
				for (int i = 0; i <= column - 1; i++) {
					os << v[i] << " ";
				}
				os << "\n";
			}
			else if (type == 'M') {
				for (int j = 0; j <= row - 1; j++) {
					for (vcp::index_t i = j; i <= row*(column - 1) + j; i = i + row) {
						os << v[i] << "  ";
					}
					os << "\n";
				}
			}
			else {
				os << "display error";
			}
			return os;
		}

		const std::vector< _T >& vecpointer()const {
			return v;
		}

		void eye(const int r) {
			row = r;
			column = r;
			n = static_cast<vcp::index_t>(r) * r;
			if (r == 1) {
				type = 'S';
			}
			else {
				type = 'M';
			}
			v.resize(n);
			_T a1 = _T(1);
			_T a0 = _T(0);
			{ // capture exceptions thrown inside the OpenMP region
			std::atomic<bool> omp_caught(false);
			std::exception_ptr omp_eptr;
#ifdef _OPENMP
#ifndef VCP_MATS_NOMP
			#pragma omp parallel for
#endif
#endif
			for (int j = 0; j < column; j++) {
				try {
				for (int i = 0; i < row; i++) {
					if (i == j) {
						v[i + row*j] = a1;
					}
					else {
						v[i + row*j] = a0;
					}
				}
				}
				catch (...) {
					bool omp_expected = false;
					if (omp_caught.compare_exchange_strong(omp_expected, true)) omp_eptr = std::current_exception();
				}
			}
			if (omp_caught.load()) std::rethrow_exception(omp_eptr);
			} // end of the exception-capturing block
		}
		void ones(const int i) {
			row = i;
			column = i;
			n = static_cast<vcp::index_t>(i) * i;
			if (i == 1) {
				type = 'S';
			}
			else {
				type = 'M';
			}
			v.resize(n);
			{ // capture exceptions thrown inside the OpenMP region
			std::atomic<bool> omp_caught(false);
			std::exception_ptr omp_eptr;
#ifdef _OPENMP
#ifndef VCP_MATS_NOMP
			#pragma omp parallel for
#endif
#endif
			for (vcp::index_t j = 0; j < n; j++) {
				try {
				v[j] = _T(1);
				}
				catch (...) {
					bool omp_expected = false;
					if (omp_caught.compare_exchange_strong(omp_expected, true)) omp_eptr = std::current_exception();
				}
			}
			if (omp_caught.load()) std::rethrow_exception(omp_eptr);
			} // end of the exception-capturing block
		}
		void ones(const int r, const int c) {
			_T a0 = _T(1);
			row = r;
			column = c;
			n = row*column;
			if (row == 1 && column == 1) {
				type = 'S';
			}
			else if (column == 1) {
				type = 'C';
			}
			else if (row == 1) {
				type = 'R';
			}
			else if (row > 1 && column > 1) {
				type = 'M';
			}
			v.resize(n);
			{ // capture exceptions thrown inside the OpenMP region
			std::atomic<bool> omp_caught(false);
			std::exception_ptr omp_eptr;
#ifdef _OPENMP
#ifndef VCP_MATS_NOMP
			#pragma omp parallel for
#endif
#endif
			for (int j = 0; j < column; j++) {
				try {
				for (int i = 0; i < row; i++) {
					v[i + row*j] = a0;
				}
				}
				catch (...) {
					bool omp_expected = false;
					if (omp_caught.compare_exchange_strong(omp_expected, true)) omp_eptr = std::current_exception();
				}
			}
			if (omp_caught.load()) std::rethrow_exception(omp_eptr);
			} // end of the exception-capturing block
		}
		void zeros(const int i) {
			row = i;
			column = i;
			n = static_cast<vcp::index_t>(i) * i;
			if (i == 1) {
				type = 'S';
			}
			else {
				type = 'M';
			}
			v.resize(n);
			{ // capture exceptions thrown inside the OpenMP region
			std::atomic<bool> omp_caught(false);
			std::exception_ptr omp_eptr;
#ifdef _OPENMP
#ifndef VCP_MATS_NOMP
			#pragma omp parallel for
#endif
#endif
			for (vcp::index_t j = 0; j < n; j++) {
				try {
				v[j] = _T(0);
				}
				catch (...) {
					bool omp_expected = false;
					if (omp_caught.compare_exchange_strong(omp_expected, true)) omp_eptr = std::current_exception();
				}
			}
			if (omp_caught.load()) std::rethrow_exception(omp_eptr);
			} // end of the exception-capturing block
		}
		void zeros(const int r, const int c) {
			_T a0 = _T(0);
			row = r;
			column = c;
			n = row*column;
			if (row == 1 && column == 1) {
				type = 'S';
			}
			else if (column == 1) {
				type = 'C';
			}
			else if (row == 1) {
				type = 'R';
			}
			else if (row > 1 && column > 1) {
				type = 'M';
			}
			v.resize(n);
			{ // capture exceptions thrown inside the OpenMP region
			std::atomic<bool> omp_caught(false);
			std::exception_ptr omp_eptr;
#ifdef _OPENMP
#ifndef VCP_MATS_NOMP
			#pragma omp parallel for
#endif
#endif
			for (int j = 0; j < column; j++) {
				try {
				for (int i = 0; i < row; i++) {
					v[i + row*j] = a0;
				}
				}
				catch (...) {
					bool omp_expected = false;
					if (omp_caught.compare_exchange_strong(omp_expected, true)) omp_eptr = std::current_exception();
				}
			}
			if (omp_caught.load()) std::rethrow_exception(omp_eptr);
			} // end of the exception-capturing block
		}
		void rand(const int i) {
#ifdef rand_debug
			std::cout << "warning : A data type of the function rand is double." << std::endl;
#endif
			static thread_local std::mt19937 engine(std::random_device{}());
			std::normal_distribution< double > dist(0.0, 1.0);
			row = i;
			column = i;
			n = static_cast<vcp::index_t>(i) * i;
			if (i == 1) {
				type = 'S';
			}
			else {
				type = 'M';
			}
			v.resize(n);

			for (vcp::index_t j = 0; j < n; j++) {
				v[j] = _T(dist(engine));
			}
		}
		void rand(const int r, const int c) {
#ifdef rand_debug
			std::cout << "warning : A data type of the function rand is double." << std::endl;
#endif
			static thread_local std::mt19937 engine(std::random_device{}());
			std::normal_distribution< double > dist(0.0, 1.0);
			row = r;
			column = c;
			n = row*column;
			if (row == 1 && column == 1) {
				type = 'S';
			}
			else if (column == 1) {
				type = 'C';
			}
			else if (row == 1) {
				type = 'R';
			}
			else if (row > 1 && column > 1) {
				type = 'M';
			}
			v.resize(n);

			for (int j = 0; j < column; j++) {
				for (int i = 0; i < row; i++) {
					v[i + row*j] = _T(dist(engine));
				}
			}
		}

		void resize(const int i, const int j) {
			vcp::index_t nn = static_cast<vcp::index_t>(i) * j;
			vcp::index_t orow, ocolumn;
			_T a0 = _T(0);
			orow = row;
			ocolumn = column;

			if (row > i || column > j) {
				vcp::throw_error<vcp::dimension_error>(
					"resize: new size is smaller than current size: (",
					row, ", ", column, ") > (", i, ", ", j, ")");
			}
			n = nn;
			row = i;
			column = j;

			if (row == 1 && column == 1) {
				type = 'S';
			}
			else if (column == 1) {
				type = 'C';
			}
			else if (row == 1) {
				type = 'R';
			}
			else if (row > 1 && column > 1) {
				type = 'M';
			}
			v.resize(nn);
			if (row > orow) {
				for (vcp::index_t jj = ocolumn - 1; jj >= 1; jj--) {
					for (vcp::index_t ii = orow - 1; ii >= 0; ii--) {
						v[ii + row*jj] = v[ii + orow*jj];
						v[ii + orow*jj] = a0;
					}
				}
			}
		}
		
		void clear() {
			this->v.clear();
			this->row = 0;
			this->column = 0;
			this->n = 0;
			this->type = 'N';
		}

		bool is_symmetric() const {
			if (this->row != this->column){
				std::cout << "error : is_symmetric : row != column" << std::endl;
				return false;
			}

			for (int i = 0; i < this->row; i++) {
				for (int j = i + 1; j < this->column; j++) {
					if (this->v[i + this->row*j] != this->v[j + this->row*i]) {
						return false;
					}
				}
			}
			return true;
		}

		friend std::ostream& operator<<(std::ostream& os, const mats< _T >& A) {
			return A.display(os);
		}

		friend std::ostream& operator<<(std::ostream& os, mats< _T >&& A) {
			return A.display(os);
		}
	};
}
#endif // VCP_MATS_HPP
