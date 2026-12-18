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

#ifndef VBLAS_RMATMUL_COMMON_HPP
#define VBLAS_RMATMUL_COMMON_HPP

// The common part of rmatmul_avx512 / rmatmul_avx2 / rmatmul_neon / rmatmul_nosimd
// that does not depend on the instruction set (CPU/cache detection, blocking decision,
// micro-panel packing). The SIMD kernels themselves are placed in each backend header.

#include <algorithm>
#include <cfenv>
#include <cstddef>
#include <cstdlib>
#include <cmath>
#include <fstream>
#include <string>

#include "rdblas_omp.hpp"

#if defined(KV_FASTROUND) && (defined(_WIN32) || defined(_WIN64) || defined(__i386__) || defined(__x86_64__))
#include <emmintrin.h>
#endif

#if defined(__APPLE__)
#include <sys/sysctl.h>
// The function-like macros of <sys/param.h>, which <sys/sysctl.h> pulls in,
// collide with user code (kv::hwround::roundup() and so on), so they are undefined here.
#if defined(roundup)
#undef roundup
#endif
#if defined(howmany)
#undef howmany
#endif
#if defined(powerof2)
#undef powerof2
#endif
#endif

// Upper limit of the number of threads that the routines of vcp/vblas use, whatever the machine
// offers (define it at compile time to change it; the role of NUM_THREADS of other BLAS libraries).
#ifndef VCP_RDBLAS_MAX_THREADS
#define VCP_RDBLAS_MAX_THREADS 64
#endif

namespace vblas_rmatmul_common_detail {

constexpr int MATRIX_BYTES = 8;

// Thread-count rule of the product kernels: one thread while the work m*n*k is below ONE_THREAD_WORK,
// then one more thread for every WORK_PER_THREAD of work, up to the usable threads (usable_threads())
// and to the number of tiles of the output. udmatmul computes two rounded products per term and has
// its own pair of constants.
constexpr double RMATMUL_ONE_THREAD_WORK = 4.0e5;
constexpr double RMATMUL_WORK_PER_THREAD = 6.0e4;
constexpr double UDMATMUL_ONE_THREAD_WORK = 5.0e4;
constexpr double UDMATMUL_WORK_PER_THREAD = 3.0e4;
// The O(N) ~ O(N^2) operations (copies, scalings, matrix-vector products): the same form with the
// operation count in place of the work.
constexpr double FLOPS_ONE_THREAD = 4.0e5;
constexpr double FLOPS_PER_THREAD = 4.0e5;

// fixed block sizes used when the cache detection fails
constexpr int FALLBACK_KC = 160;
constexpr int FALLBACK_MC = 128;
constexpr int FALLBACK_COLUMN_TILE = 128;
constexpr int FALLBACK_NC_GROUP = 1024;

enum ParallelMode {
	PARALLEL_2D,
	PARALLEL_M_ONLY
};

struct CpuInfo {
	long long l1d_bytes;
	long long l2_bytes;
	long long l3_bytes;
	int logical_threads;
	int omp_max_threads;
	// Number of CPUs that share an L2. On x86 it equals the number of hyper-threads on one core, and
	// on Apple Silicon it is the number of cores that share an L2 within a cluster.
	int l2_shared_cpus;
	// Number of performance cores where the machine mixes cores of different speed (Apple Silicon);
	// 0 if there is no such count or it cannot be read.
	int performance_cores;
};

struct Blocking {
	int mc;
	int kc;
	int nc_group;
	int column_tile;
	int threads;
	ParallelMode mode;
	bool direct;
};

inline int ceil_div(const int n, const int block) {
	return (n + block - 1) / block;
}

inline int round_up_to(const int n, const int block) {
	return ((n + block - 1) / block) * block;
}

inline int round_down_to(const int n, const int block) {
	return (n / block) * block;
}

inline int clamp_rounded_block(const int value, const int min_value, const int max_value, const int block) {
	const int rounded_min = std::max(block, round_up_to(min_value, block));
	const int rounded_max = std::max(rounded_min, round_down_to(max_value, block));
	int rounded = round_down_to(value, block);
	if (rounded < rounded_min) {
		rounded = rounded_min;
	}
	if (rounded > rounded_max) {
		rounded = rounded_max;
	}
	return rounded;
}

inline std::string trim_copy(const std::string& value) {
	std::string::size_type first = 0;
	while (first < value.size() && (value[first] == ' ' || value[first] == '\t' || value[first] == '\n' || value[first] == '\r')) {
		first++;
	}
	std::string::size_type last = value.size();
	while (last > first && (value[last - 1] == ' ' || value[last - 1] == '\t' || value[last - 1] == '\n' || value[last - 1] == '\r')) {
		last--;
	}
	return value.substr(first, last - first);
}

inline bool read_first_line(const std::string& path, std::string& line) {
	std::ifstream file(path.c_str());
	if (!file) {
		return false;
	}
	std::getline(file, line);
	line = trim_copy(line);
	return true;
}

inline long long parse_cache_size(const std::string& value) {
	const std::string text = trim_copy(value);
	char* end = NULL;
	const long long number = std::strtoll(text.c_str(), &end, 10);
	if (end == text.c_str()) {
		return 0;
	}
	while (*end == ' ' || *end == '\t') {
		end++;
	}
	if (*end == 'K' || *end == 'k') {
		return number * 1024LL;
	}
	if (*end == 'M' || *end == 'm') {
		return number * 1024LL * 1024LL;
	}
	return number;
}

// Count the number of CPUs in a cpu list of the form "0-1" or "0,8".
inline int parse_cpu_list_count(const std::string& text) {
	int count = 0;
	std::string::size_type pos = 0;
	while (pos < text.size()) {
		const std::string::size_type comma = text.find(',', pos);
		const std::string token = text.substr(pos, comma == std::string::npos ? std::string::npos : comma - pos);
		const std::string::size_type dash = token.find('-');
		if (dash == std::string::npos) {
			if (!token.empty()) {
				count++;
			}
		}
		else {
			const int first = std::atoi(token.substr(0, dash).c_str());
			const int last = std::atoi(token.substr(dash + 1).c_str());
			count += std::max(0, last - first + 1);
		}
		if (comma == std::string::npos) {
			break;
		}
		pos = comma + 1;
	}
	return count > 0 ? count : 1;
}

inline long long sysctl_value(const char* name) {
#if defined(__APPLE__)
	long long value = 0;
	std::size_t size = sizeof(value);
	if (sysctlbyname(name, &value, &size, NULL, 0) == 0 && value > 0) {
		return value;
	}
#else
	(void)name;
#endif
	return 0;
}

// Number of performance cores of a machine that mixes cores of different speed (Apple Silicon:
// sysctl hw.perflevel0.logicalcpu); 0 where there is no such count or it cannot be read.
inline int detect_performance_cores() {
	const long long cores = sysctl_value("hw.perflevel0.logicalcpu");
	return cores > 0 && cores < (1LL << 30) ? static_cast<int>(cores) : 0;
}

inline CpuInfo detect_cpu_info() {
	CpuInfo info = {0, 0, 0, std::max(1, vblas_omp_detail::num_procs()), std::max(1, vblas_omp_detail::max_threads()), 1, 0};
	info.performance_cores = detect_performance_cores();

	// Linux: read the cache configuration from sysfs
	bool l2_shared_found = false;
	for (int index = 0; index < 16; index++) {
		const std::string base = "/sys/devices/system/cpu/cpu0/cache/index" + std::to_string(index) + "/";
		std::string level_text;
		std::string type_text;
		std::string size_text;
		if (!read_first_line(base + "level", level_text) ||
		    !read_first_line(base + "type", type_text) ||
		    !read_first_line(base + "size", size_text)) {
			continue;
		}

		const int level = std::atoi(level_text.c_str());
		const long long bytes = parse_cache_size(size_text);
		if (level == 1 && type_text == "Data") {
			info.l1d_bytes = bytes;
		}
		else if (level == 2) {
			info.l2_bytes = bytes;
			std::string shared_text;
			if (read_first_line(base + "shared_cpu_list", shared_text)) {
				info.l2_shared_cpus = parse_cpu_list_count(shared_text);
				l2_shared_found = true;
			}
		}
		else if (level == 3) {
			info.l3_bytes = std::max(info.l3_bytes, bytes);
		}
	}

	// If the shared_cpu_list of L2 cannot be read, use the number of hyper-thread siblings instead
	// (the two are equal on x86 with a per-core L2).
	if (!l2_shared_found) {
		std::string siblings;
		if (read_first_line("/sys/devices/system/cpu/cpu0/topology/thread_siblings_list", siblings)) {
			info.l2_shared_cpus = parse_cpu_list_count(siblings);
		}
	}

	// macOS (Apple Silicon): read the cache configuration from sysctl
	if (info.l1d_bytes <= 0) {
		long long l1 = sysctl_value("hw.perflevel0.l1dcachesize");
		if (l1 <= 0) {
			l1 = sysctl_value("hw.l1dcachesize");
		}
		info.l1d_bytes = l1;
	}
	if (info.l2_bytes <= 0) {
		long long l2 = sysctl_value("hw.perflevel0.l2cachesize");
		if (l2 <= 0) {
			l2 = sysctl_value("hw.l2cachesize");
		}
		info.l2_bytes = l2;
		// The L2 of Apple Silicon is shared by several cores within a cluster.
		const long long cpus_per_l2 = sysctl_value("hw.perflevel0.cpusperl2");
		if (cpus_per_l2 > 0) {
			info.l2_shared_cpus = static_cast<int>(cpus_per_l2);
		}
	}
	if (info.l3_bytes <= 0) {
		info.l3_bytes = sysctl_value("hw.l3cachesize");
	}

	return info;
}

inline const CpuInfo& cpu_info() {
	static const CpuInfo info = detect_cpu_info();
	return info;
}

inline int limited_threads(const int requested) {
	return std::max(1, std::min(requested, std::max(1, vblas_omp_detail::max_threads())));
}

// Upper limit of the thread count that the calling thread has set for the calls it makes
// (0: no limit). See ThreadCapGuard.
inline int& thread_cap() {
	static thread_local int cap = 0;
	return cap;
}

// While an object of this class lives, the routines of vcp/vblas that the calling thread calls
// use at most `cap` threads. A routine that alternates between a small step and a large product
// uses it to keep the team of the product at the size of the team of the small step: a team that
// grows and shrinks between consecutive parallel regions costs more than the product gains.
// An enclosing guard with a smaller limit stays in force.
class ThreadCapGuard {
public:
	explicit ThreadCapGuard(const int cap) : saved_(thread_cap()) {
		const int wanted = std::max(1, cap);
		thread_cap() = saved_ > 0 ? std::min(saved_, wanted) : wanted;
	}
	~ThreadCapGuard() {
		thread_cap() = saved_;
	}

private:
	ThreadCapGuard(const ThreadCapGuard&);
	ThreadCapGuard& operator=(const ThreadCapGuard&);
	int saved_;
};

// Number of threads that a routine may use at most:
// min(omp_get_max_threads() at the time of the call, VCP_RDBLAS_MAX_THREADS), and not more than
// the performance cores on a machine that mixes cores of different speed (not limited by them if
// their count cannot be read), and not more than the limit of a living ThreadCapGuard.
inline int usable_threads() {
	int threads = std::max(1, vblas_omp_detail::max_threads());
	const int performance = cpu_info().performance_cores;
	if (performance > 0) {
		threads = std::min(threads, performance);
	}
	const int cap = thread_cap();
	if (cap > 0) {
		threads = std::min(threads, cap);
	}
	return std::max(1, std::min(threads, static_cast<int>(VCP_RDBLAS_MAX_THREADS)));
}

// One thread while work < one_thread_work; otherwise floor(work / work_per_thread) + 1 threads,
// at most usable_threads().
inline int threads_for_work(const double work, const double one_thread_work, const double work_per_thread) {
	if (work < one_thread_work) {
		return 1;
	}
	const int usable = usable_threads();
	const double wanted = std::floor(work / work_per_thread) + 1.0;
	return wanted >= static_cast<double>(usable) ? usable : std::max(1, static_cast<int>(wanted));
}

// Number of threads for an operation of `flops` simple operations (copy, zero fill and so on)
inline int threads_for_copy(const double flops) {
	return threads_for_work(flops, FLOPS_ONE_THREAD, FLOPS_PER_THREAD);
}

inline int default_thread_count(const int m, const int n, const int k) {
	const double work = static_cast<double>(m) * static_cast<double>(n) * static_cast<double>(k);
	return threads_for_work(work, RMATMUL_ONE_THREAD_WORK, RMATMUL_WORK_PER_THREAD);
}

template<int MR, int NR>
inline Blocking sanitize_blocking(const Blocking& b) {
	Blocking r = b;
	r.mc = std::max(MR, round_up_to(r.mc, MR));
	r.kc = std::max(NR, round_up_to(r.kc, NR));
	r.nc_group = std::max(NR, round_up_to(r.nc_group, NR));
	r.column_tile = std::max(NR, round_up_to(r.column_tile, NR));
	r.column_tile = std::min(r.column_tile, r.nc_group);
	r.threads = limited_threads(r.threads);
	return r;
}

template<int MR, int NR>
inline Blocking cap_threads_for_work(Blocking b, const int m, const int k) {
	if (b.direct) {
		const int tasks = ceil_div(m, MR) * ceil_div(k, NR);
		b.threads = std::max(1, std::min(b.threads, std::max(1, tasks)));
		return b;
	}

	const int m_blocks = ceil_div(m, b.mc);
	const int column_blocks = ceil_div(std::min(k, b.nc_group), b.column_tile);
	const int tasks = b.mode == PARALLEL_2D ? m_blocks * std::max(1, column_blocks) : m_blocks;
	b.threads = std::max(1, std::min(b.threads, std::max(1, tasks)));
	return b;
}

template<int MR>
inline Blocking adjust_mc_for_m_only(Blocking b, const int m) {
	if (b.mode != PARALLEL_M_ONLY || b.threads <= 1 || m <= 0) {
		return b;
	}

	const int initial_blocks = ceil_div(m, b.mc);
	if (initial_blocks < b.threads) {
		const int raw = m / b.threads;
		const int mc_up = std::max(MR, round_up_to(raw == 0 ? MR : raw, MR));
		if (ceil_div(m, mc_up) >= b.threads) {
			b.mc = mc_up;
		}
		else {
			const int rounded_down = (raw / MR) * MR;
			b.mc = std::max(MR, rounded_down > 0 ? rounded_down : MR);
		}
	}

	const int blocks = ceil_div(m, b.mc);
	const int max_load = ceil_div(blocks, b.threads);
	const double current_eff = static_cast<double>(blocks) / (static_cast<double>(max_load) * b.threads);
	if (current_eff >= 0.90) {
		return b;
	}

	const int base_mc = b.mc;
	const int min_mc = std::max(MR, round_up_to(base_mc * 3 / 4, MR));
	int best_mc = base_mc;
	double best_eff = current_eff;

	for (int mc = base_mc; mc >= min_mc; mc -= MR) {
		const int ic = ceil_div(m, mc);
		if (ic < b.threads) {
			break;
		}
		const int load = ceil_div(ic, b.threads);
		const double eff = static_cast<double>(ic) / (static_cast<double>(load) * b.threads);
		if (eff > best_eff) {
			best_eff = eff;
			best_mc = mc;
			if (eff >= 0.99) {
				break;
			}
		}
	}

	b.mc = best_mc;
	return b;
}

template<int MR, int NR>
inline Blocking finish_blocking(Blocking b, const int m, const int k) {
	b = sanitize_blocking<MR, NR>(b);
	b = adjust_mc_for_m_only<MR>(b, m);
	b = cap_threads_for_work<MR, NR>(b, m, k);
	return sanitize_blocking<MR, NR>(b);
}

// Choose kc so that a B micro-panel (kc*NR) fits in about 1/2 of L1d.
// The larger kc is, the fewer the accumulation passes into C (n/kc) and the fewer the memory round trips of C.
// If L1d cannot be detected, fall back to the fixed value FALLBACK_KC.
inline int cache_based_kc(const CpuInfo& info, const int nr) {
	if (info.l1d_bytes <= 0) {
		return clamp_rounded_block(FALLBACK_KC, 64, 512, nr);
	}
	const long long budget = info.l1d_bytes / 2LL;
	const long long per_k = static_cast<long long>(nr) * MATRIX_BYTES;
	return clamp_rounded_block(static_cast<int>(budget / per_k), 64, 512, nr);
}

// Choose mc so that a packed A block (mc*kc) fits in about 1/2 of L2
// (the rest is left for the B column tile and the part of C that passes through).
// If L2 cannot be detected, fall back to the fixed value FALLBACK_MC.
inline int cache_based_mc(const CpuInfo& info, const int kc, const int mr) {
	if (info.l2_bytes <= 0) {
		return clamp_rounded_block(FALLBACK_MC, mr, 1024, mr);
	}
	// In a configuration where several CPUs share an L2 (hyper-threads, or the
	// cluster-shared L2 of Apple Silicon), divide the budget by the number of sharing CPUs.
	const long long budget_doubles = info.l2_bytes / 2LL / MATRIX_BYTES / std::max(1, info.l2_shared_cpus);
	return clamp_rounded_block(static_cast<int>(budget_doubles / kc), mr, 1024, mr);
}

// Choose the B column tile (kc*column_tile) so that it fits in about 1/4 of L2.
// The lower bound is NR*8 so that the number of passes over B does not grow too large for a tall matrix.
// If L2 cannot be detected, fall back to the fixed value FALLBACK_COLUMN_TILE.
inline int cache_based_column_tile(const CpuInfo& info, const int kc, const int nr) {
	if (info.l2_bytes <= 0) {
		return clamp_rounded_block(FALLBACK_COLUMN_TILE, nr * 8, 512, nr);
	}
	const long long budget_doubles = info.l2_bytes / 4LL / MATRIX_BYTES;
	return clamp_rounded_block(static_cast<int>(budget_doubles / kc), nr * 8, 512, nr);
}

// Choose the packed B group (kc*nc_group, shared by all threads) so that it fits in about 1/2 of
// the outermost cache. The packed A blocks of all threads (threads*mc*kc) occupy the same
// cache, so that amount is removed from the budget.
// In a configuration without L3 (Apple Silicon and so on), the total of L2 is used instead, and
// if neither can be detected, fall back to the fixed value FALLBACK_NC_GROUP.
inline int cache_based_nc_group(const CpuInfo& info, const int kc, const int mc, const int column_tile, const int threads, const int nr) {
	long long outer = info.l3_bytes;
	if (outer <= 0) {
		outer = info.l2_bytes;
	}
	if (outer <= 0) {
		return clamp_rounded_block(std::max(column_tile, FALLBACK_NC_GROUP), 128, 8192, nr);
	}
	const long long budget_doubles = outer / 2LL / MATRIX_BYTES;
	const long long active_a = static_cast<long long>(std::max(1, threads)) * mc * kc;
	const long long raw = budget_doubles > active_a ? (budget_doubles - active_a) / kc : FALLBACK_NC_GROUP;
	const long long lifted = std::max(static_cast<long long>(column_tile), raw);
	return clamp_rounded_block(static_cast<int>(std::min(lifted, 8192LL)), 128, 8192, nr);
}

inline bool use_direct_path(const int m, const int n, const int k) {
	const double work = static_cast<double>(m) * static_cast<double>(n) * static_cast<double>(k);
	if (work <= 5.0e6) {
		return true;
	}
	if (k <= 64 && m <= 8192 && n <= 8192) {
		return true;
	}
	return static_cast<double>(m) * static_cast<double>(n) <= 65536.0 && n <= 1024;
}

template<int MR, int NR>
inline Blocking select_blocking(const int m, const int n, const int k) {
	const CpuInfo& info = cpu_info();
	const int threads = default_thread_count(m, n, k);

	if (use_direct_path(m, n, k)) {
		return finish_blocking<MR, NR>(Blocking{MR, std::max(NR, n), std::max(NR, k), NR, threads, PARALLEL_2D, true}, m, k);
	}

	// Derive the block sizes only from the cache sizes and the number of threads (no environment-specific branches).
	const int kc = cache_based_kc(info, NR);
	const int mc = cache_based_mc(info, kc, MR);
	const int column_tile = cache_based_column_tile(info, kc, NR);
	const int nc_group = cache_based_nc_group(info, kc, mc, column_tile, threads, NR);

	// If the number of blocks in the m direction is at least the number of threads, parallelization in the m direction alone balances the load.
	const ParallelMode mode = ceil_div(m, std::max(MR, mc)) >= std::max(1, threads) ? PARALLEL_M_ONLY : PARALLEL_2D;
	return finish_blocking<MR, NR>(Blocking{mc, kc, nc_group, column_tile, threads, mode, false}, m, k);
}

inline void set_rounding_mode(const int rounding) {
	std::fesetround(rounding);
}

inline int get_rounding_mode() {
#if defined(KV_FASTROUND) && (defined(_WIN32) || defined(_WIN64) || defined(__i386__) || defined(__x86_64__))
	const unsigned int rc = (_mm_getcsr() >> 13) & 3u;
	if (rc == 1u) {
		return FE_DOWNWARD;
	}
	if (rc == 2u) {
		return FE_UPWARD;
	}
	if (rc == 3u) {
		return FE_TOWARDZERO;
	}
	return FE_TONEAREST;
#elif defined(KV_FASTROUND) && defined(__aarch64__)
	unsigned long long fpcr;
	asm volatile ("mrs %0, fpcr" : "=r" (fpcr));
	const unsigned int rc = static_cast<unsigned int>((fpcr >> 22) & 3u);
	if (rc == 1u) {
		return FE_UPWARD;
	}
	if (rc == 2u) {
		return FE_DOWNWARD;
	}
	if (rc == 3u) {
		return FE_TOWARDZERO;
	}
	return FE_TONEAREST;
#elif defined(KV_FASTROUND) && defined(__arm__)
	unsigned int fpscr;
	asm volatile ("vmrs %0, fpscr" : "=r" (fpscr));
	const unsigned int rc = (fpscr >> 22) & 3u;
	if (rc == 1u) {
		return FE_UPWARD;
	}
	if (rc == 2u) {
		return FE_DOWNWARD;
	}
	if (rc == 3u) {
		return FE_TOWARDZERO;
	}
	return FE_TONEAREST;
#else
	return std::fegetround();
#endif
}

inline void reset_rounding_mode(const int rounding) {
	std::fesetround(rounding);
}

// Pack an A block (mb x pb) into a contiguous layout in units of micro-panels of MR rows.
// layout: packed[(ir/MR)*(MR*pb) + p*MR + i]
// This lets the kernel read A with fully contiguous loads of stride MR and
// avoids L1 set conflicts caused by a large leading dimension. The leftover rows are zero-padded.
template<int MR>
inline void pack_a_micro(
	const int m,
	const int mb,
	const int pb,
	const double* A,
	double* packed
) {
	const int full_panels = mb / MR;
	for (int q = 0; q < full_panels; q++) {
		double* dst = packed + static_cast<std::size_t>(q) * MR * pb;
		const double* src = A + static_cast<std::size_t>(q) * MR;
		for (int p = 0; p < pb; p++) {
			const double* s = src + static_cast<std::size_t>(m) * p;
			double* d = dst + static_cast<std::size_t>(p) * MR;
			for (int i = 0; i < MR; i++) {
				d[i] = s[i];
			}
		}
	}

	const int ir = full_panels * MR;
	const int rows = mb - ir;
	if (rows > 0) {
		double* dst = packed + static_cast<std::size_t>(full_panels) * MR * pb;
		const double* src = A + ir;
		for (int p = 0; p < pb; p++) {
			const double* s = src + static_cast<std::size_t>(m) * p;
			double* d = dst + static_cast<std::size_t>(p) * MR;
			for (int i = 0; i < rows; i++) {
				d[i] = s[i];
			}
			for (int i = rows; i < MR; i++) {
				d[i] = 0.0;
			}
		}
	}
}

// Pack a B panel (pb x nb) into a contiguous layout in units of micro-panels of NR columns.
// layout: packed[(jr/NR)*(pb*NR) + p*NR + j]
// This lets the kernel read B as a single contiguous stream of stride NR. The leftover columns are zero-padded.
// Only the micro-panels jp_begin <= jp < jp_end (out of ceil_div(nb, NR)) are packed, so that the
// panels can be shared among threads; the function contains no OpenMP construct.
template<int NR>
inline void pack_b_micro_range(
	const int n,
	const int pb,
	const int nb,
	const double* B,
	double* packed,
	const int jp_begin,
	const int jp_end
) {
	for (int jp = jp_begin; jp < jp_end; jp++) {
		const int jr = jp * NR;
		const int cols = std::min(NR, nb - jr);
		double* dst = packed + static_cast<std::size_t>(jp) * pb * NR;
		const double* src = B + static_cast<std::size_t>(n) * jr;
		if (cols == NR) {
			for (int p = 0; p < pb; p++) {
				double* d = dst + static_cast<std::size_t>(p) * NR;
				for (int j = 0; j < NR; j++) {
					d[j] = src[p + static_cast<std::size_t>(n) * j];
				}
			}
		}
		else {
			for (int p = 0; p < pb; p++) {
				double* d = dst + static_cast<std::size_t>(p) * NR;
				for (int j = 0; j < cols; j++) {
					d[j] = src[p + static_cast<std::size_t>(n) * j];
				}
				for (int j = cols; j < NR; j++) {
					d[j] = 0.0;
				}
			}
		}
	}
}

} // namespace vblas_rmatmul_common_detail

#endif // VBLAS_RMATMUL_COMMON_HPP
