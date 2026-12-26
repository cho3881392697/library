#include <bits/stdc++.h>

namespace cho {
// 非負整数列の部分和 0..S の到達可否
// dp[x] は最後に使った元の添字。未到達は n = a.size()、dp[0] は -1。
// 時間 O(N + S), 空間 O(S + 1)
// https://codeforces.com/blog/entry/160077
std::vector<int> subset_sum(const std::vector<int>& a) {
	int n = a.size(), len = 0;
	for (int x : a) {
		assert(x >= 0);
		len += x;
	}
	std::vector<int> dp(len + 1, n), bf{0}, af;
	dp[0] = -1;
	int m = 0, pr = 0;
	for (int i = 0; i < n; ++i) {
		if (a[i] == 0) continue;
		af.clear();
		for (int p : bf) {
			for (int x : {p + pr, m + a[i] - p}) {
				while (a[i] <= x && x <= m + a[i] && dp[x] == n &&
					   dp[x - a[i]] < i) {
					dp[x] = i;
					af.push_back(x);
					x += pr;
				}
			}
		}
		swap(af, bf);
		m += a[i], pr = a[i];
	}
	return dp;
}

// a は dp を計算したときの配列。元の添字を遡った順に返す。O(選んだ個数 + 1)
// 解なしと和 0 はともに空列。到達判定には dp[t] != (int)a.size() を使う。
std::vector<int> subset_sum_restore(const std::vector<int>& a,
									const std::vector<int>& dp,
									int t) {
	if (t < 0 || t >= (int)dp.size() || dp[t] == (int)a.size()) return {};
	std::vector<int> ids;
	while (t > 0) {
		ids.push_back(dp[t]);
		t -= a[dp[t]];
	}
	return ids;
}

std::vector<int> subset_sum_restore(const std::vector<int>& a, int t) {
	return subset_sum_restore(a, subset_sum(a), t);
}
}  // namespace cho

namespace cho {
// 非負整数列の部分和 0..t の到達可否。K は圧縮後の要素数。
// 時間 O(N + t + K ceil((t+1)/64)), 空間 O(t+1)
// https://github.com/potato167/po167_library/blob/main/no_test/subset_1.hpp
namespace detail {
std::vector<unsigned long long> subset_sum_bitset_impl(
	const std::vector<int>& a,
	int t,
	std::vector<int>* parent) {
	assert(t >= 0);
	std::vector<int> freq(t + 1);
	for (int x : a) {
		assert(x >= 0);
		if (0 < x && x <= t) ++freq[x];
	}
	if (parent) parent->assign(t + 1, 0);
	std::vector<unsigned long long> bits(t / 64 + 1);
	bits[0] = 1;
	for (int w = 1; w <= t; ++w) {
		if (!freq[w]) continue;
		// 1 個か 2 個を残し、残りを 2 個ずつまとめる。
		int pairs = (freq[w] - 1) / 2;
		if (w <= t / 2) freq[2 * w] += pairs;
		int q = w / 64, r = w % 64;
		for (int k = freq[w] - 2 * pairs; k > 0; --k) {
			for (int i = t / 64; i >= q; --i) {
				auto shifted = bits[i - q] << r;
				if (r && i > q) shifted |= bits[i - q - 1] >> (64 - r);
				if (parent) {
					// 各和について初めて立ったビットだけを記録する。
					auto fresh = shifted & ~bits[i];
					while (fresh) {
						int x = 64 * i + __builtin_ctzll(fresh);
						if (x <= t) (*parent)[x] = w;
						fresh &= fresh - 1;
					}
				}
				bits[i] |= shifted;
			}
		}
	}
	return bits;
}
}  // namespace detail

std::vector<bool> subset_sum_bitset(const std::vector<int>& a, int t) {
	auto bits = detail::subset_sum_bitset_impl(a, t, nullptr);
	std::vector<bool> ans(t + 1);
	for (int i = 0; i <= t; ++i) ans[i] = (bits[i / 64] >> (i % 64)) & 1;
	return ans;
}

// dp[x] は最後に使った圧縮後の重み。未到達は 0、dp[0] は -1。
// dp[x] != 0 で到達判定できる。時間・空間計算量は判定版と同じ。
std::vector<int> subset_sum_bitset_dp(const std::vector<int>& a, int t) {
	std::vector<int> dp;
	detail::subset_sum_bitset_impl(a, t, &dp);
	dp[0] = -1;
	return dp;
}

// 元の添字を昇順で返す。解なしと和 0 は空列。時間 O(N + t)、空間 O(t+1)。
std::vector<int> subset_sum_bitset_restore(const std::vector<int>& a,
										   const std::vector<int>& dp,
										   int t) {
	if (t <= 0 || t >= (int)dp.size() || !dp[t]) return {};
	std::vector<int> need(t + 1);
	for (int x = t; x > 0; x -= dp[x]) ++need[dp[x]];

	// 同じ重みの要素は交換可能。元の要素で足りない分だけ圧縮を逆に辿る。
	std::vector<int> original(t + 1);
	for (int w : a)
		if (w <= t) ++original[w];
	for (int w = t; w > 0; --w) {
		if (need[w] <= original[w]) continue;
		assert(w % 2 == 0);
		need[w / 2] += 2 * (need[w] - original[w]);
		need[w] = original[w];
	}

	std::vector<int> ids;
	for (int i = 0; i < (int)a.size(); ++i) {
		if (a[i] <= t && need[a[i]]) {
			--need[a[i]];
			ids.push_back(i);
		}
	}
	return ids;
}

std::vector<int> subset_sum_bitset_restore(const std::vector<int>& a, int t) {
	if (t <= 0) return {};
	return subset_sum_bitset_restore(a, subset_sum_bitset_dp(a, t), t);
}
}  // namespace cho

namespace cho {
// 左右それぞれの (部分和, 元の添字のビットマスク) を和の昇順に保持する。
using subset_sum_mitm_list = std::vector<std::pair<long long, long long>>;
using subset_sum_mitm_table =
	std::pair<subset_sum_mitm_list, subset_sum_mitm_list>;

// N < 64, 負数可、全ての部分和が long long に収まること。
// 時間・空間 O(2^(N/2))
// https://github.com/potato167/po167_library/blob/main/no_test/subset_2.hpp
template <class T>
subset_sum_mitm_table subset_sum_mitm(const std::vector<T>& a) {
	assert(a.size() < 64);
	int n = a.size(), mid = n / 2;
	auto enumerate = [&](int l, int r) {
		subset_sum_mitm_list sums{{0, 0}};
		for (int i = l; i < r; ++i) {
			// 選ばない列と選ぶ列はともに昇順なので線形マージできる。
			long long w = a[i];
			subset_sum_mitm_list merged;
			merged.reserve(2 * sums.size());
			auto it = sums.begin();
			for (auto [s, mask] : sums) {
				while (it != sums.end() && it->first <= s + w)
					merged.push_back(*it++);
				merged.emplace_back(s + w, mask | (1LL << i));
			}
			merged.insert(merged.end(), it, sums.end());
			sums.swap(merged);
		}
		return sums;
	};
	return {enumerate(0, mid), enumerate(mid, n)};
}

// 目標値ごとに O(2^(N/2)) で解のマスクを返す。解なしは -1。
long long subset_sum_mitm(const subset_sum_mitm_table& dp, long long target) {
	const auto& [left, right] = dp;
	auto j = right.rbegin();
	for (auto [s, mask] : left) {
		while (j != right.rend() && s + j->first > target) ++j;
		if (j == right.rend()) break;
		if (s + j->first == target) return mask | j->second;
	}
	return -1;
}

template <class T>
long long subset_sum_mitm(const std::vector<T>& a, long long target) {
	return subset_sum_mitm(subset_sum_mitm(a), target);
}

// 判定済みのマスクから元の添字を昇順で返す。解なしと空集合は空列。
std::vector<int> subset_sum_mitm_restore(long long mask) {
	std::vector<int> ids;
	while (mask > 0) {
		ids.push_back(__builtin_ctzll(mask));
		mask &= mask - 1;
	}
	return ids;
}

std::vector<int> subset_sum_mitm_restore(const subset_sum_mitm_table& dp,
										 long long target) {
	if (target == 0) return {};
	return subset_sum_mitm_restore(subset_sum_mitm(dp, target));
}

template <class T>
std::vector<int> subset_sum_mitm_restore(const std::vector<T>& a,
										 long long target) {
	if (target == 0) return {};
	return subset_sum_mitm_restore(subset_sum_mitm(a, target));
}
}  // namespace cho

#include "fps.cpp"

namespace cho {
// 非負整数列の部分和 0..t の個数。同じ値でも添字で区別する。
// 時間 O(N + t log t), 空間 O(t+1)。t < Mint::mod() かつ NTT 可能な範囲。
template <class Mint = atcoder::modint998244353>
std::vector<Mint> subset_sum_count(const std::vector<int>& a, int t) {
	assert(0 <= t && t < Mint::mod());
	std::vector<int> freq(t + 1);
	for (int x : a) {
		assert(x >= 0);
		if (x <= t) ++freq[x];
	}
	// log(1 + z^w) の k*w 次の係数は (-1)^(k+1) / k。
	cho::FPS<Mint> f(t + 1);
	std::vector<Mint> inv(t + 1);
	if (t) inv[1] = 1;
	for (int k = 2; k <= t; ++k)
		inv[k] = -Mint(Mint::mod() / k) * inv[Mint::mod() % k];
	for (int w = 1; w <= t; ++w) {
		if (!freq[w]) continue;
		for (int k = 1; k <= t / w; ++k)
			f[k * w] += Mint(freq[w]) * (k & 1 ? inv[k] : -inv[k]);
	}
	auto ans = f.exp(t + 1);
	ans *= Mint(2).pow(freq[0]);
	return ans;
}
}  // namespace cho
