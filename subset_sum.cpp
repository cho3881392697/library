#include <bits/stdc++.h>

// 負数を含む場合は a[i] を abs(a[i]) に置き換え、
// 目標値から負の要素の総和を引く。
// 復元時は元が負の要素の選択状態を反転する。

namespace cho {
// dp[x] は最後に使った元の添字。未到達はa.size()、dp[0] は -1。
// 時間 O(N + S), 空間 O(S + 1)
std::vector<int> subset_sum(const std::vector<int>& a) {
	int n = a.size(), len = 0;
	for (int x : a) {
		assert(x >= 0);
		len += x;
	}
	std::vector<int> dp(len + 1, n), bf{0}, af;
	dp[0] = -1;
	int m = 0, pr = 0;
	for (int i = 0; i < n; i++) {
		if (a[i] == 0) continue;
		af.clear();
		for (int p : bf) {
			for (int x : {p + pr, m + a[i] - p}) {
				while (a[i] <= x && x <= m + a[i] && dp[x] >= n &&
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

std::vector<int> subset_sum_restore(const std::vector<int>& a,
									const std::vector<int>& dp,
									int t) {
	if (t < 0 || t >= (int)dp.size() || dp[t] >= (int)a.size()) return {};
	std::vector<int> ids;
	while (t > 0) {
		ids.push_back(dp[t]);
		t -= a[dp[t]];
	}
	return ids;
}
}  // namespace cho

namespace cho {
// N = a.size()、D は重みの種類数。
// 時間 O(N log N + t + D (t+1)/64)、空間 O(M + t + 1)。
std::vector<int> subset_sum_bitset(const std::vector<int>& a, int t) {
	int n = a.size();
	std::vector<int> ord;
	for (int i = 0; i < n; i++) {
		assert(a[i] >= 0);
		if (0 < a[i] && a[i] <= t) ord.push_back(i);
	}
	std::sort(ord.begin(), ord.end(), [&](int i, int j) {
		return a[i] < a[j];
	});
	std::vector<int> dp(t + 1, n);
	std::vector<unsigned long long> bits(t / 64 + 1);
	dp[0] = -1;
	bits[0] = 1;
	bits.back() |= ~1ULL << (t % 64);
	int last = t / 64;
	for (int l = 0, r; l < (int)ord.size(); l = r) {
		int w = a[ord[l]];
		r = l + 1;
		while (r < (int)ord.size() && a[ord[r]] == w) r++;
		int q = w / 64, rem = w % 64;
		while (q <= last && bits[last] == ~0ULL) last--;
		if (q > last) break;
		auto fresh = [&](int i) {
			auto x = bits[i - q] << rem;
			if (rem) x |= bits[i - q - 1] >> (64 - rem);
			return x & ~bits[i];
		};
		auto update = [&](int i, unsigned long long f) {
			for (; f; f &= f - 1) {
				int x = 64 * i + std::countr_zero(f);
				for (int j = l; j < r && x <= t && dp[x] == n; j++) {
					dp[x] = ord[j];
					bits[x / 64] |= 1ULL << (x % 64);
					x += w;
				}
			}
		};
		int i = last;
		constexpr int B = 16;
		for (; i - q >= B; i -= B) {
			unsigned long long any = 0;
			for (int j = 0; j < B; j++) any |= fresh(i - j);
			if (!any) continue;
			for (int j = 0; j < B; j++) update(i - j, fresh(i - j));
		}
		for (; i > q; i--) update(i, fresh(i));
		update(q, (bits[0] << rem) & ~bits[q]);
	}
	return dp;
}
}  // namespace cho

namespace cho {
// a[l, r) の全ての部分集合について (和, mask) を和の昇順に返す。
// mask の第 i ビットは a[i] の選択に対応する。
template <class T> std::vector<std::pair<T, long long>>
subset_sum_enumerate(const std::vector<T>& a, int l, int r) {
	assert(0 <= l && l <= r && r <= (int)a.size() && r <= 60);
	std::vector<std::pair<T, long long>> res{{0, 0}};
	for (int i = l; i < r; i++) {
		std::vector<std::pair<T, long long>> tmp;
		tmp.reserve(2 * res.size());
		auto itr = res.begin();
		for (auto [s, mask] : res) {
			while (itr != res.end() && itr->first <= s + a[i])
				tmp.push_back(*itr++);
			tmp.push_back({s + a[i], mask | (1LL << i)});
		}
		tmp.insert(tmp.end(), itr, res.end());
		swap(res, tmp);
	}
	return res;
}
}  // namespace cho

namespace cho {
// 非負整数列の部分和 0..t の個数。同じ値でも添字で区別する。
// 時間 O(N + t log t), 空間 O(t+1)。t は法未満で NTT 可能な範囲。
template <class FPS> FPS subset_sum_count(const std::vector<int>& a, int t) {
	std::vector<int> freq(t + 1);
	for (int x : a) {
		assert(x >= 0);
		if (x <= t) freq[x]++;
	}
	FPS f(t);
	for (int w = 1; w <= t; w++) {
		if (!freq[w]) continue;
		auto v = (long long)w * freq[w];
		for (int i = w; i <= t; i += w) {
			f[i - 1] += v;
			v = -v;
		}
	}
	return f.integral().exp() * ((typename FPS::value_type)2).pow(freq[0]);
}
}  // namespace cho
