#include <bits/stdc++.h>
#include <atcoder/convolution>

namespace cho {

template <typename T>
std::vector<T> arbitrary_convolution(const std::vector<T>& a,
									 const std::vector<T>& b) {
	int n = a.size(), m = b.size();
	if (n == 0 || m == 0) return {};
	static constexpr long long MOD1 = 754974721;  // 2^24
	static constexpr long long MOD2 = 167772161;  // 2^25
	static constexpr long long MOD3 = 469762049;  // 2^26
	static constexpr long long M2M3 = MOD2 * MOD3;

	static constexpr long long ii3 =
		atcoder::internal::inv_gcd(MOD2, MOD3).second;
	static constexpr long long i1 =
		atcoder::internal::inv_gcd(M2M3, MOD1).second;

	static constexpr int MAX_AB_BIT = 24;
	assert(n + m - 1 <= (1 << MAX_AB_BIT));

	std::vector<int> a2(n), b2(m);
	for (int i = 0; i < n; i++) a2[i] = a[i].val();
	for (int i = 0; i < m; i++) b2[i] = b[i].val();

	auto c1 = atcoder::convolution<MOD1>(a2, b2);
	auto c2 = atcoder::convolution<MOD2>(a2, b2);
	auto c3 = atcoder::convolution<MOD3>(a2, b2);

	std::vector<T> c(n + m - 1);
	for (int i = 0; i < n + m - 1; i++) {
		long long x = c2[i];
		long long y = ((c3[i] + MOD3 - x) * ii3) % MOD3;
		long long z =
			((c1[i] + (MOD1 - x) + (MOD1 - y) * MOD2) % MOD1 * i1) % MOD1;
		c[i] = x + T(y) * MOD2 + T(z) * M2M3;
	}
	return c;
}

// template <typename T>
// using FPS = FormalPowerSeries<T, arbitrary_convolution<T>>;

}  // namespace cho
