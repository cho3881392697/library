#include <bits/stdc++.h>

namespace cho {
struct Binomial {
	static constexpr int MOD = 998244353;
	static constexpr int MAX_N = 2e6 + 10;
	std::array<long long, MAX_N> fac, invfac, inv;
	Binomial() : fac(), invfac(), inv() {
		fac[0] = fac[1] = 1;
		invfac[0] = invfac[1] = 1;
		inv[1] = 1;
		for (int i = 2; i < MAX_N; i++) {
			fac[i] = fac[i - 1] * i % MOD;
			inv[i] = MOD - inv[MOD % i] * (MOD / i) % MOD;
			invfac[i] = invfac[i - 1] * inv[i] % MOD;
		}
	}
	long long P(int n, int k) const {
		if (!(0 <= k && k <= n)) return 0;
		return fac[n] * invfac[n - k] % MOD;
	}
	long long C(int n, int k) const {
		if (!(0 <= k && k <= n)) return 0;
		return fac[n] * invfac[k] % MOD * invfac[n - k] % MOD;
	}
	long long H(int n, int k) const {
		if (n < 0 || k < 0) return 0;
		return k == 0 ? 1 : C(n + k - 1, k);
	}
} const bn;
}  // namespace cho
