#include <bits/stdc++.h>

// 存在意義が謎なので削除予定
namespace cho {
template <typename S = long long, int K = 1> struct cumulative_sum {
	static_assert(K >= 1, "K must be >= 1");
	static constexpr auto _C() {
		std::array<std::array<long long, K + 1>, K + 1> res = {};
		for (int i = 0; i <= K; i++) {
			res[i][0] = 1;
			for (int j = 1; j <= i; j++) {
				res[i][j] = res[i - 1][j - 1] + res[i - 1][j];
			}
		}
		return res;
	}
	static constexpr std::array<std::array<long long, K + 1>, K + 1> C = _C();
	int n;
	std::vector<S> v;
	cumulative_sum(int _n) : n(_n), v(_n) {};
	template <typename T> cumulative_sum(std::vector<T> t) : n(t.size()), v(n) {
		for (int i = 0; i < n; i++) {
			for (int j = 0; j <= std::min(K, n - i - 1); j++) {
				if (j & 1) v[i + j] -= C[K][j] * t[i];
				else v[i + j] += C[K][j] * t[i];
			}
		}
	};
	// [l, r) : v_i += a + b*i + c*i^2 + ...
	template <class... Args> void apply(int l, int r, const Args&... args) {
		static_assert(sizeof...(args) == K, "Args mismatch");
		assert(0 <= l && l < r && r <= n);
		const std::array<S, K> coef = {static_cast<S>(args)...};
		auto f = [&](int x) -> S {
			S res = 0, pw = 1;
			for (int i = 0; i < K; i++) {
				res += coef[i] * pw;
				pw *= x;
			}
			return res;
		};
		auto apply_boundary = [&](int x, int sign) {
			for (int j = 0; j < std::min(K, n - x); j++) {
				S val = 0;
				for (int m = 0; m <= j; m++) {
					if (m & 1) val -= C[K][m] * f(x + j - m);
					else val += C[K][m] * f(x + j - m);
				}
				v[x + j] += sign * val;
			}
		};
		apply_boundary(l, 1);
		apply_boundary(r, -1);
	}
	void add(int i, const S& x) {
		assert(0 <= i && i < n);
		for (int j = 0; j <= std::min(K, n - i - 1); j++) {
			if (j & 1) v[i + j] -= C[K][j] * x;
			else v[i + j] += C[K][j] * x;
		}
	}
	void build() {
		for (int k = 0; k < K; k++) {
			for (int i = 1; i < n; i++) v[i] += v[i - 1];
		}
		v.push_back(0);
		// suffix累積和
		for (int i = n; i > 0; i--) v[i - 1] += v[i];
	}
	std::vector<S> raw() const {
		std::vector<S> res(n);
		for (int i = 0; i < n; i++) res[i] = v[i] - v[i + 1];
		return res;
	}
	S operator[](int i) const {
		assert(0 <= i && i < n);
		return v[i] - v[i + 1];
	}
	S prod(int l, int r) const {
		assert(0 <= l && l < r && r <= n);
		return v[l] - v[r];
	}
};
}  // namespace cho
