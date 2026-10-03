#include <bits/stdc++.h>

namespace cho {
template <class S, auto op> struct sparse_table {
	static_assert(std::is_convertible_v<decltype(op), std::function<S(S, S)>>,
				  "op must work as S(S, S)");
	std::vector<std::vector<S>> st;
	int n;
	sparse_table() {};
	sparse_table(const std::vector<S>& dat) {
		n = dat.size();
		int lg = std::max(1, std::bit_width(1U * (n - 1)));
		st.resize(lg);
		st[0] = dat;
		for (int i = 0; i < lg - 1; i++) {
			int m = st[i].size() - (1 << i);
			st[i + 1].resize(m);
			for (int j = 0; j < m; j++) {
				st[i + 1][j] = op(st[i][j], st[i][j + (1 << i)]);
			}
		}
	}
	S prod(int l, int r) const {
		assert(0 <= l && l < r && r <= n);
		if (l + 1 == r) return st[0][l];
		int k = std::bit_width(1U * (r - l - 1)) - 1;
		return op(st[k][l], st[k][r - (1 << k)]);
	}
};

template <class S> auto get_max_sparse_table(const std::vector<S>& v) {
	return sparse_table<S, [](const S& a, const S& b) {
		return a < b ? b : a;
	}>(v);
}
template <class S> auto get_min_sparse_table(const std::vector<S>& v) {
	return sparse_table<S, [](const S& a, const S& b) {
		return a > b ? b : a;
	}>(v);
}
}  // namespace cho
