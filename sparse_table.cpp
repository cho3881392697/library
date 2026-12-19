#include <bits/stdc++.h>

namespace cho {
template <class S, auto op> struct sparse_table {
	int n;
	std::vector<std::vector<S>> st;
	sparse_table() {};
	sparse_table(const std::vector<S>& dat) : n(dat.size()), st{dat} {
		for (int b = 1; 2 * b < n; b *= 2) {
			int m = n - 2 * b + 1;
			auto& v = st.emplace_back(m);
			const auto& bf = st[st.size() - 2];
			for (int i = 0; i < m; i++) v[i] = op(bf[i], bf[i + b]);
		}
	}
	S prod(int l, int r) const {
		assert(0 <= l && l < r && r <= n);
		if (l + 1 == r) return st[0][l];
		int k = std::bit_width(1U * (r - l - 1)) - 1;
		return op(st[k][l], st[k][r - (1 << k)]);
	}
};

template <class S> using max_sparse_table = sparse_table<S, std::ranges::max>;
template <class S> using min_sparse_table = sparse_table<S, std::ranges::min>;
}  // namespace cho
