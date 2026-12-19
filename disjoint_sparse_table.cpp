#include <bits/stdc++.h>

namespace cho {
template <class S, auto op> struct disjoint_sparse_table {
	int n;
	std::vector<std::vector<S>> st;
	disjoint_sparse_table() {};
	disjoint_sparse_table(const std::vector<S>& dat) : n(dat.size()), st{dat} {
		for (int b = 2; b < n; b *= 2) {
			auto& v = st.emplace_back(dat);
			for (int a = b; a < n; a += 2 * b) {
				int l = a - b, r = std::min(n, a + b);
				for (int i = a - 1; i > l; i--) v[i - 1] = op(v[i - 1], v[i]);
				for (int i = a; i < r - 1; i++) v[i + 1] = op(v[i], v[i + 1]);
			}
		}
	}
	S prod(int l, int r) const {
		assert(0 <= l && l < r && r <= n);
		if (l == --r) return st[0][l];
		int k = std::bit_width(1U * (l ^ r)) - 1;
		return op(st[k][l], st[k][r]);
	}
};
}  // namespace cho
