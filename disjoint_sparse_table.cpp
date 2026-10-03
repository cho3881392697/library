#include <bits/stdc++.h>

namespace cho {
template <class S, auto op> struct disjoint_sparse_table {
	static_assert(std::is_convertible_v<decltype(op), std::function<S(S, S)>>,
				  "op must work as S(S, S)");
	std::vector<std::vector<S>> st;
	int n;
	disjoint_sparse_table() {};
	disjoint_sparse_table(const std::vector<S>& dat) {
		n = dat.size();
		int lg = std::max(1, std::bit_width(1U * (n - 1)));
		st.resize(lg);
		st[0] = dat;
		for (int i = 1; i < lg; i++) {
			st[i] = dat;
			int b = 1 << i;
			for (int a = b; a <= n; a += 2 * b) {
				int l = a - b, r = std::min(n, a + b);
				for (int j = a - 1; j > l; j--)
					st[i][j - 1] = op(st[i][j - 1], st[i][j]);
				for (int j = a; j < r - 1; j++)
					st[i][j + 1] = op(st[i][j], st[i][j + 1]);
			}
		}
	}
	S prod(int l, int r) const {
		assert(0 <= l && l < r && r <= n);
		if (l + 1 == r) return st[0][l];
		int k = std::bit_width(1U * (l ^ (r - 1))) - 1;
		return op(st[k][l], st[k][r - 1]);
	}
};
}  // namespace cho
