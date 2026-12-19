#include <bits/stdc++.h>

namespace cho {
template <bool ROOT_IS_MAX = false>
struct cartesian_tree {
	const int n;
	std::vector<std::array<int, 2>> range, clr;
	std::vector<int> par;
	std::vector<int> order;
	int root;
	template <typename T> cartesian_tree(const std::vector<T>& v)
		: n(v.size()),
		  range(n, {-1, -1}),
		  clr(n, {-1, -1}),
		  par(n, -1),
		  root(-1) {
		auto comp = [&](int i, int j) -> bool {
			if constexpr (ROOT_IS_MAX) return !(v[j] < v[i]);
			else return !(v[i] < v[j]);
		};
		std::vector<int> st;
		st.reserve(n);
		order.reserve(n);
		for (int i = 0; i < n; i++) {
			int last = -1;
			while (!st.empty() && comp(st.back(), i)) {
				last = st.back();
				order.push_back(last);
				range[last][1] = i;
				st.pop_back();
			}
			if (last != -1) par[last] = i, clr[i][0] = last;
			if (st.empty()) root = i;
			else par[i] = st.back(), clr[par[i]][1] = i;
			range[i][0] = (st.empty() ? 0 : st.back() + 1);
			st.push_back(i);
		}
		while (!st.empty()) {
			order.push_back(st.back());
			range[st.back()][1] = n;
			st.pop_back();
		}
	}
	// dfs return order
	auto begin() const {
		return order.begin();
	}
	auto end() const {
		return order.end();
	}
};
}  // namespace cho
