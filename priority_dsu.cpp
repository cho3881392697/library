#include <bits/stdc++.h>

namespace cho {
template <class P = int> struct priority_dsu {
	using E = std::array<int, 5>;  // u, v, y, s, pos
	using Map = std::multimap<P, E>;
	std::vector<int> par;
	Map mp;
	std::vector<typename Map::iterator> st;
	priority_dsu(int n) : par(n, -1) {};
	bool apply(int i) {
		auto& [u, v, y, s, p] = st[i]->second;
		p = i;
		int x = leader(u);
		y = leader(v);
		if (x == y) {
			y = -1;
			return false;
		}
		if (par[x] > par[y]) std::swap(x, y);
		s = par[y];
		par[x] += s;
		par[y] = x;
		return true;
	}
	void undo(int i) {
		auto& [u, v, y, s, p] = st[i]->second;
		if (y == -1) return;
		par[par[y]] -= s;
		par[y] = s;
	}
	int leader(int x) const {
		while (par[x] >= 0) x = par[x];
		return x;
	}
	bool same(int x, int y) const {
		return leader(x) == leader(y);
	}
	int size(int x) const {
		return -par[leader(x)];
	}
	bool empty() const {
		return st.empty();
	}
	P top() const {
		return mp.begin()->first;
	}
	bool merge(int u, int v, P p) {
		st.push_back(mp.emplace(p, E{u, v}));
		return apply((int)st.size() - 1);
	}
	void pop() {
		assert(!st.empty());
		int n = st.size(), l = n, r = n;
		auto itr = mp.begin();
		do {
			int j = itr->second[4];
			for (; l > j; l--) undo(l - 1);
			r--;
			swap(st[j], st[r]);
			st[j]->second[4] = j;
			itr++;
		} while (r - l > n - r);
		st.pop_back();
		mp.erase(mp.begin());
		for (int i = l; i < n - 1; i++) apply(i);
	}
};
}  // namespace cho
