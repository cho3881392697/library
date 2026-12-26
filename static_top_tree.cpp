#include <bits/stdc++.h>

namespace cho {
template <class TreeDP>
struct static_toptree {
	std::vector<std::vector<int>> g;
	std::vector<int> par;
	std::vector<std::array<int, 2>> ch;
	int stt_root, n, m, next_path, next_point;
	TreeDP& dp;

	std::vector<typename TreeDP::Path> path;
	std::vector<typename TreeDP::Point> point;
	static_toptree(std::vector<std::vector<int>> gg, TreeDP& _dp, int root = 0)
		: g(gg), n(g.size()), m(n), dp(_dp) {
		std::vector<int> order{root}, sz(n, 1);
		order.reserve(n);
		for (int i = 0; i < n; i++) {
			int v = order[i];
			for (int u : g[v]) {
				auto& adj = g[u];
				auto itr = std::find(adj.begin(), adj.end(), v);
				if (itr != adj.end()) adj.erase(itr);
				order.push_back(u);
			}
		}
		int k = 0;
		for (int i = n - 1; i >= 0; i--) {
			auto& c = g[order[i]];
			if (c.empty()) continue;
			for (int& u : c) {
				sz[order[i]] += sz[u];
				if (sz[u] > sz[c[0]]) std::swap(u, c[0]);
			}
			m++;
			if (c.size() > 1) k += c.size() * 2 - 3;
		}
		// [0,n) は元の頂点、[n,m) は compress、以降は point。
		par.resize(m + k, -1), ch.resize(m + k);
		path.resize(m), point.resize(k + 1);
		point.back() = dp.unit();  // light 辺がない頂点で共有
		next_path = n, next_point = m;
		stt_root = compress(root).first;
	}
	int add(int k, int l, int r = -1) {
		ch[k] = {l, r};
		if (l < (int)par.size()) par[l] = k;
		if (r != -1) par[r] = k;
		inner_update(k);
		return k;
	}
	std::pair<int, int> merge(std::span<const std::pair<int, int>> a) {
		if (a.size() == 1) return a[0];
		int l = 0, r = a.size(), diff = 0;
		while (l < r) {
			if (diff < 0) diff += a[l++].second;
			else diff -= a[--r].second;
		}
		auto [i, si] = merge(a.first(l));
		auto [j, sj] = merge(a.subspan(l));
		return {add(i < m ? next_path++ : next_point++, i, j), si + sj};
	}
	std::pair<int, int> compress(int i) {
		if (g[i].empty()) return add_vertex(i);
		std::vector<std::pair<int, int>> chs{add_vertex(i)};
		while (!g[i].empty()) chs.push_back(add_vertex(i = g[i][0]));
		return merge(chs);
	}
	std::pair<int, int> rake(int i) {
		if (g[i].size() <= 1) return {(int)par.size(), 0};
		std::vector<std::pair<int, int>> chs;
		chs.reserve(g[i].size() - 1);
		for (int j = 1; j < (int)g[i].size(); j++)
			chs.push_back(add_edge(g[i][j]));
		return merge(chs);
	}
	std::pair<int, int> add_edge(int i) {
		auto [j, sj] = compress(i);
		return {add(next_point++, j), sj};
	}
	std::pair<int, int> add_vertex(int i) {
		auto [j, sj] = rake(i);
		return {add(i, j), sj + 1};
	}
	void inner_update(int k) {
		auto [l, r] = ch[k];
		if (k < n) path[k] = dp.add_vertex(point[l - m], k);
		else if (k < m) path[k] = dp.compress(path[l], path[r]);
		else if (r == -1) point[k - m] = dp.add_edge(path[l]);
		else point[k - m] = dp.rake(point[l - m], point[r - m]);
	}
	void update(int k) {
		for (; k != -1; k = par[k]) inner_update(k);
	}
	TreeDP::Path prod() const {
		return path[stt_root];
	}
	TreeDP::Path prod_subtree(int v) const {
		auto res = path[v];
		for (int p = par[v]; n <= p && p < m; v = p, p = par[v]) {
			if (v == ch[p][0]) res = dp.compress(res, path[ch[p][1]]);
		}
		return res;
	}
};
}  // namespace cho

#include <atcoder/modint>
using mint = atcoder::modint998244353;

struct TreeDP {
	std::vector<int> A, B, C;
	struct Path {
		int sz;
		mint val;
		mint b, c;
	};
	struct Point {
		int sz;
		mint val;
	};
	Path compress(Path p, Path c) {
		Path res;
		res.sz = p.sz + c.sz;
		res.val = p.val + c.val * p.b + p.c * c.sz;
		res.b = p.b * c.b;
		res.c = p.c + p.b * c.c;
		return res;
	}
	Point rake(Point a, Point b) {
		a.sz += b.sz;
		a.val += b.val;
		return a;
	}
	Point add_edge(Path a) {
		Point res;
		res.sz = a.sz;
		res.val = a.val;
		return res;
	}
	Path add_vertex(Point a, int k) {
		Path res;
		res.sz = a.sz + 1;
		res.val = B[k] * (A[k] + a.val) + C[k] * mint(a.sz + 1);
		res.b = B[k], res.c = C[k];
		return res;
	}
	Point unit() {
		return {0, 0};
	}
};
