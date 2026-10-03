#include <bits/stdc++.h>

namespace cho {
template <class TreeDP>
struct statictoptree {
	enum Type { Compress, Rake, AddEdge, AddVertex };
	std::vector<std::vector<int>>& g;
	std::vector<int> P, L, R;
	std::vector<Type> T;
	int stt_root, add_buf;
	TreeDP& dp;

	std::vector<typename TreeDP::Path> path;
	std::vector<typename TreeDP::Point> point;

	statictoptree(std::vector<std::vector<int>>& _g, TreeDP& _dp, int root = 0)
		: g(_g), dp(_dp) {
		int n = g.size();
		P.resize(4 * n, -1), L.resize(4 * n, -1), R.resize(4 * n, -1);
		T.resize(4 * n);
		path.resize(4 * n), point.resize(4 * n);
		add_buf = n;

		auto hld = [&](auto self, int c) -> int {
			int s = 1, mx = 0;
			for (int& d : g[c]) {
				int t = self(self, d);
				s += t;
				if (mx < t) mx = t, std::swap(d, g[c][0]);
			}
			return s;
		};
		hld(hld, root);
		stt_root = compress(root).first;

		auto dfs = [&](auto self, int k) -> void {
			if (L[k] != -1) self(self, L[k]);
			if (R[k] != -1) self(self, R[k]);
			_update(k);
		};
		dfs(dfs, stt_root);
	}
	int add(int k, int l, int r, Type t) {
		if (k == -1) k = add_buf++;
		P[k] = -1, L[k] = l, R[k] = r, T[k] = t;
		if (l != -1) P[l] = k;
		if (r != -1) P[r] = k;
		return k;
	}
	std::pair<int, int> merge(std::span<const std::pair<int, int>> a, Type t) {
		if (a.size() == 1) return a[0];
		int u = 0;
		for (auto [_, s] : a) u += s;
		int m = 0;
		for (auto [_, s] : a) {
			if (u > s) u -= s * 2, m++;
			else break;
		}
		auto [i, si] = merge(a.subspan(0, m), t);
		auto [j, sj] = merge(a.subspan(m), t);
		return {add(-1, i, j, t), si + sj};
	}
	std::pair<int, int> compress(int i) {
		std::vector<std::pair<int, int>> chs{add_vertex(i)};
		while (!g[i].empty()) chs.push_back(add_vertex(i = g[i][0]));
		return merge(chs, Type::Compress);
	}
	std::pair<int, int> rake(int i) {
		std::vector<std::pair<int, int>> chs;
		for (int j = 1; j < ssize(g[i]); j++) chs.push_back(add_edge(g[i][j]));
		return chs.empty() ? std::pair(-1, 0) : merge(chs, Type::Rake);
	}
	std::pair<int, int> add_edge(int i) {
		auto [j, sj] = compress(i);
		return {add(-1, j, -1, Type::AddEdge), sj};
	}
	std::pair<int, int> add_vertex(int i) {
		auto [j, sj] = rake(i);
		return {add(i, j, -1, Type::AddVertex), sj + 1};
	}

	void _update(int k) {
		if (T[k] == Type::Compress) {
			path[k] = dp.compress(path[L[k]], path[R[k]]);
		} else if (T[k] == Type::Rake) {
			point[k] = dp.rake(point[L[k]], point[R[k]]);
		} else if (T[k] == Type::AddEdge) {
			point[k] = dp.add_edge(path[L[k]]);
		} else {
			path[k] = dp.add_vertex(L[k] == -1 ? dp.unit() : point[L[k]], k);
		}
	}
	void update(int k) {
		while (k != -1) {
			_update(k);
			k = P[k];
		}
	}
	TreeDP::Path all_prod() const {
		return path[stt_root];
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
