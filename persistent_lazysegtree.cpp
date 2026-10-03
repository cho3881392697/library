#include <bits/stdc++.h>

namespace cho {
template <class S,
		  auto op,
		  auto e,
		  class F,
		  auto mapping,
		  auto composition,
		  auto id,
		  int POOL_SIZE = 10'100'000>
struct persistent_lazy_segtree {
	static_assert(std::is_convertible_v<decltype(op), std::function<S(S, S)>>,
				  "op must work as S(S, S)");
	static_assert(std::is_convertible_v<decltype(e), std::function<S()>>,
				  "e must work as S()");
	static_assert(
		std::is_convertible_v<decltype(mapping), std::function<S(F, S)>>,
		"mapping must work as S(F, S)");
	static_assert(
		std::is_convertible_v<decltype(composition), std::function<F(F, F)>>,
		"composition must work as F(F, F)");
	static_assert(std::is_convertible_v<decltype(id), std::function<F()>>,
				  "id must work as F()");

	struct Node {
		S val;
		F lazy;
		int left, right;
	};
	std::array<Node, POOL_SIZE> nd;
	int pos;
	const int n;
	persistent_lazy_segtree() {};
	persistent_lazy_segtree(int sz) : pos(0), n(sz) {};

	int newleaf(S v) {
		nd[pos] = {v, id(), -1, -1};
		return pos++;
	}
	int newpar(int l, int r) {
		nd[pos] = {op(nd[l].val, nd[r].val), id(), l, r};
		return pos++;
	}
	int newlazy(int t, F f) {
		nd[pos] = nd[t];
		nd[pos].val = mapping(f, nd[pos].val);
		nd[pos].lazy = composition(f, nd[pos].lazy);
		return pos++;
	}
	int newdown(F f) {
		nd[pos] = {mapping(f, e()), f, -1, -1};
		return pos++;
	}
	int build(const std::vector<S>& v) {
		assert((int)v.size() == n);
		auto dfs = [&](auto self, int l, int r) -> int {
			if (r - l == 1) return newleaf(v[l]);
			int md = (l + r) / 2;
			return newpar(self(self, l, md), self(self, md, r));
		};
		return dfs(dfs, 0, n);
	}
	void push(int t) {
		bool f = (nd[t].lazy != id());
		if (nd[t].left == -1) nd[t].left = newdown(nd[t].lazy);
		else if (f) nd[t].left = newlazy(nd[t].left, nd[t].lazy);
		if (nd[t].right == -1) nd[t].right = newdown(nd[t].lazy);
		else if (f) nd[t].right = newlazy(nd[t].right, nd[t].lazy);
		if (f) nd[t].lazy = id();
	}
	int inner_apply(int t, int l, int r, F f, int x, int y) {
		if (y <= l || r <= x) return t;
		if (l <= x && y <= r) return newlazy(t, f);
		push(t);
		int md = (x + y) / 2;
		return newpar(inner_apply(nd[t].left, l, r, f, x, md),
					  inner_apply(nd[t].right, l, r, f, md, y));
	}
	S inner_prod(int t, int l, int r, int x, int y) {
		if (y <= l || r <= x) return e();
		if (l <= x && y <= r) return nd[t].val;
		push(t);
		int md = (x + y) / 2;
		return op(inner_prod(nd[t].left, l, r, x, md),
				  inner_prod(nd[t].right, l, r, md, y));
	}
	int inner_copy(int to, int from, int l, int r, int x, int y) {
		if (y <= l || r <= x) return to;
		if (l <= x && y <= r) return from;
		push(to), push(from);
		int md = (x + y) / 2;
		return newpar(inner_copy(nd[to].left, nd[from].left, l, r, x, md),
					  inner_copy(nd[to].right, nd[from].right, l, r, md, y));
	}

	int apply(int ver, int l, int r, const F& f) {
		assert(0 <= l && l <= r && r <= n);
		return inner_apply(ver, l, r, f, 0, n);
	}
	S prod(int ver, int l, int r) {
		assert(0 <= l && l <= r && r <= n);
		return inner_prod(ver, l, r, 0, n);
	}
	int copy(int ver_to, int ver_from, int l, int r) {
		assert(0 <= l && l <= r && r <= n);
		return inner_copy(ver_to, ver_from, l, r, 0, n);
	}
	std::vector<S> dump(int root) {
		std::vector<S> v;
		auto dfs = [&](auto& self, int t, int l, int r) -> void {
			if (nd[t].left == -1 && nd[t].right == -1) {
				v.push_back(nd[t].val);
			} else {
				push(t);
				int md = (l + r) / 2;
				self(self, nd[t].left, l, md);
				self(self, nd[t].right, md, r);
			}
		};
		dfs(dfs, root, 0, n);
		return v;
	}
};
}  // namespace cho
