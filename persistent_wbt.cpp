#include <bits/stdc++.h>

// S op(S,S), S e(), S mapping(F,S), F comp(F,F), F id()
template <class S,
		  S op(S, S),
		  S e(),
		  class F,
		  S mapping(F, S),
		  F comp(F, F),
		  F id(),
		  int N = 1 << 21>
struct node {
	using np = node*;
	using pnp = std::pair<np, np>;
	np l, r;
	S sum;
	F lz;
	int sz;
	static inline node buf[N];
	static inline int pbuf = 0;
	static np alloc() {
		return buf + pbuf++;
	}
	static np mid(np l, np r, F lz = id()) {
		auto v = alloc();
		*v = {l, r, mapping(lz, op(l->sum, r->sum)), lz, l->sz + r->sz};
		return v;
	}
	np apply(F f) {
		if (f == id()) return this;
		if (l) return mid(l, r, comp(f, lz));
		return &(*alloc() = {0, 0, mapping(f, sum), id(), 1});
	}
	static constexpr int D = 8;
	// a が b に対して小さすぎるか。
	static bool lt(int sa, int sb) {
		return sa * D < sb;
	}
	// 単回転で済むか。a: 外側, b: 内側, c: 軽い側のサイズ。
	static bool single(int a, int b, int c) {
		return !lt(b, c) && !lt(a, b + c);
	}
	np balance() {
		// 左が重い。a が外側、b が内側。
		if (lt(r->sz, l->sz)) {
			np a = l->l, b = l->r;
			F f = l->lz;
			if (single(a->sz, b->sz, r->sz))
				return mid(a->apply(f), mid(b->apply(f), r));
			F g = comp(f, b->lz);
			return mid(mid(a->apply(f), b->l->apply(g)),
					   mid(b->r->apply(g), r));
		}
		// 右が重い。a が外側、b が内側。
		if (lt(l->sz, r->sz)) {
			np a = r->r, b = r->l;
			F f = r->lz;
			if (single(a->sz, b->sz, l->sz))
				return mid(mid(l, b->apply(f)), a->apply(f));
			F g = comp(f, b->lz);
			return mid(mid(l, b->l->apply(g)),
					   mid(b->r->apply(g), a->apply(f)));
		}
		return this;
	}
	static np merge(np a, np b, F alz = id(), F blz = id()) {
		if (!a) return b ? b->apply(blz) : 0;
		if (!b) return a->apply(alz);
		// b が重い。
		if (lt(a->sz, b->sz)) {
			F g = comp(blz, b->lz);
			return mid(merge(a, b->l, alz, g), b->r->apply(g))->balance();
		}
		// a が重い。
		if (lt(b->sz, a->sz)) {
			F g = comp(alz, a->lz);
			return mid(a->l->apply(g), merge(a->r, b, g, blz))->balance();
		}
		return mid(a->apply(alz), b->apply(blz));
	}
	pnp split(int k, F f = id()) {
		if (k <= 0) return {0, apply(f)};
		if (k >= sz) return {apply(f), 0};
		F g = comp(f, lz);
		if (k < l->sz) {
			auto [a, b] = l->split(k, g);
			return {a, merge(b, r->apply(g))};
		}
		auto [a, b] = r->split(k - l->sz, g);
		return {merge(l->apply(g), a), b};
	}
	static np build(const std::vector<S>& v) {
		std::vector<np> t;
		for (auto& x : v) {
			t.push_back(alloc());
			*t.back() = {0, 0, x, id(), 1};
		}
		int n = t.size();
		for (int s = 1; s < n; s *= 2)
			for (int i = 0; i + s < n; i += 2 * s) t[i] = merge(t[i], t[i + s]);
		return t[0];
	}
};
