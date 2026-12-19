#include <bits/stdc++.h>

namespace cho {
template <class S, auto op, auto e> struct dynamic_segtree_2D {
	size_t H, W;
	struct inner_node {
		size_t p;
		std::array<int, 2> ch;
		S val, prod;
	};
	struct outer_node {
		int l = -1, r = -1, seg = 0;
	};
	std::vector<inner_node> in;
	std::vector<outer_node> out;
	dynamic_segtree_2D(size_t h, size_t w)
		: H(h), W(w), in{{0, {0, 0}, e(), e()}}, out(1) {};
	void set(size_t h, size_t w, S x) {
		assert(h < H && w < W);
		update_outer<false>(0, 0, H, h, w, x);
	}
	void add(size_t h, size_t w, S x) {
		assert(h < H && w < W);
		update_outer<true>(0, 0, H, h, w, x);
	}
	S get(size_t h, size_t w) const {
		assert(h < H && w < W);
		int t = 0;
		size_t a = 0, b = H;
		while (b - a > 1) {
			size_t m = a + ((b - a) >> 1);
			if (h < m) t = out[t].l, b = m;
			else t = out[t].r, a = m;
			if (t == -1) return e();
		}
		return get_inner(out[t].seg, w);
	}
	S prod(size_t hl, size_t hr, size_t wl, size_t wr) const {
		assert(hl <= hr && hr <= H && wl <= wr && wr <= W);
		if (hl == hr || wl == wr) return e();
		return prod_outer(0, 0, H, hl, hr, wl, wr);
	}
	S all_prod() const {
		return in[out[0].seg].prod;
	}

   private:
	template <bool ADD>
	int update_inner(int t, size_t a, size_t b, size_t p, const S& val) {
		if (!t) {
			in.push_back({p, {0, 0}, val, val});
			return in.size() - 1;
		}
		if (in[t].p == p) {
			if constexpr (ADD) in[t].val = op(in[t].val, val);
			else in[t].val = val;
		} else {
			size_t m = a + ((b - a) >> 1);
			S x = val;
			if ((p < m) ^ (p < in[t].p)) {
				std::swap(in[t].p, p);
				std::swap(in[t].val, x);
			}
			if (p < m) in[t].ch[0] = update_inner<ADD>(in[t].ch[0], a, m, p, x);
			else in[t].ch[1] = update_inner<ADD>(in[t].ch[1], m, b, p, x);
		}
		auto& v = in[t];
		if constexpr (ADD) v.prod = op(v.prod, val);
		else v.prod = op(op(in[v.ch[0]].prod, v.val), in[v.ch[1]].prod);
		return t;
	}
	S get_inner(int t, size_t p) const {
		while (t && in[t].p != p) t = in[t].ch[p > in[t].p];
		return in[t].val;
	}
	// RIGHT=false: keys < p. RIGHT=true: keys >= p.
	template <bool RIGHT> S bound(int t, size_t p) const {
		if (p == (RIGHT ? 0 : W)) return in[t].prod;
		S res = e();
		while (t) {
			if ((in[t].p < p) ^ RIGHT) {
				res = op(res, op(in[t].val, in[in[t].ch[RIGHT]].prod));
				t = in[t].ch[!RIGHT];
			} else t = in[t].ch[RIGHT];
		}
		return res;
	}
	S prod_inner(int t, size_t l, size_t r) const {
		while (in[t].p < l || r <= in[t].p) {
			t = in[t].ch[in[t].p < l];
			if (!t) return e();
		}
		return op(in[t].val, op(bound<true>(in[t].ch[0], l),
								bound<false>(in[t].ch[1], r)));
	}
	template <bool ADD>
	void update_outer(int t, size_t a, size_t b, size_t h, size_t w, S& x) {
		if (b - a > 1) {
			size_t m = a + ((b - a) >> 1);
			if (h < m) {
				if (out[t].l == -1) {
					out[t].l = out.size();
					out.emplace_back();
				}
				update_outer<ADD>(out[t].l, a, m, h, w, x);
				if (!ADD && out[t].r != -1)
					x = op(x, get_inner(out[out[t].r].seg, w));
			} else {
				if (out[t].r == -1) {
					out[t].r = out.size();
					out.emplace_back();
				}
				update_outer<ADD>(out[t].r, m, b, h, w, x);
				if (!ADD && out[t].l != -1)
					x = op(x, get_inner(out[out[t].l].seg, w));
			}
		}
		out[t].seg = update_inner<ADD>(out[t].seg, 0, W, w, x);
	}
	S prod_outer(int t,
				 size_t a,
				 size_t b,
				 size_t hl,
				 size_t hr,
				 size_t wl,
				 size_t wr) const {
		if (t == -1) return e();
		if (hl <= a && b <= hr) return prod_inner(out[t].seg, wl, wr);
		size_t m = a + ((b - a) >> 1);
		if (hr <= m) return prod_outer(out[t].l, a, m, hl, hr, wl, wr);
		if (m <= hl) return prod_outer(out[t].r, m, b, hl, hr, wl, wr);
		return op(prod_outer(out[t].l, a, m, hl, hr, wl, wr),
				  prod_outer(out[t].r, m, b, hl, hr, wl, wr));
	}
};
}  // namespace cho
