#include <bits/stdc++.h>

// 工事中

namespace cho {
template <class M,
		  int MAX_NODES =
			  10'000'000> struct persistent_weightbalancedtree_sequence {
	using S = typename M::S;
	using F = typename M::F;
	using u32 = uint32_t;
	struct Node {
		u32 ch[2], sz;
		S val;
		F lazy;
	};

	Node* nodes;
	S* leafs;
	u32 n_ptr, l_ptr;

	static constexpr u32 nil = 0;
	static constexpr u32 LEAF_BIT = 1U << 31;
	static constexpr u32 REV_BIT = 1U << 31;
	static constexpr u32 FILTER = (1U << 31) - 1;

	persistent_weightbalancedtree_sequence()
		: nodes(new Node[MAX_NODES]),
		  leafs(new S[MAX_NODES]),
		  n_ptr(1),
		  l_ptr(0) {
		nodes[nil].ch[0] = nodes[nil].ch[1] = nil;
		nodes[nil].sz = 0;
		nodes[nil].val = M::e();
		nodes[nil].lazy = M::id();
	}

	void gc(u32& root) {
		auto v = dump(root);
		n_ptr = 1, l_ptr = 0;
		root = build(v);
	}

	inline u32 copy_node(u32 x) {
		if (x == nil || (x & LEAF_BIT)) return x;
		assert(n_ptr < MAX_NODES);
		u32 y = n_ptr++;
		nodes[y] = nodes[x];
		return y;
	}
	inline u32 new_leaf(S val) {
		assert(l_ptr < MAX_NODES);
		u32 id = l_ptr++;
		leafs[id] = val;
		return id | LEAF_BIT;
	}

	static inline bool is_leaf(u32 x) {
		return (int32_t)x < 0;
	}
	inline int size(u32 x) {
		return is_leaf(x) ? 1 : (nodes[x].sz & FILTER);
	}
	inline S all_prod(u32 x) {
		return is_leaf(x) ? leafs[x ^ LEAF_BIT] : nodes[x].val;
	}

	u32 all_apply(u32 x, F f) {
		if (x == nil) return nil;
		if (is_leaf(x)) {
			u32 id = x ^ LEAF_BIT;
			return new_leaf(M::mapping(f, leafs[id], 1));
		} else {
			u32 y = copy_node(x);
			nodes[y].val = M::mapping(f, nodes[y].val, (nodes[y].sz & FILTER));
			nodes[y].lazy = M::composition(f, nodes[y].lazy);
			return y;
		}
	}

	u32 all_reverse(u32 x) {
		if (is_leaf(x)) return x;
		u32 y = copy_node(x);
		nodes[y].sz ^= REV_BIT;
		std::swap(nodes[y].ch[0], nodes[y].ch[1]);
		return y;
	}

	inline u32 push(u32 x) {
		if (x == nil || is_leaf(x)) return x;
		Node& nd_x = nodes[x];
		if (!(nd_x.sz & REV_BIT) && nd_x.lazy == M::id()) return x;
		u32 y = copy_node(x);
		Node& nd_y = nodes[y];
		if (nd_y.sz & REV_BIT) {
			nd_y.ch[0] = all_reverse(nd_y.ch[0]);
			nd_y.ch[1] = all_reverse(nd_y.ch[1]);
			nd_y.sz ^= REV_BIT;
		}
		if (nd_y.lazy != M::id()) {
			nd_y.ch[0] = all_apply(nd_y.ch[0], nd_y.lazy);
			nd_y.ch[1] = all_apply(nd_y.ch[1], nd_y.lazy);
			nd_y.lazy = M::id();
		}
		return y;
	}

	void update_val_internal(u32 x) {
		nodes[x].val =
			M::op(all_prod(nodes[x].ch[0]), all_prod(nodes[x].ch[1]));
	}
	void update_internal_fast(u32 x, int sz) {
		nodes[x].sz = sz;
		nodes[x].val =
			M::op(all_prod(nodes[x].ch[0]), all_prod(nodes[x].ch[1]));
	}

	u32 make_internal(u32 l, u32 r, int sz_l, int sz_r) {
		u32 x = n_ptr++;
		Node& nd = nodes[x];
		nd.ch[0] = l, nd.ch[1] = r;
		nd.lazy = M::id();
		update_internal_fast(x, sz_l + sz_r);
		return x;
	}

	template <bool d>
	inline u32 rotate_single(u32 t, u32 c, int sc, int scc0, int scc1) {
		u32 new_t = copy_node(t);
		u32 new_c = copy_node(c);
		Node& nd_nc = nodes[new_c];
		Node& nd_nt = nodes[new_t];
		u32 cc = nd_nc.ch[d];
		nd_nt.ch[d ^ 1] = cc;
		update_internal_fast(new_t, scc1 + sc);
		nd_nc.ch[d] = new_t;
		update_internal_fast(new_c, scc0 + scc1 + sc);
		return new_c;
	}

	template <bool d>
	inline u32 rotate_double(u32 t, u32 c, int sc, int scc0) {
		u32 cc = push(nodes[c].ch[d]);
		u32 new_t = copy_node(t);
		u32 new_c = copy_node(c);
		u32 new_cc = copy_node(cc);
		Node& nd_nc = nodes[new_c];
		Node& nd_nt = nodes[new_t];
		Node& nd_ncc = nodes[new_cc];
		u32 ccl = nd_ncc.ch[0], ccr = nd_ncc.ch[1];
		int sccl = size(ccl), sccr = size(ccr);
		if constexpr (d) {
			nd_nc.ch[1] = ccl;
			update_internal_fast(new_c, scc0 + sccl);
			nd_nt.ch[0] = ccr;
			update_internal_fast(new_t, sccr + sc);
		} else {
			nd_nt.ch[1] = ccl;
			update_internal_fast(new_t, sc + sccl);
			nd_nc.ch[0] = ccr;
			update_internal_fast(new_c, sccr + scc0);
		}
		nd_ncc.ch[d ^ 1] = new_c;
		nd_ncc.ch[d] = new_t;
		update_internal_fast(new_cc, scc0 + sccl + sccr + sc);
		return new_cc;
	}

	static constexpr int DELTA = 4;

	static constexpr bool can_merge_directly(int sx, int sy) {
		return (sx * DELTA) >= sy;
	}
	static constexpr bool is_balanced(int sl, int sr) {
		return can_merge_directly(sl, sr) && can_merge_directly(sr, sl);
	}

	u32 balance(u32 t) {
		Node& nd = nodes[t];
		u32 l = nd.ch[0], r = nd.ch[1];
		int sl = size(l), sr = size(r);
		if (is_balanced(sl, sr)) {
			u32 new_t = copy_node(t);
			update_internal_fast(new_t, sl + sr);
			return new_t;
		}
		if (sl > sr) {
			l = push(l);
			Node& nd_l = nodes[l];
			int sll = size(nd_l.ch[0]);
			int slr = size(nd_l.ch[1]);
			if (can_merge_directly(slr, sr) &&
				can_merge_directly(sll, slr + sr)) {
				return rotate_single<1>(t, l, sr, sll, slr);
			} else {
				return rotate_double<1>(t, l, sr, sll);
			}
		} else {
			r = push(r);
			Node& nd_r = nodes[r];
			int srr = size(nd_r.ch[1]);
			int srl = size(nd_r.ch[0]);
			if (can_merge_directly(srl, sl) &&
				can_merge_directly(srr, srl + sl)) {
				return rotate_single<0>(t, r, sl, srr, srl);
			} else {
				return rotate_double<0>(t, r, sl, srr);
			}
		}
	}

	u32 merge(u32 l, u32 r) {
		if (l == nil) return r;
		if (r == nil) return l;
		int sl = size(l), sr = size(r);

		if (is_balanced(sl, sr)) return make_internal(l, r, sl, sr);

		if (sl > sr) {
			l = push(l);
			Node& nd_l = nodes[l];
			u32 x = nd_l.ch[0];
			u32 y = merge(nd_l.ch[1], r);
			int sx = size(x), sy = size(y);

			if (can_merge_directly(sx, sy)) {
				u32 new_l = copy_node(l);
				Node& nd_new_l = nodes[new_l];
				nd_new_l.ch[1] = y;
				update_internal_fast(new_l, sx + sy);
				return new_l;
			}

			if ((int32_t)y >= 0) y = push(y);
			Node& nd_y = nodes[y];
			u32 syl = size(nd_y.ch[0]);
			u32 syr = size(nd_y.ch[1]);

			if (can_merge_directly(syl, sx) &&
				can_merge_directly(syr, syl + sx)) {
				return rotate_single<0>(l, y, sx, syr, syl);
			} else {
				return rotate_double<0>(l, y, sx, syr);
			}
		} else {
			r = push(r);
			Node& nd_r = nodes[r];
			u32 x = merge(l, nd_r.ch[0]);
			u32 y = nd_r.ch[1];
			int sx = size(x), sy = size(y);

			if (can_merge_directly(sy, sx)) {
				u32 new_r = copy_node(r);
				Node& nd_new_r = nodes[new_r];
				nd_new_r.ch[0] = x;
				update_internal_fast(new_r, sx + sy);
				return new_r;
			}

			if ((int32_t)x >= 0) x = push(x);
			Node& nd_x = nodes[x];
			u32 sxl = size(nd_x.ch[0]);
			u32 sxr = size(nd_x.ch[1]);

			if (can_merge_directly(sxr, sy) &&
				can_merge_directly(sxl, sxr + sy)) {
				return rotate_single<1>(r, x, sy, sxl, sxr);
			} else {
				return rotate_double<1>(r, x, sy, sxl);
			}
		}
	}

	std::pair<u32, u32> split(u32 x, int k) {
		if (k <= 0) return {nil, x};
		if (k >= size(x)) return {x, nil};
		x = push(x);
		u32 l = nodes[x].ch[0], r = nodes[x].ch[1];
		int lsz = size(l);
		if (k < lsz) {
			auto [t1, t2] = split(l, k);
			return {t1, merge(t2, r)};
		} else {
			auto [t1, t2] = split(r, k - lsz);
			return {merge(l, t1), t2};
		}
	}

	std::array<u32, 3> split3_impl(u32 x, int l_idx, int r_idx) {
		if (l_idx >= size(x)) return {x, nil, nil};
		if (r_idx <= 0) return {nil, nil, x};
		if (l_idx <= 0 && r_idx >= size(x)) return {nil, x, nil};

		x = push(x);
		u32 l = nodes[x].ch[0], r = nodes[x].ch[1];

		int lsz = size(l);
		if (r_idx <= lsz) {
			auto [t1, t2, t3] = split3_impl(l, l_idx, r_idx);
			return {t1, t2, merge(t3, r)};
		} else if (l_idx >= lsz) {
			auto [t1, t2, t3] = split3_impl(r, l_idx - lsz, r_idx - lsz);
			return {merge(l, t1), t2, t3};
		} else {
			auto [t1, t2_l] = split(l, l_idx);
			auto [t2_r, t3] = split(r, r_idx - lsz);
			return {t1, merge(t2_l, t2_r), t3};
		}
	}

	u32 build() {
		return nil;
	}
	u32 build(const S& val) {
		return new_leaf(val);
	}
	u32 build(const std::vector<S>& v) {
		auto rec = [&](auto self, int l, int r) -> u32 {
			if (r - l <= 0) return nil;
			if (r - l == 1) return build(v[l]);
			int m = (l + r) >> 1;
			return merge(self(self, l, m), self(self, m, r));
		};
		return rec(rec, 0, v.size());
	}

	u32 merge3(u32 t1, u32 t2, u32 t3) {
		if (size(t1) < size(t3)) {
			return merge(merge(t1, t2), t3);
		} else {
			return merge(t1, merge(t2, t3));
		}
	}
	std::array<u32, 3> split3(u32 t, int l, int r) {
		return split3_impl(t, l, r);
	}

	u32 insert_impl(u32 t, int i, S x) {
		if (t == nil) return new_leaf(x);
		if (is_leaf(t)) {
			u32 new_lf = new_leaf(x);
			if (i == 0) return make_internal(new_lf, t, 1, 1);
			else return make_internal(t, new_lf, 1, 1);
		}
		t = push(t);
		u32 l = nodes[t].ch[0], r = nodes[t].ch[1];
		int lsz = size(l);
		u32 new_t = copy_node(t);
		if (i < lsz) {
			nodes[new_t].ch[0] = insert_impl(l, i, x);
		} else {
			nodes[new_t].ch[1] = insert_impl(r, i - lsz, x);
		}
		return balance(new_t);
	}

	u32 insert(u32 t, int i, S x) {
		assert(0 <= i && i <= size(t));
		return insert_impl(t, i, x);
	}

	u32 erase_impl(u32 t, int i) {
		if (is_leaf(t)) {
			return nil;
		}
		t = push(t);
		u32 l = nodes[t].ch[0], r = nodes[t].ch[1];
		int lsz = size(l);
		if (i < lsz) {
			if (is_leaf(l)) {
				return r;
			}
			u32 new_t = copy_node(t);
			nodes[new_t].ch[0] = erase_impl(l, i);
			return balance(new_t);
		} else {
			if (is_leaf(r)) {
				return l;
			}
			u32 new_t = copy_node(t);
			nodes[new_t].ch[1] = erase_impl(r, i - lsz);
			return balance(new_t);
		}
	}

	u32 erase(u32 t, int i) {
		assert(0 <= i && i < size(t));
		return erase_impl(t, i);
	}

	u32 set_impl(u32 t, int i, S x) {
		if (is_leaf(t)) {
			return new_leaf(x);
		}
		t = push(t);
		u32 l = nodes[t].ch[0], r = nodes[t].ch[1];
		int lsz = size(l);
		u32 new_t = copy_node(t);
		if (i < lsz) {
			nodes[new_t].ch[0] = set_impl(l, i, x);
		} else {
			nodes[new_t].ch[1] = set_impl(r, i - lsz, x);
		}
		update_val_internal(new_t);
		return new_t;
	}

	u32 set(u32 t, int i, S x) {
		assert(0 <= i && i < size(t));
		return set_impl(t, i, x);
	}

	S get_impl(u32& t, int i) {
		if (is_leaf(t)) return leafs[t ^ LEAF_BIT];
		t = push(t);
		int lsz = size(nodes[t].ch[0]);
		if (i < lsz) return get_impl(nodes[t].ch[0], i);
		return get_impl(nodes[t].ch[1], i - lsz);
	}

	S get(u32& t, int i) {
		assert(0 <= i && i < size(t));
		return get_impl(t, i);
	}

	S prod_impl(u32& t, int sz, int ql, int qr) {
		if (ql <= 0 && sz <= qr) return all_prod(t);
		t = push(t);
		u32 ch0 = nodes[t].ch[0];
		int lsz = size(ch0);
		if (qr <= lsz) {
			return prod_impl(nodes[t].ch[0], lsz, ql, qr);
		} else if (ql >= lsz) {
			return prod_impl(nodes[t].ch[1], sz - lsz, ql - lsz, qr - lsz);
		} else {
			return M::op(prod_impl(nodes[t].ch[0], lsz, ql, lsz),
						 prod_impl(nodes[t].ch[1], sz - lsz, 0, qr - lsz));
		}
	}

	S prod(u32& t, int l, int r) {
		assert(0 <= l && l <= r && r <= size(t));
		if (l == r) return M::e();
		return prod_impl(t, size(t), l, r);
	}

	u32 apply_impl(u32 t, int sz, int ql, int qr, F f) {
		if (ql <= 0 && sz <= qr) {
			return all_apply(t, f);
		}
		t = push(t);
		u32 ch0 = nodes[t].ch[0], ch1 = nodes[t].ch[1];
		int lsz = size(ch0);
		u32 new_t = copy_node(t);
		if (qr <= lsz) {
			nodes[new_t].ch[0] = apply_impl(ch0, lsz, ql, qr, f);
		} else if (ql >= lsz) {
			nodes[new_t].ch[1] =
				apply_impl(ch1, sz - lsz, ql - lsz, qr - lsz, f);
		} else {
			nodes[new_t].ch[0] = apply_impl(ch0, lsz, ql, lsz, f);
			nodes[new_t].ch[1] = apply_impl(ch1, sz - lsz, 0, qr - lsz, f);
		}
		update_val_internal(new_t);
		return new_t;
	}

	u32 apply(u32 t, int l, int r, F f) {
		assert(0 <= l && l <= r && r <= size(t));
		if (l == r) return t;
		return apply_impl(t, size(t), l, r, f);
	}

	u32 reverse(u32 t, int l, int r) {
		assert(0 <= l && l <= r && r <= size(t));
		if (l == r) return t;
		auto [t1, t2, t3] = split3(t, l, r);
		t2 = all_reverse(t2);
		return merge3(t1, t2, t3);
	}

	std::vector<S> dump(u32 root) {
		std::vector<S> res;
		auto dfs = [&](auto self, u32 t) -> void {
			if (is_leaf(t)) res.push_back(leafs[t ^ LEAF_BIT]);
			else {
				t = push(t);
				self(self, nodes[t].ch[0]);
				self(self, nodes[t].ch[1]);
			}
		};
		res.reserve(size(root));
		dfs(dfs, root);
		return res;
	}
};
}  // namespace cho

#include <atcoder/modint>
using mint = atcoder::modint998244353;

struct MyMonoid {
	using S = mint;
	using F = std::pair<mint, mint>;
	// struct F {
	// 	mint first, second;
	// 	bool operator==(const F&) const = default;
	// };
	static S op(S l, S r) {
		return l + r;
	}
	static S e() {
		return 0;
	}
	static S mapping(F f, S x, int sz) {
		return x * f.first + f.second * sz;
	}
	static F composition(F f, F g) {
		return {f.first * g.first, f.first * g.second + f.second};
	}
	static F id() {
		return {1, 0};
	}
	static void flip(S&) {
	}
};
