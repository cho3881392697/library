#include <bits/stdc++.h>
#include <atcoder/segtree>

namespace cho {
struct bit_vector {
	int zeros;
	std::vector<uint64_t> block;
	std::vector<int> count;
	bit_vector() {};
	bit_vector(const int num)
		: zeros(num), block((num >> 6) + 1, 0), count((num >> 6) + 1, 0) {};
	void set(const int i) {
		assert((i >> 6) < (int)block.size());
		block[i >> 6] |= (1ULL << (i & 63));
	}
	bool operator[](int i) const {
		assert((i >> 6) < (int)block.size());
		return (block[i >> 6] >> (i & 63)) & 1;
	}
	void build() {
		for (int i = 1; i < (int)block.size(); i++) {
			count[i] = count[i - 1] + std::popcount(block[i - 1]);
		}
		zeros -= count.back() + std::popcount(block.back());
	}
	int rank1(const int i) const {
		assert((i >> 6) < (int)block.size());
		return count[i >> 6] +
			   std::popcount(block[i >> 6] & ((1ULL << (i & 63)) - 1ULL));
	}
	int rank0(const int i) const {
		return i - rank1(i);
	}
	int rank0() const {
		return zeros;
	}
};

template <typename T, int MAXLOG = 20>
struct wavelet_matrix {
	int n;
	std::array<bit_vector, MAXLOG> bit;
	wavelet_matrix() {};
	wavelet_matrix(const std::vector<T>& v) : n(v.size()) {
		bit.fill(bit_vector(n));
		std::vector<int> left(n), right(n), ord(n);
		std::iota(ord.begin(), ord.end(), 0);
		for (int level = MAXLOG - 1; level >= 0; level--) {
			int idx0 = 0, idx1 = 0;
			for (int i = 0; i < n; i++) {
				if ((v[ord[i]] >> level) & 1) {
					bit[level].set(i);
					right[idx1++] = ord[i];
				} else {
					left[idx0++] = ord[i];
				}
			}
			bit[level].build();
			swap(ord, left);
			for (int i = 0; i < idx1; i++) ord[idx0 + i] = right[i];
		}
	}
	static constexpr int ln() {
		return MAXLOG;
	}
	T k_th_smallest(int l, int r, int k) const {
		assert(0 <= l && l <= r && r <= n);
		assert(0 <= k && k < r - l);
		T res = 0;
		for (int level = MAXLOG - 1; level >= 0; level--) {
			int l0 = bit[level].rank0(l), r0 = bit[level].rank0(r);
			if (r0 - l0 <= k) {
				l += bit[level].rank0() - l0;
				r += bit[level].rank0() - r0;
				k -= r0 - l0;
				res |= T(1) << level;
			} else {
				l = l0, r = r0;
			}
		}
		return res;
	}
	T k_th_largest(int l, int r, int k) const {
		return k_th_smallest(l, r, r - l - k - 1);
	}
	int freq_count(int l, int r, const T& upper) const {
		assert(0 <= l && l <= r && r <= n);
		assert(T(0) <= upper && upper < T(1) << MAXLOG);
		int ret = 0;
		for (int level = MAXLOG - 1; level >= 0; level--) {
			int l0 = bit[level].rank0(l), r0 = bit[level].rank0(r);
			if (((upper >> level) & 1)) {
				ret += r0 - l0;
				l += bit[level].rank0() - l0;
				r += bit[level].rank0() - r0;
			} else {
				l = l0, r = r0;
			}
		}
		return ret;
	}
};
}  // namespace cho

namespace cho {
template <class S, auto op, auto e, typename T, int MAXLOG = 20>
struct wm_segtree : public wavelet_matrix<T, MAXLOG> {
	using wm = wavelet_matrix<T, MAXLOG>;
	using wm::bit;
	using wm::n;

	using segtree = atcoder::segtree<S, op, e>;
	std::array<segtree, MAXLOG> seg;

	wm_segtree() {};
	wm_segtree(const std::vector<T>& v) : wm(v) {
		seg.fill(segtree(std::vector<S>(n, e())));
	}
	wm_segtree(const std::vector<T>& v, const std::vector<S>& val) {
		assert(val.size() == v.size());
		n = v.size();
		bit.fill(bit_vector(n));
		std::vector<int> left(n), right(n), ord(n);
		std::iota(ord.begin(), ord.end(), 0);
		for (int level = MAXLOG - 1; level >= 0; level--) {
			int idx0 = 0, idx1 = 0;
			for (int i = 0; i < n; i++) {
				if ((v[ord[i]] >> level) & 1) {
					bit[level].set(i);
					right[idx1++] = ord[i];
				} else {
					left[idx0++] = ord[i];
				}
			}
			bit[level].build();
			swap(ord, left);
			for (int i = 0; i < idx1; i++) ord[idx0 + i] = right[i];
			std::vector<S> tmp(n, e());
			for (int i = 0; i < n; i++) tmp[i] = val[ord[i]];
			seg[level] = segtree(tmp);
		}
	}
	void set(int i, S x) {
		assert(0 <= i && i < n);
		for (int level = MAXLOG - 1; level >= 0; level--) {
			if (bit[level][i]) i += bit[level].rank0() - bit[level].rank0(i);
			else i = bit[level].rank0(i);
			seg[level].set(i, x);
		}
	}
	void add(int i, S x) {
		assert(0 <= i && i < n);
		for (int level = MAXLOG - 1; level >= 0; level--) {
			if (bit[level][i]) i += bit[level].rank0() - bit[level].rank0(i);
			else i = bit[level].rank0(i);
			seg[level].add(i, x);
		}
	}
	void set_vector(const std::vector<S>& val) {
		assert((int)val.size() == n);
		std::array<std::vector<S>, MAXLOG> res;
		res.fill(std::vector<S>(n, e()));
		for (int i = 0; i < n; i++) {
			int nw = i;
			for (int lv = MAXLOG - 1; lv >= 0; lv--) {
				if (bit[lv][nw]) nw += bit[lv].rank0() - bit[lv].rank0(nw);
				else nw = bit[lv].rank0(nw);
				res[lv][nw] = val[i];
			}
		}
		for (int lv = 0; lv < MAXLOG; lv++) seg[lv] = segtree(res[lv]);
	}
	S bottom_k_sum(int l, int r, int k) const {
		assert(0 <= l && l <= r && r <= n);
		assert(0 <= k && k <= r - l);
		if (l == r || k == 0) return e();
		S res = e();
		for (int level = MAXLOG - 1; level >= 0; level--) {
			int l0 = bit[level].rank0(l), r0 = bit[level].rank0(r);
			if (r0 - l0 <= k) {
				if (l0 < r0) res = op(res, seg[level].prod(l0, r0));
				k -= r0 - l0;
				l += bit[level].rank0() - l0;
				r += bit[level].rank0() - r0;
			} else {
				l = l0, r = r0;
			}
		}
		if (k > 0 && l < r) {
			// check
			res = op(res, seg[0].prod(l, l + k));
		}
		return res;
	}
	S top_k_sum(int l, int r, int k) const {
		assert(0 <= l && l <= r && r <= n);
		assert(0 <= k && k <= r - l);
		if (l == r || k == 0) return e();
		S res = e();
		for (int level = MAXLOG - 1; level >= 0; level--) {
			int l0 = bit[level].rank0(l), r0 = bit[level].rank0(r);
			int l1 = l + bit[level].rank0() - l0;
			int r1 = r + bit[level].rank0() - r0;
			if (r1 - l1 <= k) {
				if (l1 < r1) res = op(res, seg[level].prod(l1, r1));
				k -= r1 - l1;
				l = l0, r = r0;
			} else {
				l = l1, r = r1;
			}
		}
		if (k > 0 && l < r) {
			// check
			res = op(res, seg[0].prod(r - k, r));
		}
		return res;
	}
	template <class F> std::pair<int, S> max_bottom(int l, int r, F f) {
		assert(0 <= l && l <= r && r <= n);
		assert(f(e()));
		if (l == r) return {0, e()};
		int sz = 0;
		S res = e();
		for (int level = MAXLOG - 1; level >= 0; level--) {
			int l0 = bit[level].rank0(l), r0 = bit[level].rank0(r);
			if (f(op(res, seg[level].prod(l0, r0)))) {
				sz += r0 - l0;
				res = op(res, seg[level].prod(l0, r0));
				l += bit[level].rank0() - l0;
				r += bit[level].rank0() - r0;
			} else {
				l = l0, r = r0;
			}
		}
		if (l < r) {
			// check
			auto g = [&](S x) {
				return f(op(res, x));
			};
			int lr = std::min(r, seg[0].max_right(l, g));
			sz += lr - l;
			res = op(res, seg[0].prod(l, lr));
		}
		return {sz, res};
	}
	template <class F> std::pair<int, S> min_top(int l, int r, F f) {
		assert(0 <= l && l <= r && r <= n);
		assert(f(e()));
		if (l == r) return {0, e()};
		int sz = 0;
		S res = e();
		for (int level = MAXLOG - 1; level >= 0; level--) {
			int l0 = bit[level].rank0(l), r0 = bit[level].rank0(r);
			int l1 = l + bit[level].rank0() - l0;
			int r1 = r + bit[level].rank0() - r0;
			if (f(op(res, seg[level].prod(l1, r1)))) {
				sz += r1 - l1;
				res = op(res, seg[level].prod(l1, r1));
				l = l0, r = r0;
			} else {
				l = l1, r = r1;
			}
		}
		if (l < r) {
			// check
			auto g = [&](S x) {
				return f(op(res, x));
			};
			int lr = std::max(r, seg[0].min_left(r, g));
			sz += r - lr;
			res = op(res, seg[0].prod(lr, r));
		}
		return {sz, res};
	}
	S rectangle_sum(int i0, int i1, const T& j0, const T& j1) const {
		assert(0 <= i0 && i0 <= i1 && i1 <= n);
		assert(T(0) <= j0 && j0 <= j1 && j1 <= T(1) << MAXLOG);
		if (i0 == i1 || j0 == j1) return e();
		S res = e();
		auto dfs = [&](auto self, int t, int l, int r, T mn, T mx) -> void {
			if (r <= l || mx <= j0 || j1 <= mn) return;
			if (j0 <= mn && mx <= j1 && t < MAXLOG) {
				res = op(res, seg[t].prod(l, r));
				return;
			}
			assert(t > 0);
			t--;
			int z0 = bit[t].rank0(l), z1 = bit[t].rank0(r);
			T md = mn + (T(1) << t);
			self(self, t, z0, z1, mn, md);
			self(self, t, bit[t].rank0() + l - z0, bit[t].rank0() + r - z1, md,
				 mx);
		};
		dfs(dfs, MAXLOG, i0, i1, 0, T(1) << MAXLOG);
		return res;
	}
};
}  // namespace cho
