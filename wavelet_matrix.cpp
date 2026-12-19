#include <bits/stdc++.h>
#include <atcoder/segtree>

namespace cho {
struct bit_vector {
	int zeros;
	std::vector<uint64_t> block;
	std::vector<int> count;
	bit_vector() {};
	bit_vector(int n)
		: zeros(n), block((n >> 6) + 1, 0), count((n >> 6) + 1, 0) {};
	void set(const int i) {
		block[i >> 6] |= (1ULL << (i & 63));
	}
	bool operator[](int i) const {
		return (block[i >> 6] >> (i & 63)) & 1;
	}
	void build() {
		for (int i = 1; i < (int)block.size(); i++) {
			count[i] = count[i - 1] + std::popcount(block[i - 1]);
		}
		zeros -= count.back() + std::popcount(block.back());
	}
	int rank0(int i) const {
		return i - (count[i >> 6] +
					std::popcount(block[i >> 6] & ((1ULL << (i & 63)) - 1)));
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
	wavelet_matrix(std::vector<T> v) : n(v.size()) {
		bit.fill(bit_vector(n));
		std::vector<T> nx(n);
		for (int lv = MAXLOG - 1; lv >= 0; lv--) {
			int l = 0, r = n;
			for (int i = 0; i < n; i++) {
				if ((v[i] >> lv) & 1) bit[lv].set(i), nx[--r] = v[i];
				else nx[l++] = v[i];
			}
			bit[lv].build();
			reverse(nx.begin() + l, nx.end());
			swap(v, nx);
		}
	}
	static constexpr int ln() {
		return MAXLOG;
	}
	T k_th_smallest(int l, int r, int k) const {
		assert(0 <= l && l <= r && r <= n);
		assert(0 <= k && k < r - l);
		T res = 0;
		for (int lv = MAXLOG - 1; lv >= 0; lv--) {
			int a = bit[lv].rank0(l), b = bit[lv].rank0(r);
			if (b - a <= k) {
				l += bit[lv].rank0() - a, r += bit[lv].rank0() - b;
				k -= b - a, res |= T(1) << lv;
			} else {
				l = a, r = b;
			}
		}
		return res;
	}
	T k_th_largest(int l, int r, int k) const {
		return k_th_smallest(l, r, r - l - k - 1);
	}
	int freq_count(int l, int r, const T& upper) const {
		assert(0 <= l && l <= r && r <= n && T(0) <= upper);
		if ((upper >> (MAXLOG - 1)) > 1) return r - l;
		int ret = 0;
		for (int lv = MAXLOG - 1; lv >= 0 && l < r; lv--) {
			int a = bit[lv].rank0(l), b = bit[lv].rank0(r);
			if ((upper >> lv) & 1) {
				l += bit[lv].rank0() - a, r += bit[lv].rank0() - b;
				ret += b - a;
			} else {
				l = a, r = b;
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
		seg.fill(segtree(n));
	}
	wm_segtree(const std::vector<T>& v, const std::vector<S>& val) : wm(v) {
		set_vector(val);
	}
	void set_vector(std::vector<S> v) {
		assert((int)v.size() == n);
		std::vector<S> nx(n, e());
		for (int lv = MAXLOG - 1; lv >= 0; lv--) {
			std::array<int, 2> p = {0, bit[lv].rank0()};
			for (int i = 0; i < n; i++) nx[p[bit[lv][i]]++] = v[i];
			swap(v, nx);
			seg[lv] = segtree(v);
		}
	}
	void set(int i, S x) {
		assert(0 <= i && i < n);
		for (int lv = MAXLOG - 1; lv >= 0; lv--) {
			if (bit[lv][i]) i += bit[lv].rank0() - bit[lv].rank0(i);
			else i = bit[lv].rank0(i);
			seg[lv].set(i, x);
		}
	}
	template <bool REV> S k_sum(int l, int r, int k) const {
		assert(0 <= l && l <= r && r <= n && 0 <= k && k <= r - l);
		S res = e();
		for (int lv = MAXLOG - 1; lv >= 0 && k; lv--) {
			int a = bit[lv].rank0(l), b = bit[lv].rank0(r);
			if constexpr (REV) {
				a = l + bit[lv].rank0() - a;
				b = r + bit[lv].rank0() - b;
			}
			if (b - a <= k) {
				if (a < b) res = op(res, seg[lv].prod(a, b));
				k -= b - a;
				l += bit[lv].rank0() - a, r += bit[lv].rank0() - b;
			} else l = a, r = b;
		}
		if (k) {
			if constexpr (REV) res = op(res, seg[0].prod(r - k, r));
			else res = op(res, seg[0].prod(l, l + k));
		}
		return res;
	}
	S bottom_k_sum(int l, int r, int k) const {
		return k_sum<false>(l, r, k);
	}
	S top_k_sum(int l, int r, int k) const {
		return k_sum<true>(l, r, k);
	}
	template <bool REV, class F>
	std::pair<int, S> max_sum(int l, int r, F f) const {
		assert(0 <= l && l <= r && r <= n);
		assert(f(e()));
		int sz = 0;
		S res = e();
		for (int lv = MAXLOG - 1; lv >= 0 && l < r; lv--) {
			int a = bit[lv].rank0(l), b = bit[lv].rank0(r);
			if constexpr (REV) {
				a = l + (bit[lv].rank0() - a);
				b = r + (bit[lv].rank0() - b);
			}
			S nx = op(res, seg[lv].prod(a, b));
			if (f(nx)) {
				sz += b - a, res = nx;
				l += bit[lv].rank0() - a, r += bit[lv].rank0() - b;
			} else l = a, r = b;
		}
		if (l < r) {
			auto g = [&](S x) {
				return f(op(res, x));
			};
			if constexpr (REV) l = std::max(l, seg[0].min_left(r, g));
			else r = std::min(r, seg[0].max_right(l, g));
			sz += r - l, res = op(res, seg[0].prod(l, r));
		}
		return {sz, res};
	}
	template <class F> std::pair<int, S> max_bottom(int l, int r, F f) const {
		return max_sum<false>(l, r, f);
	}
	template <class F> std::pair<int, S> min_top(int l, int r, F f) const {
		return max_sum<true>(l, r, f);
	}
	S rectangle_sum(int i0, int i1, const T& j0, const T& j1) const {
		assert(0 <= i0 && i0 <= i1 && i1 <= n);
		assert(T(0) <= j0 && j0 <= j1 && j1 <= T(1) << MAXLOG);
		if (i0 == i1 || j0 == j1) return e();
		S res = e();
		auto dfs = [&](auto self, int t, int l, int r, T d, T u) -> void {
			if (r <= l || u <= j0 || j1 <= d) return;
			if (j0 <= d && u <= j1 && t < MAXLOG) {
				res = op(res, seg[t].prod(l, r));
				return;
			}
			t--;
			int a = bit[t].rank0(l), b = bit[t].rank0(r);
			T m = d + (T(1) << t);
			self(self, t, a, b, d, m);
			self(self, t, bit[t].rank0() + l - a, bit[t].rank0() + r - b, m, u);
		};
		dfs(dfs, MAXLOG, i0, i1, 0, T(1) << MAXLOG);
		return res;
	}
};
}  // namespace cho
