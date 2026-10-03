#include <bits/stdc++.h>

namespace cho {
template <class S, auto op, auto e> struct segtree_2D {
	int id(int h, int w) const {
		return h * 2 * W + w;
	}
	void init(int h, int w) {
		H = W = 1;
		while (H < h) H <<= 1;
		while (W < w) W <<= 1;
		seg.assign(4 * H * W, e());
	}

	int H, W;
	std::vector<S> seg;
	segtree_2D() {};
	segtree_2D(int h, int w) {
		init(h, w);
	}
	segtree_2D(const std::vector<std::vector<S>>& vv) {
		assert(0 < vv.size() && 0 < vv[0].size());
		int h = vv.size(), w = vv[0].size();
		init(h, w);
		for (int i = 0; i < h; i++) {
			for (int j = 0; j < w; j++) {
				seg[id(i + H, j + W)] = vv[i][j];
			}
		}
		for (int j = W; j < 2 * W; j++) {
			for (int i = H - 1; i; i--) {
				seg[id(i, j)] = op(seg[id(2 * i, j)], seg[id(2 * i + 1, j)]);
			}
		}
		for (int i = 0; i < 2 * H; i++) {
			for (int j = W - 1; j; j--) {
				seg[id(i, j)] = op(seg[id(i, 2 * j)], seg[id(i, 2 * j + 1)]);
			}
		}
	}
	S get(int h, int w) const {
		return seg[id(h + H, w + W)];
	}
	void set(int h, int w, const S& x) {
		h += H, w += W;
		seg[id(h, w)] = x;
		for (int i = h >> 1; i; i >>= 1) {
			seg[id(i, w)] = op(seg[id(2 * i, w)], seg[id(2 * i + 1, w)]);
		}
		for (; h; h >>= 1) {
			for (int j = w >> 1; j; j >>= 1) {
				seg[id(h, j)] = op(seg[id(h, 2 * j)], seg[id(h, 2 * j + 1)]);
			}
		}
	}
	S _inner_prod(int h, int w1, int w2) {
		S res = e();
		for (; w1 < w2; w1 >>= 1, w2 >>= 1) {
			if (w1 & 1) res = op(res, seg[id(h, w1++)]);
			if (w2 & 1) res = op(res, seg[id(h, --w2)]);
		}
		return res;
	}
	S prod(int h1, int w1, int h2, int w2) {
		assert(0 <= h1 && h1 <= h2 && h2 <= H);
		assert(0 <= w1 && w1 <= w2 && w2 <= W);
		if (h1 >= h2 || w1 >= w2) return e();
		S res = e();
		h1 += H, h2 += H, w1 += W, w2 += W;
		for (; h1 < h2; h1 >>= 1, h2 >>= 1) {
			if (h1 & 1) res = op(res, _inner_prod(h1++, w1, w2));
			if (h2 & 1) res = op(res, _inner_prod(--h2, w1, w2));
		}
		return res;
	}
};
}  // namespace cho
