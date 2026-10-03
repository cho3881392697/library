#include "wavelet_matrix.cpp"

namespace cho {
template <class S, auto op, auto e, class T = long long> struct rectangle_sum {
	static constexpr int MAX_LOG = 20;	// 要素数1048576-1以下
	int n;
	std::vector<S> data;
	cho::wm_segtree<S, op, e, T, MAX_LOG> wm;
	std::vector<std::pair<T, T>> xy;
	std::vector<T> cy;
	std::vector<int> rev;
	rectangle_sum(const std::vector<T>& x, const std::vector<T>& y)
		: rectangle_sum(x, y, std::vector<S>(x.size(), e())) {};
	rectangle_sum(const std::vector<T>& x,
				  const std::vector<T>& y,
				  const std::vector<S>& raw)
		: n(x.size()), data(n), xy(n), cy(y), rev(n) {
		assert((int)y.size() == n && (int)raw.size() == n);
		std::sort(cy.begin(), cy.end());
		cy.erase(std::unique(cy.begin(), cy.end()), cy.end());
		std::vector<int> ord(n);
		std::iota(ord.begin(), ord.end(), 0);
		std::sort(ord.begin(), ord.end(), [&](int i, int j) {
			if (x[i] == x[j]) return y[i] < y[j];
			return x[i] < x[j];
		});
		std::vector<int> py(n);
		for (int i = 0; i < n; i++) {
			xy[i] = {x[ord[i]], y[ord[i]]};
			data[i] = raw[ord[i]];
			py[i] = y_idx(y[ord[i]]);
			rev[ord[i]] = i;
		}
		wm = cho::wm_segtree<S, op, e, T, MAX_LOG>(py, data);
	};
	int idx(T x, T y) const {
		return std::lower_bound(xy.begin(), xy.end(), std::pair(x, y)) -
			   xy.begin();
	}
	int y_idx(T y) const {
		return std::lower_bound(cy.begin(), cy.end(), y) - cy.begin();
	}
	void set_raw(int i, const S& val) {
		data[i] = val;
		wm.set(i, val);
	}
	void add_raw(int i, const S& val) {
		// wm.add(i, val);
		data[i] = op(data[i], val);
		wm.set(i, data[i]);
	}
	void set(int i, const S& val) {
		set_raw(rev[i], val);
	}
	void add(int i, const S& val) {
		add_raw(rev[i], val);
	}
	S get(int i) const {
		return data[rev[i]];
	}
	void set(T x, T y, S val) {
		int i = idx(x, y);
		assert(i < n && xy[i] == std::pair(x, y));
		set_raw(i, val);
	}
	void add(T x, T y, S val) {
		int i = idx(x, y);
		assert(i < n && xy[i] == std::pair(x, y));
		add_raw(i, val);
	}
	S get(T x, T y) const {
		int i = idx(x, y);
		assert(i < n && xy[i] == std::pair(x, y));
		return data[i];
	}

	// [lx, rx) × [ly, ry)
	int count(T lx, T rx, T ly, T ry) const {
		assert(lx <= rx && ly <= ry);
		if (lx == rx || ly == ry) return 0;
		int i0 = idx(lx, ly), i1 = idx(rx, ly);
		return wm.freq_count(i0, i1, y_idx(ry)) -
			   wm.freq_count(i0, i1, y_idx(ly));
	}
	// 領域 [lx, rx) × [ly, ry) 内の点の総和を取得
	S prod(T lx, T rx, T ly, T ry) const {
		assert(lx <= rx && ly <= ry);
		if (lx == rx || ly == ry) return e();
		return wm.rectangle_sum(idx(lx, ly), idx(rx, ly), y_idx(ly), y_idx(ry));
	}
};
}  // namespace cho
