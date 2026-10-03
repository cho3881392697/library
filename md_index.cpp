#include <bits/stdc++.h>

namespace cho {
struct linear_index {
	int bg, ed;
	linear_index() {};
	linear_index(int x, int y) : bg(x), ed(y) {};
	// i = id(j) -> i = id(j + x)
	void shift(int x) {
		bg += x, ed += x;
	}
	int operator()(int i) const {
		assert(bg <= i && i < ed);
		return i - bg;
	}
	int inverse(int i) const {
		assert(0 <= i && i < ed - bg);
		return i + bg;
	}
	int size() const {
		return ed - bg;
	}
};

template <int dim>
struct md_index {
	std::array<linear_index, dim> ar;
	template <typename... Args> md_index(Args... args) {
		static_assert(sizeof...(args) == dim * 2, "Args mismatch");
		const std::array<int, dim * 2> lr = {static_cast<int>(args)...};
		for (int i = 0; i < dim; i++) {
			ar[i] = linear_index(lr[i * 2], lr[i * 2 + 1]);
		}
	}
	template <typename... Args> int operator()(Args... args) const {
		static_assert(sizeof...(args) == dim, "Args mismatch");
		const std::array<int, dim> ind = {static_cast<int>(args)...};
		int res = 0;
		for (int i = 0; i < dim; i++) {
			res *= ar[i].size();
			res += ar[i](ind[i]);
		}
		return res;
	}
	std::array<int, dim> inverse(int x) const {
		std::array<int, dim> res;
		for (int i = dim - 1; i >= 0; i--) {
			res[i] = ar[i].inverse(x % ar[i].size());
			x /= ar[i].size();
		}
		return res;
	}
	int size() const {
		int res = 1;
		for (int i = 0; i < dim; i++) res *= ar[i].size();
		return res;
	}
};
}  // namespace cho
