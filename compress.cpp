#include <bits/stdc++.h>

namespace cho {
template <typename T> struct compress {
	std::vector<T> c;
	compress() {};
	compress(const std::vector<T>& raws) : c(raws) {
		build();
	};
	void build() {
		sort(c.begin(), c.end());
		c.erase(unique(c.begin(), c.end()), c.end());
	}
	void add(const T& raw) {
		c.emplace_back(raw);
	}
	int id(const T& raw) const {
		return lower_bound(c.begin(), c.end(), raw) - c.begin();
	}
	T raw(int id) const {
		return c[id];
	}
	std::vector<int> press(const std::vector<T>& v) const {
		std::vector<int> res(v.size());
		for (int i = 0; i < (int)v.size(); i++) res[i] = id(v[i]);
		return res;
	}
};
}  // namespace cho
