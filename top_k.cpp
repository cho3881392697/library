#include <bits/stdc++.h>

namespace cho {
template <class S, int K> struct top_k {
	std::array<std::pair<S, int>, K> ar;
	top_k(const S& e) {
		ar.fill(std::pair(e, -1));
	}
	void add(S x, int id = -1) {
		std::pair<S, int> p{x, id};
		for (int i = 0; i < K; i++) {
			if (ar[i] < p) swap(ar[i], p);
		}
	}
	S operator[](int i) const {
		assert(0 <= i && i < K);
		return ar[i].first;
	}
	std::pair<S, int> get(int i) const {
		assert(0 <= i && i < K);
		return ar[i];
	}
};
}  // namespace cho
