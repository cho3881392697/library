#include <bits/stdc++.h>

namespace cho {
template <class S, class F>
std::vector<S> lr_dp(std::vector<S>& v, const F& op) {
	int n = v.size();
	assert(2 <= n);
	std::vector<S> res(n);
	res[1] = v[0];
	for (int i = 2; i < n; i++) {
		res[i] = op(res[i - 1], v[i - 1]);
	}
	res[0] = v[n - 1];
	for (int i = n - 2; i > 0; i--) {
		res[i] = op(res[i], res[0]);
		res[0] = op(v[i], res[0]);
	}
	return res;
}
}  // namespace cho
