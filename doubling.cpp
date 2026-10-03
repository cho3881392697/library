#include <bits/stdc++.h>

// 工事中
namespace cho {

template <class S, auto op, auto e> struct doubling {
	std::vector<S> tb;
	doubling(S one) : tb{one} {};
	S exp2(int x) {
		while (tb.size() <= x) {
			tb.push_back(op(tb.back(), tb.back()));
		}
		return tb[x];
	}
	S pow(long long x) {
		S res = e();
		for (int t = 0; x > 0; t++, x >>= 1) {
			if (x & 1) res = op(res, exp2(t));
		}
		return res;
	}
};

}  // namespace cho
