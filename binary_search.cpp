#include <bits/stdc++.h>

namespace cho {
template <class T, class F> std::array<T, 2> b_search(T dw, T up, const F& f) {
	bool f_dw = f(dw);
	assert(f(up) != f_dw);
	while (dw + 1 < up) {
		T md = (dw + up) / 2;
		if (f_dw == f(md)) dw = md;
		else up = md;
	}
	return {dw, up};
}
template <class T, class F> std::array<T, 2> exp_search(T dw, const F& f) {
	bool f_dw = f(dw);
	T d = 1;
	while (f(dw + d) == f_dw) {
		dw += d, d += d;
	}
	return b_serach(dw, dw + d, f, f_dw);
}

// [l, r]
template <auto f, class T, bool MINIMIZE = true>
std::pair<long long, T> fibonacci_search(long long l, long long r) {
	static_assert(
		std::is_convertible_v<decltype(f), std::function<T(long long)>>,
		"f must work as T(long long)");
	assert(l <= r);
	long long a = l - 1, x, b;
	{
		long long s = 1, t = 2;
		while (t < r - l + 2) {
			std::swap(s += t, t);
		}
		x = a + t - s;
		b = a + t;
	}
	T fx = f(x), fy;
	while (a + b != 2 * x) {
		long long y = a + b - x;
		if (r < y || (fy = f(y), MINIMIZE ? fx < fy : fx > fy)) {
			b = a;
			a = y;
		} else {
			a = x;
			x = y;
			fx = fy;
		}
	}
	return {x, fx};
}
}  // namespace cho

template <typename T, bool GETMIN = true>
std::pair<long long, T> golden_section_search(
	const std::function<T(long long)>& f,
	long long lx,
	long long rx) {
	assert(lx <= rx);
	long long a = lx - 1, x, b;
	{
		long long s = 1, t = 2;
		while (t < rx - lx + 2) {
			std::swap(s += t, t);
		}
		x = a + t - s;
		b = a + t;
	}
	T fx = f(x), fy;
	while (a + b != 2 * x) {
		long long y = a + b - x;
		if (rx < y || (fy = f(y), GETMIN ? fx < fy : fx > fy)) {
			b = a;
			a = y;
		} else {
			a = x;
			x = y;
			fx = fy;
		}
	}
	return {x, fx};
}

int main() {
	auto f = [&](long long i) -> int {
		return i;
	};
	auto [x, y] = cho::fibonacci_search<f, int, true>(0, 10);
}
