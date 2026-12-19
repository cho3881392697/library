#include <bits/stdc++.h>

namespace cho {
auto mod_of_linear(long long n, long long m, long long a, long long b) {
	using ll = long long;
	using i128 = __int128_t;
	assert(n > 0 && m > 0);
	std::vector<std::array<ll, 3>> runs;
	a %= m;
	b %= m;
	if (a < 0) a += m;
	if (b < 0) b += m;

	// a*i mod m を符号付きで見て、絶対値が最小の公差を選ぶ。
	const ll d = std::sqrt(n);
	ll dx = 1, dy = m;
	for (ll i = 1; i <= d; i++) {
		ll v = i128(a) * i % m;
		if (v > m - v) v -= m;
		if (std::abs(v) < std::abs(dy)) {
			dx = i;
			dy = v;
			if (dy == 0) break;
		}
	}

	// k mod dx ごとに、剰余が 0 または m-1 を越える直前で区切る。
	for (ll r = 0; r < dx; r++) {
		ll x = r, y = (i128(a) * r + b) % m;
		ll rem = (n - 1 - r) / dx + 1;
		while (rem > 0) {
			ll len = rem;
			if (dy > 0) len = std::min(len, (m - 1 - y) / dy + 1);
			if (dy < 0) len = std::min(len, y / (-dy) + 1);
			runs.push_back({x, y, len});
			rem -= len;
			if (rem == 0) break;
			x += dx * len;
			y += dy * (len - 1);
			y += dy > 0 ? dy - m : dy + m;
		}
	}
	return std::tuple(dx, dy, std::move(runs));
}
}  // namespace cho
