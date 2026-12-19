#include <bits/stdc++.h>

namespace cho {
struct hash_2611 {
	using hs = hash_2611;
	using u64 = uint64_t;
	using u128 = __uint128_t;

	static constexpr u64 mod = (1ull << 61) - 1;
	u64 x;

	hash_2611() : x(0) {};
	explicit hash_2611(u64 a) : x(a % mod) {};
	auto operator<=>(const hs& p) const = default;

	hs& operator+=(const hs& p) {
		if ((x += p.x) >= mod) x -= mod;
		return *this;
	}
	hs& operator-=(const hs& p) {
		if ((x += mod - p.x) >= mod) x -= mod;
		return *this;
	}
	hs& operator*=(const hs& p) {
		u128 c = u128(x) * p.x;
		x = u64(c >> 61) + u64(c & mod);
		if (x >= mod) x -= mod;
		return *this;
	}
	hs& operator/=(const hs& p) {
		*this *= p.inv();
		return *this;
	}

	hs operator-() const {
		return hs() - *this;
	}
	hs operator+(const hs& p) const {
		return hs(*this) += p;
	}
	hs operator-(const hs& p) const {
		return hs(*this) -= p;
	}
	hs operator*(const hs& p) const {
		return hs(*this) *= p;
	}
	hs operator/(const hs& p) const {
		return hs(*this) /= p;
	}
	hs pow(u64 n) const {
		hs r = hs(1), m = *this;
		while (n) {
			if (n & 1) r *= m;
			m *= m;
			n >>= 1;
		}
		return r;
	}
	hs inv() const {
		return pow(mod - 2);
	}
	static hs gen_base() {
		std::mt19937_64 mt(
			std::chrono::steady_clock::now().time_since_epoch().count());
		return hs(mt() % (mod - 3) + 2);
	}
};
};	// namespace cho

namespace cho {
template <class hash = hash_2611>
struct rolling_hash {
	inline static hash base = hash::gen_base();
	inline static std::vector<hash> pw{hash(1)};
	static void expand_pw(int n) {
		if ((int)pw.size() < n) {
			int b = pw.size();
			pw.resize(n);
			for (int i = b; i < n; i++) pw[i] = pw[i - 1] * base;
		}
	}
	int n;
	std::vector<hash> hs;
	rolling_hash() {};
	template <class V> rolling_hash(const V& s) : n(s.size()), hs(n + 1) {
		expand_pw(n + 1);
		for (int i = 0; i < n; i++) {
			hs[i + 1] = hs[i] * base + hash(s[i]);
		}
	}
	int size() const {
		return n;
	}
	hash get(int l, int r) const {
		return hs[r] - hs[l] * pw[r - l];
	}
	template <class V> static hash get_hash(const V& s) {
		hash r = hash(0);
		for (auto x : s) r = r * base + hash(x);
		return r;
	}
	static hash unite(hash a, hash b, long long b_sz) {
		if ((int)pw.size() > b_sz) return a * pw[b_sz] + b;
		return a * base.pow(b_sz) + b;
	}
	static int lcp(const rolling_hash& a,
				   int sa,
				   const rolling_hash& b,
				   int sb) {
		int ok = 0, ng = std::min(a.size() - sa, b.size() - sb) + 1;
		while (ok + 1 < ng) {
			int md = (ok + ng) >> 1;
			(a.get(sa, sa + md) == b.get(sb, sb + md) ? ok : ng) = md;
		}
		return ok;
	}
	// a < b -> -1, a == b -> 0, a > b -> 1
	// 各要素は非負かつ最小の MOD 未満であること
	static int strcmp(const rolling_hash& a,
					  int la,
					  int ra,
					  const rolling_hash& b,
					  int lb,
					  int rb) {
		int n = std::min({lcp(a, la, b, lb), ra - la, rb - lb});
		if (la + n == ra && lb + n == rb) return 0;
		if (la + n == ra) return -1;
		if (lb + n == rb) return 1;
		return (a.get(la + n, la + n + 1) < b.get(lb + n, lb + n + 1)) ? -1 : 1;
	}
};
}  // namespace cho

namespace cho {
struct hash_N {
	using hs = hash_N;
	using u32 = uint32_t;
	using u64 = uint64_t;

	static constexpr int N = 3;
	// openssl prime -generate -bits 30
	static constexpr std::array<u32, N> mod{1022024203, 1058729783, 1067111351};

	std::array<u32, N> x;

	hash_N() : x{} {};
	explicit hash_N(u64 a) {
		for (int i = 0; i < N; i++) x[i] = a % mod[i];
	}
	auto operator<=>(const hs& p) const = default;

	hs& operator+=(const hs& p) {
		for (int i = 0; i < N; i++)
			if ((x[i] += p.x[i]) >= mod[i]) x[i] -= mod[i];
		return *this;
	}
	hs& operator-=(const hs& p) {
		for (int i = 0; i < N; i++)
			if ((x[i] += mod[i] - p.x[i]) >= mod[i]) x[i] -= mod[i];
		return *this;
	}
	hs& operator*=(const hs& p) {
		for (int i = 0; i < N; i++) x[i] = 1ULL * x[i] * p.x[i] % mod[i];
		return *this;
	}
	hs& operator/=(const hs& p) {
		return *this = *this * p.inv();
	}
	hs operator-() const {
		return hs() - *this;
	}
	hs operator+(const hs& p) const {
		return hs(*this) += p;
	}
	hs operator-(const hs& p) const {
		return hs(*this) -= p;
	}
	hs operator*(const hs& p) const {
		return hs(*this) *= p;
	}
	hs operator/(const hs& p) const {
		return hs(*this) /= p;
	}

	constexpr static u32 pow_mod(u64 x, u64 n, u32 m) {
		u64 r = 1;
		while (n) {
			if (n & 1) r = r * x % m;
			x = x * x % m;
			n >>= 1;
		}
		return r;
	}
	hs pow(u64 n) const {
		hs r;
		for (int i = 0; i < N; i++) r.x[i] = pow_mod(x[i], n, mod[i]);
		return r;
	}
	hs inv() const {
		hs r;
		for (int i = 0; i < N; i++) r.x[i] = pow_mod(x[i], mod[i] - 2, mod[i]);
		return r;
	}

	static hs gen_base() {
		std::mt19937_64 mt(
			std::chrono::steady_clock::now().time_since_epoch().count());
		hs r;
		for (int i = 0; i < N; i++) r.x[i] = mt() % (mod[i] - 3) + 2;
		return r;
	}
};
}  // namespace cho
