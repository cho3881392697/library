#include <bits/stdc++.h>

namespace cho {
struct interval_set {
	using ll = long long;
	using key_t = std::array<ll, 2>;
	static constexpr auto INF = std::numeric_limits<ll>::max();
	static constexpr auto MINF = std::numeric_limits<ll>::min();
	std::set<key_t> mp;
	ll sz;
	interval_set() : mp({{MINF, MINF}}), sz(0) {};

	// (*itr)[0] < x
	auto get_itr(ll x) const {
		return prev(mp.lower_bound(key_t{x, MINF}));
	}

	// (*itr)[0] <= x
	auto get_itr_upper(ll x) const {
		return prev(mp.lower_bound(key_t{x, INF}));
	}

	// [l, r)
	void insert(ll l, ll r) {
		auto itr = get_itr(l);
		{
			auto [bl, br] = *itr;
			assert(bl < l);
			if (l <= br) {
				if (r <= br) return;
				itr = mp.erase(itr);
				sz -= br - bl;
				l = bl;
			} else itr++;
		}
		while (itr != mp.end()) {
			auto [bl, br] = *itr;
			assert(l <= bl);
			if (r < bl) break;
			itr = mp.erase(itr);
			sz -= br - bl;
			if (r < br) r = br;
		}
		mp.insert(itr, key_t{l, r});
		sz += r - l;
	}

	void add(ll i) {
		insert(i, i + 1);
	}

	// 自信なし
	void erase(ll l, ll r) {
		auto itr = get_itr(l);
		{
			auto [bl, br] = *itr;
			assert(bl < l);
			if (l < br) {
				itr = mp.erase(itr);
				if (r < br) {
					itr = mp.insert(itr, key_t{r, br});
					itr = mp.insert(itr, key_t{bl, l});
					sz -= r - l;
					return;
				}
				itr = mp.insert(itr, key_t{bl, l});
				sz -= br - l;
			}
			itr++;
		}
		while (itr != mp.end()) {
			auto [bl, br] = *itr;
			if (r <= bl) break;
			if (br <= r) {
				itr = mp.erase(itr);
				sz -= br - bl;
			} else {
				itr = mp.erase(itr);
				itr = mp.insert(itr, key_t{r, br});
				sz -= r - bl;
				break;
			}
		}
	}

	void del(ll i) {
		erase(i, i + 1);
	}

	ll mex(ll i = 0) const {
		auto itr = get_itr_upper(i);
		assert((*itr)[0] <= i);
		if (i < (*itr)[1]) return (*itr)[1];
		return i;
	}

	bool contains(ll i) const {
		auto itr = get_itr_upper(i);
		assert((*itr)[0] <= i);
		return i < (*itr)[1];
	}

	bool contains(ll l, ll r) const {
		auto itr = get_itr_upper(l);
		assert((*itr)[0] <= l);
		return r <= (*itr)[1];
	}

	ll size() const {
		return sz;
	}

	ll size(ll i) const {
		auto itr = get_itr_upper(i);
		assert((*itr)[0] <= i);
		if (i < (*itr)[1]) return (*itr)[1] - (*itr)[0];
		return 0;
	}

	auto begin() const {
		return next(mp.begin());
	}

	auto end() const {
		return mp.end();
	}
};
}  // namespace cho
