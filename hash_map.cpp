#include <bits/extc++.h>

namespace cho {
template <class T>
std::vector<std::pair<T, int>> frec_count(std::vector<T> v) {
	sort(v.begin(), v.end());
	std::vector<std::pair<T, int>> res;
	for (int i = 0; i < (int)v.size(); i++) {
		if (i > 0 && v[i - 1] == v[i]) res.back().second++;
		else res.emplace_back(v[i], 1);
	}
	return res;
}

// for (x, c) in v:
//   ans += hash_map[x] * c
//   hash_map[x] += c
template <class T, class M = long long>
M hash_count(std::vector<std::pair<T, M>> v) {
	sort(v.begin(), v.end(), [&](const auto& p, const auto& q) {
		return p.first < q.first;
	});
	M ans = 0, tmp = 0;
	for (int i = 0; i < (int)v.size(); i++) {
		if (i > 0 && v[i - 1].first != v[i].first) tmp = 0;
		ans += tmp * v[i].second, tmp += v[i].second;
	}
	return ans;
}

template <class K, class V>
struct static_map {
	std::vector<K> key;
	std::vector<V> val;
	std::vector<bool> c;
	int sz;
	static_map(const std::vector<K>& v)
		: key(v), val(v.size()), c(v.size()), sz(0) {
		sort(key.begin(), key.end());
		key.erase(unique(key.begin(), key.end()), key.end());
	}
	int index(const K& k) const {
		int i = lower_bound(key.begin(), key.end(), k) - key.begin();
		if (i >= (int)key.size() || key[i] != k) return -1;
		return i;
	}
	bool contains(const K& k) const {
		int i = index(k);
		return i != -1 && c[i];
	}
	std::vector<V>::reference operator[](const K& k) {
		int i = index(k);
		assert(i != -1);
		if (!c[i]) c[i] = true, sz++;
		return val[i];
	}
	void erase(const K& k) {
		int i = index(k);
		if (i == -1 || !c[i]) return;
		c[i] = false, sz--;
		val[i] = V{};
	}
	std::vector<std::pair<K, V>> get() const {
		std::vector<std::pair<K, V>> res;
		res.reserve(sz);
		for (int i = 0; i < (int)key.size(); i++) {
			if (c[i]) res.emplace_back(key[i], val[i]);
		}
		return res;
	}
	int size() const {
		return sz;
	}
};

template <class K>
struct static_set {
	std::vector<K> key;
	std::vector<bool> c;
	int sz;
	static_set(const std::vector<K>& v) : key(v), c(v.size()), sz(0) {
		sort(key.begin(), key.end());
		key.erase(unique(key.begin(), key.end()), key.end());
	}
	int index(const K& k) const {
		int i = lower_bound(key.begin(), key.end(), k) - key.begin();
		if (i >= (int)key.size() || key[i] != k) return -1;
		return i;
	}
	bool contains(const K& k) const {
		int i = index(k);
		return i != -1 && c[i];
	}
	void insert(const K& k) {
		int i = index(k);
		assert(i != -1);
		if (!c[i]) c[i] = true, sz++;
	}
	void erase(const K& k) {
		int i = index(k);
		if (i == -1 || !c[i]) return;
		c[i] = false, sz--;
	}
	std::vector<K> get() const {
		std::vector<K> res;
		res.reserve(sz);
		for (int i = 0; i < (int)key.size(); i++) {
			if (c[i]) res.emplace_back(key[i]);
		}
		return res;
	}
	int size() const {
		return sz;
	}
};

#include <bits/extc++.h>
struct hash_u64 {
	uint64_t operator()(uint64_t x) const {
		return __builtin_bswap64(x * 0x57325bbf44649447ULL);
	}
};
template <class V>
using u64_map = __gnu_pbds::gp_hash_table<uint64_t, V, hash_u64>;

template <class K, class V>
using hash_map = __gnu_pbds::gp_hash_table<K, V>;
template <class K>
using hash_set = __gnu_pbds::gp_hash_table<K, __gnu_pbds::null_type>;
}  // namespace cho
