#include <bits/stdc++.h>

namespace cho {
std::vector<int> prime_table(int n) {
	std::vector<int> p(n + 1, -1);
	for (int i = 2; i * i <= n; i++) {
		if (p[i] != -1) continue;
		for (int j = i * i; j <= n; j += i) p[j] = i;
	}
	return p;
}

// F(n) = sum_{d|n} f(d) -> f(n) = sum_{d|n} mobius(n/d)*F(d)
// F(d) = sum_{d|n} f(n) -> f(d) = sum_{d|n} mobius(n/d)*F(n)
std::vector<int> mobius_table(int n) {
	auto p = prime_table(n);
	std::vector<int> m(n + 1, 1);
	m[0] = 0;
	for (int i = 2; i <= n; i++) {
		if (p[i] != -1) continue;
		m[i] = -1;
		for (int j = i * 2; j <= n; j += i) {
			if ((j / i) % i == 0) m[j] = 0;
			else m[j] *= -1;
		}
	}
	return m;
}

std::set<int> prime_set(int n) {
	std::set<int> res;
	auto p = prime_table(n);
	for (int i = 2; i <= n; i++) {
		if (p[i] == -1) res.insert(i);
	}
	return res;
}

std::vector<int> prime_list(int n) {
	std::vector<int> res;
	auto p = prime_table(n);
	for (int i = 2; i <= n; i++) {
		if (p[i] == -1) res.push_back(i);
	}
	return res;
}

std::map<int, int> table_factor(int n) {
	const static std::vector<int> table = prime_table(1e7);
	assert(n <= 1e7);
	std::map<int, int> res;
	while (n > 1) {
		if (table[n] == -1) {
			res[n]++;
			break;
		}
		res[table[n]]++;
		n /= table[n];
	}
	return res;
}

std::vector<int> all_factors(int n) {
	assert(n <= 1e7);
	std::vector<int> res = {1};
	int sz = 1;
	for (auto [x, ad] : table_factor(n)) {
		for (int i = 0; i < ad * sz; i++) {
			res.push_back(res[i] * x);
		}
		sz *= ad + 1;
	}
	return res;
}
}  // namespace cho
