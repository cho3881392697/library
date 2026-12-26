#include <bits/stdc++.h>
#include <atcoder/dsu>

namespace cho {
template <class T = int> struct retroactive_dsu {
	static constexpr T INF = std::numeric_limits<T>::max();
	std::vector<std::pair<int, T>> a;  // (親, 連結時刻)
	void access(int x) {
		auto& [p, tx] = a[x];
		while (p != -1) {
			auto& [g, tp] = a[p];
			if (tx <= tp) {
				std::swap(tx, tp);
				p = g, g = x;
			} else {
				auto& [h, tg] = a[g];
				if (tp > tg) g = h;
				else if (h != -1 && tg <= tx) {
					std::swap(tp, tg);
					g = h, h = p;
				}
				p = g;
			}
		}
	}
	T& connection_time(int u, int v) {
		access(u), access(v);
		return a[u].second;
	}
	retroactive_dsu(int n) : a(n, {0, INF}) {
		assert(n > 0);
		a[0].first = -1;
	}
	bool merge(int u, int v, T t) {
		if (u == v) return false;
		auto& time = connection_time(u, v);
		return time > t ? time = t, true : false;
	}
	bool same(int u, int v, T t = INF - 1) {
		return u == v || when(u, v) <= t;
	}
	T when(int u, int v) {
		assert(u != v);
		return connection_time(u, v);
	}
};
}  // namespace cho

namespace cho {
template <class P = int> struct priority_dsu {
	using E = std::array<int, 5>;  // u, v, y, s, pos
	using Map = std::multimap<P, E>;
	std::vector<int> par;
	Map mp;
	std::vector<typename Map::iterator> st;
	priority_dsu(int n) : par(n, -1) {};
	bool apply(int i) {
		auto& [u, v, y, s, p] = st[i]->second;
		p = i;
		int x = leader(u);
		y = leader(v);
		if (x == y) {
			y = -1;
			return false;
		}
		if (par[x] > par[y]) std::swap(x, y);
		s = par[y];
		par[x] += s;
		par[y] = x;
		return true;
	}
	void undo(int i) {
		auto& [u, v, y, s, p] = st[i]->second;
		if (y == -1) return;
		par[par[y]] -= s;
		par[y] = s;
	}
	int leader(int x) const {
		while (par[x] >= 0) x = par[x];
		return x;
	}
	bool same(int u, int v) const {
		return leader(u) == leader(v);
	}
	int size(int x) const {
		return -par[leader(x)];
	}
	bool empty() const {
		return st.empty();
	}
	P top() const {
		return mp.begin()->first;
	}
	bool merge(int u, int v, P p) {
		st.push_back(mp.emplace(p, E{u, v}));
		return apply((int)st.size() - 1);
	}
	void pop() {
		assert(!st.empty());
		int n = st.size(), l = n, r = n;
		auto itr = mp.begin();
		do {
			int j = itr->second[4];
			for (; l > j; l--) undo(l - 1);
			r--;
			swap(st[j], st[r]);
			st[j]->second[4] = j;
			itr++;
		} while (r - l > n - r);
		st.pop_back();
		mp.erase(mp.begin());
		for (int i = l; i < n - 1; i++) apply(i);
	}
};
}  // namespace cho

namespace cho {
struct range_parallel_dsu {
	std::vector<atcoder::dsu> uf;
	range_parallel_dsu(int n) {
		for (int k = 1; k <= n; k <<= 1) uf.emplace_back(n - k + 1);
	}
	// [l, l+len) <=> [r, r+len)
	void merge(int u, int v, int len) {
		if (len <= 0) return;
		int k = std::bit_width(1U * len) - 1;
		inner_merge(u, v, k);
		inner_merge(u + len - (1 << k), v + len - (1 << k), k);
	}
	bool same(int u, int v) {
		return uf[0].same(u, v);
	}
	auto& raw() {
		return uf[0];
	}
	void inner_merge(int u, int v, int k) {
		if (uf[k].same(u, v)) return;
		uf[k].merge(u, v);
		if (k <= 0) return;
		int d = 1 << (k - 1);
		inner_merge(u, v, k - 1);
		inner_merge(u + d, v + d, k - 1);
	}
};
}  // namespace cho

namespace cho {
struct rollback_dsu {
	std::vector<int> par;
	std::vector<std::pair<int, int>> history;
	rollback_dsu(int n) : par(n, -1) {};
	int leader(int x) const {
		while (par[x] >= 0) x = par[x];
		return x;
	}
	bool same(int u, int v) const {
		return leader(u) == leader(v);
	}
	int size(int x) const {
		return -par[leader(x)];
	}
	bool merge(int u, int v) {
		u = leader(u), v = leader(v);
		if (par[u] > par[v]) std::swap(u, v);
		history.emplace_back(v, par[v]);
		if (u == v) return false;
		par[u] += par[v];
		par[v] = u;
		return true;
	}
	void undo() {
		assert(!history.empty());
		auto [y, s] = history.back();
		history.pop_back();
		if (par[y] < 0) return;
		par[par[y]] -= s;
		par[y] = s;
	}
	int snapshot() const {
		return (int)history.size();
	}
	void rollback(int state = 0) {
		assert(0 <= state && state <= snapshot());
		while (snapshot() > state) undo();
	}
};
}  // namespace cho

namespace cho {
template <class S, auto op>
struct monoid_dsu {
	std::vector<int> par;
	std::vector<S> val;
	monoid_dsu(int n, S e) : par(n, -1), val(n, e) {};
	monoid_dsu(std::vector<S> v) : par(v.size(), -1), val(v) {};
	int leader(int x) {
		if (par[x] < 0) return x;
		return par[x] = leader(par[x]);
	}
	bool same(int u, int v) {
		return leader(u) == leader(v);
	}
	int size(int x) {
		return -par[leader(x)];
	}
	bool merge(int u, int v) {
		u = leader(u), v = leader(v);
		if (u == v) return false;
		if (par[u] > par[v]) std::swap(u, v);
		par[u] += par[v];
		par[v] = u;
		val[u] = op(val[u], val[v]);
		return true;
	}
	S prod(int x) {
		return val[leader(x)];
	}
	void add(int a, S x) {
		int r = leader(a);
		val[r] = op(val[r], x);
	}
};
}  // namespace cho

namespace cho {
template <class S, auto op, auto e, auto inv>
struct group_potentialized_dsu {
	std::vector<int> par;
	std::vector<S> pot;
	group_potentialized_dsu(int n) : par(n, -1), pot(n, e()) {};
	int leader(int x) {
		if (par[x] < 0) return x;
		int r = leader(par[x]);
		pot[x] = op(pot[par[x]], pot[x]);
		return par[x] = r;
	}
	bool same(int u, int v) {
		return leader(u) == leader(v);
	}
	int size(int x) {
		return -par[leader(x)];
	}
	S potential(int x) {
		leader(x);
		return pot[x];
	}
	// op(p(u), d) = p(v)
	bool merge(int u, int v, S d = e()) {
		int x = leader(u), y = leader(v);
		if (x == y) return false;
		d = op(op(pot[u], d), inv(pot[v]));
		if (par[x] > par[y]) {
			std::swap(x, y);
			d = inv(d);
		}
		par[x] += par[y];
		par[y] = x;
		pot[y] = d;
		return true;
	}
	// op(inv(p(u)), p(v))
	S diff(int u, int v) {
		return op(inv(potential(u)), potential(v));
	}
};
}  // namespace cho

namespace cho {
struct potentialized_dsu {
	std::vector<int> par;
	std::vector<long long> pot;
	potentialized_dsu(int n) : par(n, -1), pot(n, 0) {};
	int leader(int x) {
		if (par[x] < 0) return x;
		int r = leader(par[x]);
		pot[x] += pot[par[x]];
		return par[x] = r;
	}
	bool same(int u, int v) {
		return leader(u) == leader(v);
	}
	int size(int x) {
		return -par[leader(x)];
	}
	long long potential(int x) {
		leader(x);
		return pot[x];
	}
	// p(v) - p(u) = d, p(u) + d = p(v)
	bool merge(int u, int v, long long d = 0) {
		int x = leader(u), y = leader(v);
		if (x == y) return false;
		d += pot[u] - pot[v];
		if (par[x] > par[y]) {
			std::swap(x, y);
			d = -d;
		}
		par[x] += par[y];
		par[y] = x;
		pot[y] = d;
		return true;
	}
	// p(v) - p(u)
	long long diff(int u, int v) {
		return potential(v) - potential(u);
	}
};
}  // namespace cho

namespace cho {
struct partially_persistent_dsu {
	std::vector<int> par, var;
	int current;
	partially_persistent_dsu(int n) : par(n, -1), var(n, 2e9), current(0) {};
	int leader(int x, int t = 2e9) const {
		while (par[x] >= 0 && var[x] <= t) x = par[x];
		return x;
	}
	bool same(int u, int v, int t = 2e9) const {
		return leader(u, t) == leader(v, t);
	}
	int when(int u, int v) const {
		int t = 0;
		while (u != v) {
			if (var[u] > var[v]) std::swap(u, v);
			if (par[u] < 0) return -1;
			t = var[u];
			u = par[u];
		}
		return t;
	}
	// 併合に成功したときだけ時刻を進める。
	bool merge(int u, int v) {
		u = leader(u), v = leader(v);
		if (u == v) return false;
		if (par[u] > par[v]) std::swap(u, v);
		par[u] += par[v];
		par[v] = u;
		var[v] = ++current;
		return true;
	}
	int now() const {
		return current;
	}
};
}  // namespace cho

namespace cho {
struct movable_dsu {
	atcoder::dsu uf;
	std::vector<int> id, sz;
	movable_dsu(int n) : uf(n), id(n), sz(n, 1) {
		std::iota(id.begin(), id.end(), 0);
	}
	// 集合の内部 ID を返す。要素番号としては使えない。
	int leader(int x) {
		return uf.leader(id[x]);
	}
	bool same(int u, int v) {
		return leader(u) == leader(v);
	}
	int size(int x) {
		return sz[leader(x)];
	}
	bool merge(int u, int v) {
		u = leader(u), v = leader(v);
		if (u == v) return false;
		sz[uf.merge(u, v)] = sz[u] + sz[v];
		return true;
	}
	// u だけを v の集合に移す
	bool move(int u, int v) {
		int x = leader(u), y = leader(v);
		if (x == y) return false;
		sz[x]--, sz[y]++;
		id[u] = y;
		return true;
	}
	std::vector<std::vector<int>> groups() {
		std::vector<std::vector<int>> res(id.size());
		for (int i = 0; i < (int)id.size(); i++) res[leader(i)].push_back(i);
		std::erase_if(res, [](const auto& v) {
			return v.empty();
		});
		return res;
	}
};
}  // namespace cho

namespace cho {
struct incremental_bridge_connectivity {
	atcoder::dsu cc;
	std::vector<int> par, edge, rep, sz, seen;
	std::vector<bool> bridge;
	int bridges = 0, stamp = 0;
	incremental_bridge_connectivity(int n)
		: cc(n), par(n, -1), edge(n, -1), rep(n), sz(n, 1), seen(n) {
		std::iota(rep.begin(), rep.end(), 0);
	}
	// 二辺連結成分の代表元
	int leader(int x) {
		while (rep[x] != x) {
			rep[x] = rep[rep[x]];
			x = rep[x];
		}
		return x;
	}
	bool same(int u, int v) {
		return cc.same(u, v);
	}
	bool two_edge_connected(int u, int v) {
		return leader(u) == leader(v);
	}
	// 二辺連結成分の頂点数
	int size(int x) {
		return sz[leader(x)];
	}
	int bridge_count() const {
		return bridges;
	}
	bool is_bridge(int id) const {
		return bridge[id];
	}
	// 橋の森で u から根までの向きを反転し、u を v の子にする。
	void attach(int u, int v, int id) {
		while (u != -1) {
			int p = par[u];
			par[u] = v;
			std::swap(edge[u], id);
			v = u;
			u = p == -1 ? -1 : leader(p);
		}
	}
	// 両端から交互に親をたどり、最初に 2 回訪れた頂点を返す。
	int lca(int u, int v) {
		stamp++;
		while (true) {
			if (u != -1) {
				if (seen[u] == stamp) return u;
				seen[u] = stamp;
				u = par[u];
				if (u != -1) u = leader(u);
			}
			std::swap(u, v);
		}
	}
	void contract(int u, int r) {
		while (u != r) {
			bridge[edge[u]] = false;
			bridges--;
			sz[r] += sz[u];
			rep[u] = r;
			u = leader(par[u]);
		}
	}
	// 追加順に 0 始まりの辺番号を返す。自己ループ・多重辺も可。
	int add_edge(int u, int v) {
		int id = (int)bridge.size();
		bridge.push_back(false);
		u = leader(u), v = leader(v);
		if (u == v) return id;
		if (!same(u, v)) {
			if (cc.size(u) > cc.size(v)) std::swap(u, v);
			attach(u, v, id);
			cc.merge(u, v);
			bridge[id] = true;
			bridges++;
		} else {
			int r = lca(u, v);
			contract(u, r);
			contract(v, r);
		}
		return id;
	}
};
}  // namespace cho
