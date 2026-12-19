#include "splay_tree.cpp"

namespace cho {
template <class S,
		  auto op,
		  class F = std::nullptr_t,
		  auto mapping = nullptr,
		  auto composition = nullptr,
		  auto id = nullptr>
struct euler_tour_tree {
	using base_node = splay_node<S, op, F, mapping, composition, id>;
	struct node : base_node {
		int u, v;
		node(S x, int u_, int v_) : base_node(x), u(u_), v(v_) {};
		node() {};
	};
	using u64 = unsigned long long;
	int n;
	std::vector<node> vertex;
	std::unordered_map<u64, std::array<node, 2>> edge;
	euler_tour_tree() {};
	euler_tour_tree(int n_, S e) : euler_tour_tree(std::vector<S>(n_, e)) {};
	euler_tour_tree(const std::vector<S>& v) : n(v.size()), edge(n) {
		vertex.reserve(n);
		for (int i = 0; i < n; i++) vertex.emplace_back(v[i], i, i);
	}
	u64 key(int u, int v) {
		if (u > v) std::swap(u, v);
		return (u64(u) << 32) | v;
	}
	node* inner_v(int v) {
		vertex[v].splay();
		return &vertex[v];
	}
	base_node* rotate_to_front(base_node* t) {
		t->splay();
		if (!t->l) return t;
		auto l = t->l;
		l->p = t->l = nullptr;
		t->update();
		return merge(t, l);
	}
	std::pair<node*, node*> inner_split(int u, int v) {
		auto& z = edge[key(u, v)];
		auto uv = &z[u > v], vu = &z[u < v];
		uv->splay();
		if (uv->l) uv->l->p = nullptr;
		if (uv->r) uv->r->p = nullptr;
		merge(uv->r, uv->l);
		vu->splay();
		return {uv, vu};
	}
	void inner_merge(node* u, node* v) {
		v->p = u;
		u->l = nullptr, u->r = v;
		u->update();
	}

	bool call_function(int v, auto f, auto check) {
		base_node* p = inner_v(v);
		if (!check(p->prod)) return true;
		while (true) {
			if (check(p->val)) {
				auto t = static_cast<node*>(p);
				if (!f(t->u, t->v)) return false;
				p->splay();
				if (!check(p->prod)) return true;
			} else p->push();
			if (p->l && check(p->l->prod)) p = p->l;
			else p = p->r;
		}
	}
	bool link(int u, int v, S e) {
		return link(u, v, e, e);
	}
	bool link(int u, int v, S e_uv, S e_vu) {
		if (connected(u, v)) return false;
		auto a = rotate_to_front(&vertex[u]);
		auto b = rotate_to_front(&vertex[v]);
		auto& z = edge[key(u, v)];
		auto uv = &z[u > v], vu = &z[u < v];
		*uv = node(e_uv, u, v);
		*vu = node(e_vu, v, u);
		b->p = a->p = vu;
		vu->l = b, vu->r = a;
		vu->update();
		inner_merge(uv, vu);
		return true;
	}
	void cut(int u, int v) {
		assert(contains(u, v));
		auto [uv, vu] = inner_split(u, v);
		vu->l->p = vu->r->p = nullptr;
		edge.erase(key(u, v));
	}
	S prod_subtree(int v, int p) {
		assert(contains(p, v));
		auto [pv, vp] = inner_split(p, v);
		auto res = vp->l->prod;
		inner_merge(pv, vp);
		return res;
	}
	void apply_subtree(int v, int p, F f)
		requires(!std::is_same_v<F, std::nullptr_t>)
	{
		assert(contains(p, v));
		auto [pv, vp] = inner_split(p, v);
		vp->l->all_apply(f);
		vp->update();
		inner_merge(pv, vp);
	}

	bool contains(int u, int v) {
		assert(0 <= u && u < n && 0 <= v && v < n);
		return edge.contains(key(u, v));
	}
	bool connected(int u, int v) {
		assert(0 <= u && u < n && 0 <= v && v < n);
		if (u == v) return true;
		vertex[u].splay();
		vertex[v].splay();
		return !vertex[u].is_root();
	}
	void set(int v, S x) {
		assert(0 <= v && v < n);
		auto t = inner_v(v);
		t->val = x, t->update();
	}
	S get(int v) {
		assert(0 <= v && v < n);
		return inner_v(v)->val;
	}
	void set_edge(int u, int v, S x) {
		assert(contains(u, v));
		auto t = &edge[key(u, v)][u > v];
		t->splay();
		t->val = x, t->update();
	}
	int size(int v) {
		assert(0 <= v && v < n);
		return (inner_v(v)->size + 2) / 3;
	}
	S all_prod(int v) {
		assert(0 <= v && v < n);
		return inner_v(v)->prod;
	}
	void all_apply(int v, F f)
		requires(!std::is_same_v<F, std::nullptr_t>)
	{
		assert(0 <= v && v < n);
		inner_v(v)->all_apply(f);
	}
};
}  // namespace cho

namespace cho {
template <class S,
		  auto op,
		  auto e,
		  class F = std::nullptr_t,
		  auto mapping = nullptr,
		  auto composition = nullptr,
		  auto id = nullptr>
struct dynamic_connectivity {
	using u64 = unsigned long long;
	using in_S = std::pair<bool, bool>;
	static constexpr in_S& flags(in_S& x) {
		return x;
	}
	static constexpr in_S in_op(in_S a, in_S b) {
		return {a.first | b.first, a.second | b.second};
	}
	using inner_ett = euler_tour_tree<in_S, in_op>;

	using ou_S = std::pair<S, in_S>;
	static constexpr in_S& flags(ou_S& x) {
		return x.second;
	}
	static constexpr ou_S ou_op(ou_S a, ou_S b) {
		return {op(a.first, b.first), in_op(a.second, b.second)};
	}
	static constexpr ou_S ou_mp(F f, ou_S x) {
		if constexpr (!std::is_same_v<F, std::nullptr_t>)
			x.first = mapping(f, x.first);
		return x;
	}
	using outer_ett = euler_tour_tree<ou_S, ou_op, F, ou_mp, composition, id>;

	int n, unused = -1;
	outer_ett g;
	std::vector<inner_ett> ett;

	std::vector<std::array<int, 3>> pool;  // to, prev, next
	std::vector<int> level;	 // Free slots store the next unused ID.
	std::vector<std::vector<int>> head;
	std::unordered_map<u64, int> edges;

	dynamic_connectivity(int n_)
		: dynamic_connectivity(std::vector<S>(n_, e())) {};
	dynamic_connectivity(const std::vector<S>& v)
		: n(v.size()), head(1, std::vector<int>(n, -1)) {
		std::vector<ou_S> d(n);
		for (int i = 0; i < n; i++) d[i] = {v[i], {}};
		g = outer_ett(d);
	}
	u64 key(int u, int v) {
		if (u > v) std::swap(u, v);
		return (u64(u) << 32) | v;
	}
	void add_edge(auto& t, int l, int i) {
		level[i >> 1] = l;
		for (int j : {i, i ^ 1}) {
			int x = pool[j ^ 1][0];
			int& h = head[l][x];
			pool[j][1] = -1, pool[j][2] = h;
			if (h != -1) pool[h][1] = j;
			else {
				auto p = t.inner_v(x);
				flags(p->val).second = true;
				p->update();
			}
			h = j;
		}
	}
	void del_edge(int l, int i) {
		for (int j : {i, i ^ 1}) {
			auto [y, p, q] = pool[j];
			if (p != -1) pool[p][2] = q;
			else head[l][pool[j ^ 1][0]] = q;
			if (q != -1) pool[q][1] = p;
		}
	}
	bool link(int u, int v) {
		if (g.link(u, v, {e(), {1, 0}}, {e(), {}})) return true;
		int i = unused;
		if (i != -1) unused = level[i];
		else {
			i = level.size();
			level.push_back(0);
			pool.resize(pool.size() + 2);
		}
		pool[2 * i][0] = v, pool[2 * i + 1][0] = u;
		edges.emplace(key(u, v), i);
		add_edge(g, 0, 2 * i);
		return false;
	}
	bool cut(int u, int v) {
		if (g.contains(u, v)) {
			g.cut(u, v);
			int k = 0;
			while (k < (int)ett.size() && ett[k].contains(u, v))
				ett[k++].cut(u, v);
			if (k == (int)ett.size()) {
				ett.emplace_back(n, in_S{});
				head.emplace_back(n, -1);
			}
			for (int i = k - 1; i >= 0; i--) {
				if (!reconnect(u, v, i + 1, ett[i], in_S{1, 0}, in_S{}))
					return false;
			}
			return reconnect(u, v, 0, g, ou_S{e(), {1, 0}}, ou_S{e(), {}});
		}
		auto itr = edges.find(key(u, v));
		int i = itr->second, k = level[i];
		del_edge(k, 2 * i);
		for (int x : {u, v}) {
			if (head[k][x] != -1) continue;
			if (k == 0) {
				auto p = g.inner_v(x);
				flags(p->val).second = false;
				p->update();
			} else ett[k - 1].set(x, {});
		}
		edges.erase(itr);
		level[i] = unused;
		unused = i;
		return false;
	}

	template <class T>
	bool reconnect(int u, int v, int k, auto& t, T on, T off) {
		if (t.size(u) > t.size(v)) std::swap(u, v);
		auto promote = [&] {
			t.call_function(
				u,
				[&](int x, int y) {
					ett[k].link(x, y, {1, 0}, {});
					t.set_edge(x, y, off);
					return true;
				},
				[](auto x) {
					return flags(x).first;
				});
		};
		bool promoted = false;
		return t.call_function(
			u,
			[&](int x, int) {
				int& h = head[k][x];
				while (h != -1) {
					int i = h, y = pool[i][0];
					// 木辺の昇格前にもう1辺確認
					if (!promoted && pool[i][2] != -1 && t.connected(x, y)) {
						i = pool[i][2];
						y = pool[i][0];
					}
					del_edge(k, i);
					if (head[k][y] == -1) {
						auto p = t.inner_v(y);
						flags(p->val).second = false;
						p->update();
					}
					if (t.link(x, y, on, off)) {
						if (k > 0) {
							g.link(x, y, {e(), {}}, {e(), {}});
							for (int j = 0; j < k - 1; j++)
								ett[j].link(x, y, {}, {});
						}
						if (h == -1) {
							auto p = t.inner_v(x);
							flags(p->val).second = false;
							p->update();
						}
						edges.erase(key(x, y));
						level[i >> 1] = unused;
						unused = i >> 1;
						return false;
					}
					if (!promoted) {
						promote();
						promoted = true;
					}
					add_edge(ett[k], k + 1, i);
				}
				auto p = t.inner_v(x);
				flags(p->val).second = false;
				p->update();
				return true;
			},
			[](auto x) {
				return flags(x).second;
			});
	}
	void set(int v, S x) {
		auto p = g.inner_v(v);
		p->val.first = x;
		p->update();
	}
	bool connected(int u, int v) {
		return g.connected(u, v);
	}
	int size(int v) {
		return g.size(v);
	}
	S all_prod(int v) {
		return g.all_prod(v).first;
	}
	void all_apply(int v, F f)
		requires(!std::is_same_v<F, std::nullptr_t>)
	{
		g.all_apply(v, f);
	}
};
}  // namespace cho

// using S = bool;
// S op(S, S) {
// 	return 0;
// }
// S e() {
// 	return 0;
// }
// using F = bool;
// S mapping(F, S) {
// 	return 0;
// }
// F composition(F, F) {
// 	return 0;
// }
// F id() {
// 	return 0;
// }

// using dycn = cho::dynamic_connectivity<S, op, e, F, mapping, composition,
// id>;
