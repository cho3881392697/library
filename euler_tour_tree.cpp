#include "splay_tree.cpp"

namespace cho {
template <class S, auto op, class F, auto mapping, auto composition, auto id>
struct euler_tour_tree {
	static constexpr void flip(S&) {};
	using base_node = splay_node<S, op, F, mapping, composition, id, flip>;
	struct node : base_node {
		int u, v;
		node(S x, int u_, int v_) : base_node(x), u(u_), v(v_) {};
		node() : base_node() {};
	};
	using u64 = unsigned long long;
	int n;
	std::vector<node> vertex;
	std::unordered_map<u64, node*> edge;
	euler_tour_tree() {};
	euler_tour_tree(int n_, S e) : euler_tour_tree(std::vector<S>(n_, e)) {};
	euler_tour_tree(const std::vector<S>& v) : n(v.size()), vertex(n), edge(n) {
		for (int i = 0; i < n; i++) {
			vertex[i].val = vertex[i].prod = v[i];
			vertex[i].u = vertex[i].v = i;
		}
	}
	int add_vertex(S x) {
		vertex.emplace_back(x, n, n);
		return n++;
	}
	static constexpr node* cast(base_node* p) {
		return static_cast<node*>(p);
	}
	node* rotate_to_front(node* t) {
		t->splay();
		if (!t->l) return t;
		auto l = t->l;
		l->p = t->l = nullptr;
		t->update();
		return cast(merge(static_cast<base_node*>(t), l));
	}

	u64 key(int u, int v) {
		return (u64(u) << 32) | v;
	}
	std::array<node*, 4> inner_split(int u, int v) {
		auto uv = edge[key(u, v)];
		auto vu = edge[key(v, u)];
		uv->splay();
		if (uv->l) uv->l->p = nullptr;
		if (uv->r) uv->r->p = nullptr;
		merge(uv->r, uv->l);
		vu->splay();
		return {uv, cast(vu->l), vu, cast(vu->r)};
	}
	void inner_merge(node* u, node* v) {
		v->p = u;
		u->l = nullptr, u->r = v, u->p = nullptr;
		u->update();
	}

	bool call_function(int v, auto f, auto check) {
		auto p = &vertex[v];
		p->splay();
		if (!check(p->prod)) return true;
		while (true) {
			if (check(p->val)) {
				if (!f(p->u, p->v)) return false;
				p->splay();
				if (!check(p->prod)) return true;
			}
			if (p->l && check(p->l->prod)) p = cast(p->l);
			else p = cast(p->r);
		}
	}

	bool link(int u, int v, S x) {
		if (connected(u, v)) return false;
		auto a = rotate_to_front(&vertex[u]);
		auto b = rotate_to_front(&vertex[v]);
		auto uv = new node(x, u, v);
		auto vu = new node(x, v, u);
		edge[key(u, v)] = uv;
		edge[key(v, u)] = vu;
		b->p = a->p = vu;
		vu->l = b, vu->r = a;
		vu->update();
		inner_merge(uv, vu);
		return true;
	}
	void cut(int u, int v) {
		assert(contains(u, v));
		auto [uv, l, vu, r] = inner_split(u, v);
		l->p = r->p = nullptr;
		auto itr_uv = edge.find(key(u, v));
		auto itr_vu = edge.find(key(v, u));
		edge.erase(itr_uv), edge.erase(itr_vu);
		delete uv;
		delete vu;
	}
	S prod_subtree(int v, int p) {
		assert(contains(p, v));
		auto [pv, tv, vp, tp] = inner_split(p, v);
		auto res = tv->prod;
		inner_merge(pv, vp);
		return res;
	}
	void apply_subtree(int v, int p, auto f) {
		assert(contains(p, v));
		auto [pv, tv, vp, tp] = inner_split(p, v);
		tv->all_apply(f);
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
		vertex[v].splay();
		vertex[v].val = x;
		vertex[v].update();
	}
	S get(int v) {
		assert(0 <= v && v < n);
		return vertex[v].val;
	}
	void set_edge(int u, int v, S x) {
		assert(contains(u, v));
		auto t = edge[key(u, v)];
		t->splay();
		t->val = x;
		t->update();
	}
	int size(int v) {
		assert(0 <= v && v < n);
		vertex[v].splay();
		return (vertex[v].size + 2) / 3;
	}
	S all_prod(int v) {
		assert(0 <= v && v < n);
		vertex[v].splay();
		return vertex[v].prod;
	}
	void all_apply(int v, auto f) {
		assert(0 <= v && v < n);
		vertex[v].splay();
		vertex[v].all_apply(f);
	}
};
}  // namespace cho

namespace cho {
template <class S,
		  auto op,
		  auto e,
		  class F,
		  auto mapping,
		  auto composition,
		  auto id>
struct dynamic_connectivity {
	using in_S = std::pair<bool, bool>;
	static constexpr in_S in_op(in_S a, in_S b) {
		return {a.first | b.first, a.second | b.second};
	}
	static constexpr in_S in_mp(bool, in_S) {
		return {};
	}
	static constexpr bool in_cp(bool, bool) {
		return 0;
	}
	static constexpr bool in_id() {
		return 0;
	}
	using inner_ett = euler_tour_tree<in_S, in_op, bool, in_mp, in_cp, in_id>;

	using ou_S = std::pair<S, in_S>;
	static constexpr ou_S ou_op(ou_S a, ou_S b) {
		return {op(a.first, b.first), in_op(a.second, b.second)};
	}
	static constexpr ou_S ou_mp(F f, ou_S x) {
		return {mapping(f, x.first), x.second};
	}
	using outer_ett = euler_tour_tree<ou_S, ou_op, F, ou_mp, composition, id>;

	int n, depth;
	outer_ett g;
	std::vector<inner_ett> ett;
	std::vector<std::unordered_set<int>> g_edge;
	std::vector<std::unordered_map<int, std::unordered_set<int>>> edge;

	dynamic_connectivity(int n_)
		: dynamic_connectivity(std::vector<S>(n_, e())) {};
	dynamic_connectivity(const std::vector<S>& v)
		: n(v.size()), depth(0), g_edge(n) {
		std::vector<ou_S> d(n);
		for (int i = 0; i < n; i++) d[i] = {v[i], {}};
		g = outer_ett(d);
	}

	bool link(int u, int v) {
		if (g.link(u, v, {e(), {1, 0}})) return true;
		if (g_edge[u].empty()) g.set(u, {g.get(u).first, {0, 1}});
		if (g_edge[v].empty()) g.set(v, {g.get(v).first, {0, 1}});
		g_edge[u].insert(v);
		g_edge[v].insert(u);
		return false;
	}
	bool cut(int u, int v) {
		if (g.contains(u, v)) {
			g.cut(u, v);
			for (int i = 0; i < depth; i++) {
				if (!ett[i].contains(u, v)) return replace(u, v, i - 1);
				ett[i].cut(u, v);
			}
			ett.emplace_back(n, in_S{});
			edge.emplace_back();
			return replace(u, v, depth++);
		}
		for (int i = 0; i < depth; i++) {
			if (edge[i][u].erase(v)) {
				edge[i][v].erase(u);
				if (edge[i][u].empty()) ett[i].set(u, {});
				if (edge[i][v].empty()) ett[i].set(v, {});
				return false;
			}
		}
		g_edge[u].erase(v), g_edge[v].erase(u);
		if (g_edge[u].empty()) g.set(u, {g.get(u).first, {}});
		if (g_edge[v].empty()) g.set(v, {g.get(v).first, {}});
		return false;
	}
	bool replace(int u, int v, int k) {
		for (; k >= 0; k--) {
			if (ett[k].size(u) > ett[k].size(v)) std::swap(u, v);
			ett[k].call_function(
				u,
				[&](int x, int y) -> bool {
					ett[k + 1].link(x, y, {1, 0});
					ett[k].set_edge(x, y, {});
					ett[k].set_edge(y, x, {});
					return true;
				},
				[&](in_S x) -> bool {
					return x.first;
				});
			auto f = [&](int x, int) -> bool {
				while (!edge[k][x].empty()) {
					int y = *edge[k][x].begin();
					edge[k][x].erase(edge[k][x].begin());
					edge[k][y].erase(x);
					if (edge[k][y].empty()) ett[k].set(y, {});
					if (ett[k].link(x, y, {1, 0})) {
						g.link(x, y, {e(), {}});
						for (int i = 0; i < k; i++) ett[i].link(x, y, {});
						if (edge[k][x].empty()) ett[k].set(x, {});
						return false;
					} else {
						if (edge[k + 1][x].empty()) ett[k + 1].set(x, {0, 1});
						if (edge[k + 1][y].empty()) ett[k + 1].set(y, {0, 1});
						edge[k + 1][x].insert(y);
						edge[k + 1][y].insert(x);
					}
				}
				ett[k].set(x, {});
				return true;
			};
			if (!ett[k].call_function(u, f, [&](in_S x) -> bool {
					return x.second;
				}))
				return false;
		}
		if (g.size(u) > g.size(v)) std::swap(u, v);
		g.call_function(
			u,
			[&](int x, int y) -> bool {
				ett[0].link(x, y, {1, 0});
				g.set_edge(x, y, {e(), {}});
				g.set_edge(y, x, {e(), {}});
				return true;
			},
			[&](ou_S x) -> bool {
				return x.second.first;
			});

		auto f = [&](int x, int) -> bool {
			while (!g_edge[x].empty()) {
				int y = *g_edge[x].begin();
				g_edge[x].erase(g_edge[x].begin());
				g_edge[y].erase(x);
				if (g_edge[y].empty()) g.set(y, {g.get(y).first, {}});
				if (g.link(x, y, {e(), {1, 0}})) {
					if (g_edge[x].empty()) g.set(x, {g.get(x).first, {}});
					return false;
				} else {
					if (edge[0][x].empty()) ett[0].set(x, {0, 1});
					if (edge[0][y].empty()) ett[0].set(y, {0, 1});
					edge[0][x].insert(y);
					edge[0][y].insert(x);
				}
			}
			g.set(x, {g.get(x).first, {}});
			return true;
		};
		return g.call_function(u, f, [&](ou_S x) -> bool {
			return x.second.second;
		});
	}
	void set(int v, S x) {
		g.set(v, {x, g.get(v).second});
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
	void all_apply(int v, auto f) {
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
