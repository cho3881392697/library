#include "splay_tree.cpp"

namespace cho {
template <class S,
		  auto op,
		  class F,
		  auto mapping,
		  auto composition,
		  auto id,
		  auto flip>
struct linkcut_tree {
	using node = splay_node<S, op, F, mapping, composition, id, flip>;
	std::vector<node> vertex;
	linkcut_tree() {};
	linkcut_tree(int n, S e) : linkcut_tree(std::vector<S>(n, e)) {};
	linkcut_tree(const std::vector<S>& v) {
		vertex.reserve(v.size());
		for (const auto& x : v) vertex.emplace_back(x);
	}
	node* expose(int v) {
		node* bf = nullptr;
		for (node* t = &vertex[v]; t; t = t->p) {
			t->splay();
			t->r = bf;
			t->update();
			bf = t;
		}
		return bf;
	}
	void reroot(int t) {
		expose(t)->toggle();
	}
	void link(int u, int v) {
		reroot(u);
		vertex[u].splay();
		// expose(v);
		vertex[u].p = &vertex[v];
	}
	void cut(int u, int v) {
		reroot(u);
		expose(v);
		vertex[v].splay();
		vertex[v].l = vertex[u].p = nullptr;
		vertex[v].update();
	}
	// u->v のパス
	S prod(int u, int v) {
		reroot(u);
		return expose(v)->prod;
	}
	void apply(int u, int v, F f) {
		reroot(u);
		expose(v)->all_apply(f);
	}
	void set(int v, S x) {
		vertex[v].splay();
		vertex[v].val = x;
		vertex[v].update();
	}
	S get(int v) {
		vertex[v].splay();
		return vertex[v].val;
	}
};
}  // namespace cho

namespace cho {
template <class TreeDP>
struct linkcut_stt {
	using Path = typename TreeDP::Path;
	using Point = typename TreeDP::Point;
	struct Segment {
		TreeDP* dp;
		int first, last;
		Path fwd, bwd;
	};
	static Segment compress(const Segment& a, const Segment& b) {
		return {a.dp, a.first, b.last, a.dp->compress(a.fwd, b.fwd),
				a.dp->compress(b.bwd, a.bwd)};
	}
	static void reverse(Segment& a) {
		std::swap(a.first, a.last);
		std::swap(a.fwd, a.bwd);
	}
	using Branch = std::pair<TreeDP*, Point>;
	static Branch rake(const Branch& a, const Branch& b) {
		return {a.first, a.first->rake(a.second, b.second)};
	}
	using node = splay_node<Segment,
							compress,
							std::nullptr_t,
							nullptr,
							nullptr,
							nullptr,
							reverse>;
	using rake_node = splay_node<Branch, rake>;
	TreeDP& dp;
	std::vector<node> vertex;
	std::vector<rake_node> edge;
	std::vector<rake_node*> light;

	linkcut_stt(int n, TreeDP& dp) : dp(dp), vertex(n), edge(n), light(n) {
		for (int i = 0; i < n; i++) refresh(i);
	}
	linkcut_stt(const linkcut_stt&) = delete;
	linkcut_stt(linkcut_stt&&) = default;
	void refresh(int v) {
		auto p = dp.add_vertex(light[v] ? light[v]->prod.second : dp.unit(), v);
		vertex[v].val = {&dp, v, v, p, p};
		vertex[v].update();
	}
	void expose(int v) {
		node* last = nullptr;
		for (auto x = &vertex[v]; x; x = x->p) {
			x->splay();
			int u = x - vertex.data();
			// 主パスの先頭頂点に対応する辺を light 子集合から外す。
			if (last) {
				auto& t = edge[last->prod.first];
				t.splay();
				if (t.l) t.l->p = nullptr;
				if (t.r) t.r->p = nullptr;
				light[u] = merge(t.l, t.r);
			}
			if (x->r) {
				auto& a = x->r->prod;
				auto& t = edge[a.first];
				t.val = {&dp, dp.add_edge(a.fwd)};
				t.l = light[u], t.r = nullptr;
				if (t.l) t.l->p = &t;
				t.update();
				light[u] = &t;
			}
			x->r = last;
			refresh(u);
			last = x;
		}
		vertex[v].splay();
	}
	void reroot(int v) {
		expose(v);
		vertex[v].toggle();
	}
	// 異なる木の u を v の子にする。v 側の根は変わらない。
	void link(int u, int v) {
		reroot(u);
		expose(v);
		vertex[u].p = &vertex[v], vertex[v].r = &vertex[u];
		vertex[v].update();
	}
	// 辺 (u,v) を切り、各成分の根を u, v にする。
	void cut(int u, int v) {
		reroot(u);
		expose(v);
		assert(vertex[v].l == &vertex[u] && !vertex[u].r);
		vertex[v].l = vertex[u].p = nullptr;
		vertex[v].update();
	}
	// dp の頂点 v の値を変更した直後に呼ぶ。
	void update(int v) {
		expose(v);
	}
	// 現在の根から v までを主パスとした木全体の集約。
	Path prod(int v) {
		expose(v);
		return vertex[v].prod.fwd;
	}
	// v の子をすべて rake した部分木の集約。
	Path prod_subtree(int v) {
		expose(v);
		return vertex[v].val.fwd;
	}
};
}  // namespace cho
