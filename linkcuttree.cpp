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
	int n;
	std::vector<node> vertex;
	linkcut_tree() {};
	linkcut_tree(int n_, S e) : linkcut_tree(std::vector<S>(n_, e)) {};
	linkcut_tree(std::vector<S>& v) : n(v.size()), vertex(n) {
		for (int i = 0; i < n; i++) vertex[i].val = vertex[i].prod = v[i];
	}
	int add_vertex(S val) {
		vertex.emplace_back(val);
		return n++;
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
		vertex[u].splay();
		expose(v);
		vertex[v].splay();
		vertex[v].l = vertex[u].p = nullptr;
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
	void set(int v, S val) {
		vertex[v].splay();
		vertex[v].val = val;
		vertex[v].update();
	}
	S get(int v) {
		return vertex[v].val;
	}
};
}  // namespace cho

// 工事中
namespace cho {
template <class Path,
		  class Point,
		  auto compress,
		  auto rake,
		  auto inv_rake,
		  auto add_edge,
		  auto add_vertex,
		  auto point_id,
		  auto path_flip>
struct linkcut_stt {
	using in_F = bool;
	static constexpr Path in_mp(in_F, Path) {
		return {};
	}
	static constexpr in_F in_cm(in_F, in_F) {
		return 0;
	}
	static constexpr in_F in_id() {
		return 0;
	}
	using base_node =
		splay_node<Path, compress, in_F, in_mp, in_cm, in_id, path_flip>;

	struct node : base_node {
		Point light;
		node() : base_node(), light(point_id()) {};
	};

	int n;
	std::vector<node> vertex;
	linkcut_stt() {};
	linkcut_stt(int n) : n(n), vertex(n) {
		for (int i = 0; i < n; i++) {
			vertex[i].val = vertex[i].prod = add_vertex(point_id(), i);
		}
	}
	base_node* expose(int v) {
		base_node* bf = nullptr;
		for (base_node* t = &vertex[v]; t; t = t->p) {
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
		vertex[u].splay();
		expose(v);
		vertex[v].splay();
		vertex[v].l = vertex[u].p = nullptr;
	}
};
}  // namespace cho
