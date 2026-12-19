#include <bits/stdc++.h>

namespace cho {
template <class S,
		  auto op,
		  class F = std::nullptr_t,
		  auto mapping = nullptr,
		  auto composition = nullptr,
		  auto id = nullptr,
		  auto flip = nullptr>
struct splay_node {
	static constexpr bool has_lazy = !std::is_same_v<F, std::nullptr_t>;
	static constexpr bool has_flip =
		!std::is_same_v<decltype(flip), std::nullptr_t>;
	splay_node *l, *r, *p;
	S val, prod;
	[[no_unique_address]]
	std::conditional_t<has_lazy, F, std::monostate> lazy;
	[[no_unique_address]]
	std::conditional_t<has_flip, bool, std::monostate> rev{};
	int size;
	splay_node(const S& x = {}) {
		l = r = p = nullptr;
		val = prod = x;
		if constexpr (has_lazy) lazy = id();
		size = 1;
	};
	bool is_root() const {
		return !p || (p->l != this && p->r != this);
	}
	void all_apply(F f)
		requires(has_lazy)
	{
		val = mapping(f, val), prod = mapping(f, prod);
		if (size > 1) lazy = composition(f, lazy);
	}
	void toggle()
		requires(has_flip)
	{
		rev ^= 1;
		std::swap(l, r);
		flip(prod);
	}
	void push() {
		if constexpr (has_lazy) {
			if (lazy != id()) {
				if (l) l->all_apply(lazy);
				if (r) r->all_apply(lazy);
				lazy = id();
			}
		}
		if constexpr (has_flip) {
			if (rev) {
				if (l) l->toggle();
				if (r) r->toggle();
				rev = 0;
			}
		}
	}
	void update() {
		size = 1, prod = val;
		if (l) prod = op(l->prod, prod), size += l->size;
		if (r) prod = op(prod, r->prod), size += r->size;
	}
	int pos() {
		if (p && p->l == this) return -1;
		if (p && p->r == this) return 1;
		return 0;
	}
	void rotate() {
		auto x = p;
		size = x->size, prod = x->prod;
		if (pos() == -1) {
			if ((x->l = r)) r->p = x;
			r = x;
		} else {
			if ((x->r = l)) l->p = x;
			l = x;
		}
		p = x->p, x->p = this;
		x->update();
		if (p && p->l == x) p->l = this;
		if (p && p->r == x) p->r = this;
	}
	void splay() {
		while (!is_root()) {
			if (p->is_root()) p->push(), push();
			else {
				p->p->push(), p->push(), push();
				if (pos() == p->pos()) p->rotate();
				else rotate();
			}
			rotate();
		}
		push();
	}
};

template <class TREE_NODE>
TREE_NODE* merge(TREE_NODE* l, TREE_NODE* r) {
	if (!l) return r;
	if (!r) return l;
	l->push();
	while (l->r) l = l->r, l->push();
	l->splay();
	l->r = r;
	r->p = l;
	l->update();
	return l;
}

template <class TREE_NODE>
std::pair<TREE_NODE*, TREE_NODE*> split(TREE_NODE* t, int k) {
	if (!t) return {nullptr, nullptr};
	if (k <= 0) return {nullptr, t};
	if (k >= t->size) return {t, nullptr};
	while (1) {
		t->push();
		int lsz = t->l ? t->l->size : 0;
		if (k == lsz) break;
		else if (k < lsz) t = t->l;
		else {
			k -= lsz + 1;
			t = t->r;
		}
	}
	t->splay();
	auto l = t->l;
	t->l = l->p = nullptr;
	t->update();
	return {l, t};
}
}  // namespace cho

#include <atcoder/modint>
using mint = atcoder::modint998244353;

using S = std::pair<mint, mint>;
S op(S l, S r) {
	return S{l.first + r.first, l.second + r.second};
}
using F = std::pair<mint, mint>;
S mapping(F l, S r) {
	return S{r.first * l.first + r.second * l.second, r.second};
}
F composition(F l, F r) {
	return F{r.first * l.first, r.second * l.first + l.second};
}
F id() {
	return F{1, 0};
}
void flip(S) {
}

using node = cho::splay_node<S, op, F, mapping, composition, id, flip>;
