#include <bits/stdc++.h>

namespace cho {
template <class S, auto op> struct foldable_deque {
	static_assert(std::is_convertible_v<decltype(op), std::function<S(S, S)>>,
				  "op must work as S(S, S)");
	std::vector<S> l, r, sl, sr;
	void push_back(S x) {
		r.push_back(x);
		sr.push_back(sr.empty() ? x : op(sr.back(), x));
	}
	void push_front(S x) {
		l.push_back(x);
		sl.push_back(sl.empty() ? x : op(x, sl.back()));
	}
	void pop_back() {
		if (r.empty()) {
			assert(!l.empty());
			int md = (l.size() + 1) / 2;
			r.assign(std::make_move_iterator(
						 std::make_reverse_iterator(l.begin() + md)),
					 std::make_move_iterator(
						 std::make_reverse_iterator(l.begin() + 1)));
			l.erase(l.begin(), l.begin() + md);
			sl.clear();
			sr.clear();
			for (auto x : l) sl.push_back(sl.empty() ? x : op(x, sl.back()));
			for (auto x : r) sr.push_back(sr.empty() ? x : op(sr.back(), x));
		} else {
			r.pop_back();
			sr.pop_back();
		}
	}
	void pop_front() {
		if (l.empty()) {
			assert(!r.empty());
			int md = (r.size() + 1) / 2;
			l.assign(std::make_move_iterator(
						 std::make_reverse_iterator(r.begin() + md)),
					 std::make_move_iterator(
						 std::make_reverse_iterator(r.begin() + 1)));
			r.erase(r.begin(), r.begin() + md);
			sl.clear();
			sr.clear();
			for (auto x : l) sl.push_back(sl.empty() ? x : op(x, sl.back()));
			for (auto x : r) sr.push_back(sr.empty() ? x : op(sr.back(), x));
		} else {
			l.pop_back();
			sl.pop_back();
		}
	}
	S fold() {
		assert(!l.empty() || !r.empty());
		if (l.empty()) return sr.back();
		if (r.empty()) return sl.back();
		return op(sl.back(), sr.back());
	}
	int size() {
		return l.size() + r.size();
	}
	bool empty() {
		return l.empty() && r.empty();
	}
};
}  // namespace cho
