#include <bits/stdc++.h>

namespace cho {
template <class T> int sgn(T x) {
	return (x > 0) - (x < 0);
}
template <class T> struct Point {
	using P = Point<T>;
	T x, y;
	explicit Point(T _x = 0, T _y = 0) : x(_x), y(_y) {};
	auto operator<=>(const P& p) const = default;
	P operator+(P p) const {
		return P(x + p.x, y + p.y);
	}
	P operator-(P p) const {
		return P(x - p.x, y - p.y);
	}
	P operator*(T d) const {
		return P(x * d, y * d);
	}
	P operator/(T d) const {
		return P(x / d, y / d);
	}
	P operator*(P p) const {
		return P(x * p.x - y * p.y, x * p.y + y * p.x);
	}
	T dot(P p) const {
		return x * p.x + y * p.y;
	}
	T cross(P p) const {
		return x * p.y - y * p.x;
	}
	T cross(P a, P b) const {
		return (a - *this).cross(b - *this);
	}
	T dist2() const {
		return x * x + y * y;
	}
	// rotates +90 degrees
	P perp() const {
		return P(-y, x);
	}
	P rotate(double a) const {
		return P(x * cos(a) - y * sin(a), x * sin(a) + y * cos(a));
	}
	double angle() const {
		return atan2(y, x);
	}
	friend std::ostream& operator<<(std::ostream& os, const Point<T>& p) {
		return os << '(' << p.x << ',' << p.y << ')';
	}
};

template <class P> std::vector<P> polygon_clipright(const std::vector<P>& v,
													const P& s,
													const P& e) {
	std::vector<P> res;
	for (int i = 0; i < (int)v.size(); i++) {
		P cur = v[i], pre = i ? v[i - 1] : v.back();
		auto a = s.cross(e, cur), b = s.cross(e, pre);
		if ((a < 0) != (b < 0))
			res.push_back(cur + (pre - cur) * (a / (a - b)));
		if (a < 0) res.push_back(cur);
	}
	return res;
}
template <class T> T polygon_area2(const std::vector<Point<T>>& v) {
	if (v.size() <= 1) return 0;
	T a = v.back().cross(v[0]);
	for (int i = 0; i < (int)v.size() - 1; i++) a += v[i].cross(v[i + 1]);
	return a;
}
template <class T> T count_segment(const Point<T>& s, const Point<T>& e) {
	return std::gcd(s.x - e.x, s.y - e.y) + 1;
}
template <class T> T count_grid_points(const std::vector<Point<T>>& v) {
	if (v.size() <= 1) return v.size();
	auto res = polygon_area2(v) + 2;
	res += count_segment(v.back(), v[0]) - 1;
	for (int i = 0; i < (int)v.size() - 1; i++) {
		res += count_segment(v[i], v[i + 1]) - 1;
	}
	return res / 2;
}

template <class P> std::vector<P> convex_hull(std::vector<P> v) {
	if (v.size() <= 1) return v;
	sort(v.begin(), v.end());
	std::vector<P> h(v.size() + 1);
	int s = 0, t = 0;
	for (int it = 2; it--; s = --t, reverse(v.begin(), v.end())) {
		for (P p : v) {
			while (t >= s + 2 && h[t - 2].cross(h[t - 1], p) <= 0) t--;
			h[t++] = p;
		}
	}
	if (t == 2 && h[0] == h[1]) t--;
	h.resize(t);
	return h;
}
template <class P>
bool convex_inside(const std::vector<P>& v, const P& p, bool strict = true) {
	if (v.size() < 3) return !strict && on_segment(v[0], v.back(), p);
	int a = 1, b = v.size() - 1, r = !strict;
	if (side_of(v[0], v[a], v[b]) > 0) std::swap(a, b);
	if (side_of(v[0], v[a], p) >= r || side_of(v[0], v[b], p) <= -r)
		return false;
	while (abs(a - b) > 1) {
		int c = (a + b) / 2;
		(side_of(v[0], v[c], p) > 0 ? b : a) = c;
	}
	return sgn(v[a].cross(v[b], p)) < r;
}
template <class P> int side_of(const P& s, const P& e, const P& p) {
	return sgn(s.cross(e, p));
}
template <class P>
int side_of_eps(const P& s, const P& e, const P& p, double eps = 1e-8) {
	auto a = (e - s).cross(p - s);
	double l = std::sqrt((e - s).dist2()) * eps;
	return (a > l) - (a < -l);
}

template <class P>
P line_projection(const P& s, const P& e, const P& p, bool reflection = false) {
	P v = e - s;
	return p - v.perp() * (1 + reflection) * v.cross(p - s) / v.dist2();
}
template <class P> std::pair<int, P> line_intersection(const P& s1,
													   const P& e1,
													   const P& s2,
													   const P& e2) {
	auto d = (e1 - s1).cross(e2 - s2);
	// 0: 0, -1: inf
	if (d == 0) return {-(s1.cross(e1, s2) == 0), P(0, 0)};
	auto p = s2.cross(e1, e2), q = s2.cross(e2, s1);
	return {1, (s1 * p + e1 * q) / d};
}
template <class P> double line_distance(const P& s, const P& e, const P& p) {
	return (double)(e - s).cross(p - s) / std::sqrt((e - s).dist2());
}

template <class P> bool on_segment(const P& s, const P& e, const P& p) {
	return p.cross(s, e) == 0 && (s - p).dot(e - p) <= 0;
}
template <class P> std::vector<P> segment_intersection(const P& s1,
													   const P& e1,
													   const P& s2,
													   const P& e2) {
	auto oa = s2.cross(e2, s1), ob = s2.cross(e2, e1), oc = s1.cross(e1, s2),
		 od = s1.cross(e1, e2);
	if (sgn(oa) * sgn(ob) < 0 && sgn(oc) * sgn(od) < 0)
		return {(s1 * ob - e1 * oa) / (ob - oa)};
	std::set<P> s;
	if (on_segment(s2, e2, s1)) s.insert(s1);
	if (on_segment(s2, e2, e1)) s.insert(e1);
	if (on_segment(s1, e1, s2)) s.insert(s2);
	if (on_segment(s1, e1, e2)) s.insert(e2);
	return {s.begin(), s.end()};
}
template <class P> double segment_distance(const P& s, const P& e, const P& p) {
	if (s == e) return std::sqrt((p - s).dist2());
	auto d = (e - s).dist2();
	auto t = std::clamp<double>((p - s).dot(e - s), 0., d);
	return std::sqrt(((p - s) * d - (e - s) * t).dist2()) / d;
}
}  // namespace cho
