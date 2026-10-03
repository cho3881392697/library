#include <bits/stdc++.h>

namespace cho {
template <typename T> struct rational {
	T num, den;
	rational() : num(0), den(1) {};
	rational(const T& n) : num(n), den(1) {};
	rational(const T& n, const T& d) : num(n), den(d) {
		assert(den != 0);
		normalize();
	}
	void normalize() {
		if (den < 0) num *= -1, den *= -1;
		T g = std::gcd(num, den);
		num /= g, den /= g;
	}
	rational& operator+=(const rational& r) {
		T g = std::gcd(den, r.den);
		den /= g;
		num = num * (r.den / g) + r.num * den;
		g = std::gcd(num, g);
		num /= g;
		den *= r.den / g;
		return *this;
	}
	rational& operator-=(const rational& r) {
		T g = std::gcd(den, r.den);
		den /= g;
		num = num * (r.den / g) - r.num * den;
		g = std::gcd(num, g);
		num /= g;
		den *= r.den / g;
		return *this;
	}
	rational& operator*=(const rational& r) {
		T g1 = std::gcd(num, r.den);
		T g2 = std::gcd(den, r.num);
		num = (num / g1) * (r.num / g2);
		den = (den / g2) * (r.den / g1);
		return *this;
	}
	rational& operator/=(const rational& r) {
		T g1 = std::gcd(num, r.num);
		T g2 = std::gcd(den, r.den);
		num = (num / g1) * (r.den / g2);
		den = (den / g2) * (r.num / g1);
		if (den < 0) num *= -1, den *= -1;
		return *this;
	}
	rational operator-() const {
		return rational(-num, den);
	}
	friend rational operator+(const rational& l, const rational& r) {
		return rational(l) += r;
	}
	friend rational operator-(const rational& l, const rational& r) {
		return rational(l) -= r;
	}
	friend rational operator*(const rational& l, const rational& r) {
		return rational(l) *= r;
	}
	friend rational operator/(const rational& l, const rational& r) {
		return rational(l) /= r;
	}
	friend auto operator<=>(const rational& l, const rational& r) {
		return l.num * r.den <=> l.den * r.num;
	}
	friend bool operator==(const rational& l, const rational& r) {
		return l.num * r.den == l.den * r.num;
	}
	template <typename D = double> D val() {
		return D(num) / D(den);
	}
	friend std::ostream& operator<<(std::ostream& os, const rational& r) {
		return os << r.num << "/" << r.den;
	}
};
}  // namespace cho
