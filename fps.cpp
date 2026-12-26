#pragma once
#include <bits/stdc++.h>
#include <atcoder/convolution>
#include <atcoder/modint>

namespace cho {
template <class T,
		  std::vector<T> (*conv)(const std::vector<T>&, const std::vector<T>&)>
struct FormalPowerSeries : std::vector<T> {
	using std::vector<T>::vector;
	using P = FormalPowerSeries;

	P pre(int deg) const {
		assert(deg >= 0);
		return P(this->begin(), this->begin() + std::min((int)ssize(*this), deg));
	}

	P rev(int deg = -1) const {
		P ret(*this);
		if (deg != -1) ret.resize(deg, T(0));
		reverse(begin(ret), end(ret));
		return ret;
	}

	void shrink() {
		while (!this->empty() && this->back() == T(0)) this->pop_back();
	}

	P operator+(const P& r) const {
		return P(*this) += r;
	}

	P operator+(const T& v) const {
		return P(*this) += v;
	}

	P operator-(const P& r) const {
		return P(*this) -= r;
	}

	P operator-(const T& v) const {
		return P(*this) -= v;
	}

	P operator*(const P& r) const {
		return P(*this) *= r;
	}

	P operator*(const T& v) const {
		return P(*this) *= v;
	}

	P operator/(const P& r) const {
		return P(*this) /= r;
	}

	P operator%(const P& r) const {
		return P(*this) %= r;
	}

	P& operator+=(const P& r) {
		if (ssize(r) > ssize(*this)) this->resize(ssize(r));
		for (int i = 0; i < ssize(r); i++) (*this)[i] += r[i];
		return *this;
	}

	P& operator-=(const P& r) {
		if (ssize(r) > ssize(*this)) this->resize(ssize(r));
		for (int i = 0; i < ssize(r); i++) (*this)[i] -= r[i];
		return *this;
	}

	P& operator*=(const P& r) {
		if (this->empty() || r.empty()) {
			this->clear();
			return *this;
		}
		auto ret = conv(*this, r);
		return *this = {begin(ret), end(ret)};
	}

	// / と % は多項式の商と余り。どちらも末尾の 0 を取り除く。
	P& operator/=(const P& r) {
		P divisor(r);
		divisor.shrink();
		assert(!divisor.empty());
		shrink();
		if (ssize(*this) < ssize(divisor)) {
			this->clear();
			return *this;
		}
		const int n = ssize(*this) - ssize(divisor) + 1;
		return *this = (rev().pre(n) * divisor.rev().inv(n)).pre(n).rev(n);
	}

	P& operator%=(const P& r) {
		return *this = div_mod(r).second;
	}

	std::pair<P, P> div_mod(const P& r) const {
		P q = *this / r;
		P rem = *this - q * r;
		rem.shrink();
		return {std::move(q), std::move(rem)};
	}

	P operator-() const {
		P ret(ssize(*this));
		for (int i = 0; i < ssize(*this); i++) ret[i] = -(*this)[i];
		return ret;
	}

	P& operator+=(const T& r) {
		if (this->empty()) this->resize(1);
		(*this)[0] += r;
		return *this;
	}

	P& operator-=(const T& r) {
		if (this->empty()) this->resize(1);
		(*this)[0] -= r;
		return *this;
	}

	P& operator*=(T v) {
		for (int i = 0; i < ssize(*this); i++) (*this)[i] *= v;
		return *this;
	}

	P dot(const P& r) const {
		P ret(std::min(ssize(*this), ssize(r)));
		for (int i = 0; i < ssize(ret); i++) ret[i] = (*this)[i] * r[i];
		return ret;
	}

	P operator>>(int sz) const {
		assert(sz >= 0);
		if (ssize(*this) <= sz) return {};
		P ret(*this);
		ret.erase(ret.begin(), ret.begin() + sz);
		return ret;
	}

	P operator<<(int sz) const {
		assert(sz >= 0);
		P ret(*this);
		ret.insert(ret.begin(), sz, T(0));
		return ret;
	}

	T operator()(T x) const {
		T r = 0, w = 1;
		for (auto& v : *this) {
			r += w * v;
			w *= x;
		}
		return r;
	}

	P diff() const {
		P ret(std::max(0, (int)ssize(*this) - 1));
		for (int i = 1; i < ssize(*this); i++) ret[i - 1] = (*this)[i] * T(i);
		return ret;
	}

	P integral() const {
		P ret(ssize(*this) + 1);
		ret[0] = T(0);
		for (int i = 0; i < ssize(*this); i++)
			ret[i + 1] = (*this)[i] / T(i + 1);
		return ret;
	}

	// F(0) must not be 0
	P inv(int deg = -1) const {
		if (deg == -1) deg = ssize(*this);
		if (deg == 0) return {};
		assert(deg > 0 && !this->empty() && (*this)[0] != T(0));
		P ret{T(1) / (*this)[0]};
		for (int i = 1; i < deg; i <<= 1) {
			const int m = std::min(2 * i, deg);
			ret = (ret + ret - ret * ret * pre(m)).pre(m);
			ret.resize(m);
		}
		return ret;
	}

	// F(0) must be 1
	P log(int deg = -1) const {
		if (deg == -1) deg = ssize(*this);
		if (deg == 0) return {};
		assert(deg > 0 && !this->empty() && (*this)[0] == T(1));
		P ret = pre(deg).diff() * inv(deg - 1);
		ret.resize(deg - 1);
		return ret.integral();
	}

	// F(0) must be 0
	P exp(int deg = -1) const {
		if (deg == -1) deg = ssize(*this);
		if (deg == 0) return {};
		assert(deg > 0 && (this->empty() || (*this)[0] == T(0)));
		P ret{T(1)};
		for (int i = 1; i < deg; i <<= 1) {
			const int m = std::min(2 * i, deg);
			ret = (ret * (pre(m) + T(1) - ret.log(m))).pre(m);
		}
		return ret;
	}

	P pow(long long k, int deg = -1) const {
		if (deg == -1) deg = ssize(*this);
		assert(k >= 0 && deg >= 0);
		if (deg == 0) return {};
		if (k == 0) {
			P ret(deg);
			ret[0] = T(1);
			return ret;
		}
		int i = 0;
		while (i < ssize(*this) && (*this)[i] == T(0)) ++i;
		if (i == ssize(*this) || i > (deg - 1) / k) return P(deg);
		const int shift = i * k, m = deg - shift;
		const T a = (*this)[i];
		P f = pre(i + m) >> i;
		f *= T(1) / a;
		return ((f.log(m) * T(k)).exp(m) * a.pow(k)) << shift;
	}

	P mod_pow(long long k, P g) const {
		assert(k >= 0);
		g.shrink();
		assert(!g.empty());
		if (ssize(g) == 1) return {};
		if (k == 0) return {T(1)};
		// 積の商が事前計算した逆元の長さに収まるようにする。
		P x = *this % g, ret{T(1)};
		P modinv = g.rev().inv();
		auto get_div = [&](P base) {
			if (ssize(base) < ssize(g)) {
				base.clear();
				return base;
			}
			const int n = ssize(base) - ssize(g) + 1;
			return (base.rev().pre(n) * modinv.pre(n)).pre(n).rev(n);
		};
		while (k > 0) {
			if (k & 1) {
				ret *= x;
				ret -= get_div(ret) * g;
				ret.shrink();
			}
			x *= x;
			x -= get_div(x) * g;
			x.shrink();
			k >>= 1;
		}
		return ret;
	}

	P taylor_shift(T c) const {
		if (this->empty()) return {};
		const int n = ssize(*this);
		std::vector<T> fac(n), invfac(n);
		fac[0] = invfac[0] = T(1);
		for (int i = 1; i < n; i++) fac[i] = fac[i - 1] * T(i);
		invfac[n - 1] = T(1) / fac[n - 1];
		for (int i = n - 1; i > 1; i--) invfac[i - 1] = invfac[i] * T(i);
		P p(*this);
		for (int i = 0; i < n; i++) p[i] *= fac[i];
		p = p.rev();
		P bs(n, T(1));
		for (int i = 1; i < n; i++)
			bs[i] = bs[i - 1] * c * invfac[i] * fac[i - 1];
		p = (p * bs).pre(n);
		p = p.rev();
		for (int i = 0; i < n; i++) p[i] *= invfac[i];
		return p;
	}
};
template <typename T>
using FPS = FormalPowerSeries<T, atcoder::convolution<T>>;
}  // namespace cho

using mint = atcoder::modint998244353;
using FPS = cho::FPS<mint>;
