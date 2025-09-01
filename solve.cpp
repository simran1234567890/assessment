// solve.cpp
// Build: g++ -std=gnu++17 -O2 solve.cpp -o solve
// Run:   ./solve < input.json
//
// Requires: json.hpp (nlohmann/json single header) in the same folder.
// Uses header-only Boost.Multiprecision (cpp_int).

#include <iostream>
#include <vector>
#include <string>
#include <unordered_set>
#include <algorithm>
#include <stdexcept>
#include <cctype>

#include <boost/multiprecision/cpp_int.hpp>
using boost::multiprecision::cpp_int;

#include "json.hpp"
using json = nlohmann::json;

// ---------- gcd / lcm on cpp_int ----------
static inline cpp_int abs_cpp(const cpp_int& x) { return x < 0 ? -x : x; }

static cpp_int gcd_cpp(cpp_int a, cpp_int b) {
    a = abs_cpp(a); b = abs_cpp(b);
    while (b != 0) { cpp_int t = a % b; a = b; b = t; }
    return a;
}

static cpp_int lcm_cpp(const cpp_int& a, const cpp_int& b) {
    if (a == 0 || b == 0) return 0;
    return abs_cpp(a / gcd_cpp(a, b) * b);
}

// ---------- exact big rational ----------
struct BigRat {
    cpp_int num{0};
    cpp_int den{1}; // always > 0

    BigRat() = default;
    BigRat(long long v) : num(v), den(1) {}
    BigRat(const cpp_int& n) : num(n), den(1) {}
    BigRat(const cpp_int& n, const cpp_int& d) : num(n), den(d) { normalize(); }

    void normalize() {
        if (den == 0) throw std::runtime_error("Zero denominator in BigRat");
        if (den < 0) { den = -den; num = -num; }
        cpp_int g = gcd_cpp(abs_cpp(num), den);
        if (g != 0) { num /= g; den /= g; }
        else { den = 1; }
    }

    // arithmetic
    friend BigRat operator+(const BigRat& a, const BigRat& b) {
        BigRat r(a.num * b.den + b.num * a.den, a.den * b.den);
        r.normalize(); return r;
    }
    friend BigRat operator-(const BigRat& a, const BigRat& b) {
        BigRat r(a.num * b.den - b.num * a.den, a.den * b.den);
        r.normalize(); return r;
    }
    friend BigRat operator*(const BigRat& a, const BigRat& b) {
        BigRat r(a.num * b.num, a.den * b.den);
        r.normalize(); return r;
    }
    friend BigRat operator/(const BigRat& a, const BigRat& b) {
        if (b.num == 0) throw std::runtime_error("Division by zero in BigRat");
        BigRat r(a.num * b.den, a.den * b.num);
        r.normalize(); return r;
    }
    BigRat& operator+=(const BigRat& o) { *this = *this + o; return *this; }
    BigRat& operator-=(const BigRat& o) { *this = *this - o; return *this; }
    BigRat& operator*=(const BigRat& o) { *this = *this * o; return *this; }
    BigRat& operator/=(const BigRat& o) { *this = *this / o; return *this; }

    friend bool operator==(const BigRat& a, const BigRat& b) {
        // assume normalized
        return a.num == b.num && a.den == b.den;
    }
    friend bool operator!=(const BigRat& a, const BigRat& b) { return !(a == b); }
};

// ---------- base conversion (supports up to base 36) ----------
static int digit_of(char c) {
    if (c >= '0' && c <= '9') return c - '0';
    if (c >= 'a' && c <= 'z') return 10 + (c - 'a');
    if (c >= 'A' && c <= 'Z') return 10 + (c - 'A');
    return -1;
}
static cpp_int parse_in_base(const std::string& s, int base) {
    cpp_int res = 0;
    for (char c : s) {
        if (c == '_' || c == ' ') continue;
        int d = digit_of(c);
        if (d < 0 || d >= base)
            throw std::runtime_error("Invalid digit for base " + std::to_string(base));
        res *= base;
        res += d;
    }
    return res;
}

// ---------- polynomial over BigRat: a[0] + a[1] x + ... + a[d] x^d ----------
struct Poly {
    std::vector<BigRat> a; // ascending power

    Poly() {}
    explicit Poly(int deg) : a(deg + 1, BigRat(0)) {}

    static Poly constant(const BigRat& c) { Poly p(0); p.a[0] = c; return p; }

    int deg() const {
        int d = (int)a.size() - 1;
        while (d > 0 && a[d].num == 0) --d;
        return d;
    }
    void normalize() { a.resize(deg() + 1); }
};

static Poly add(const Poly& p, const Poly& q) {
    Poly r; r.a.assign(std::max(p.a.size(), q.a.size()), BigRat(0));
    for (size_t i = 0; i < r.a.size(); ++i) {
        BigRat pi = (i < p.a.size() ? p.a[i] : BigRat(0));
        BigRat qi = (i < q.a.size() ? q.a[i] : BigRat(0));
        r.a[i] = pi + qi;
    }
    r.normalize(); return r;
}
static Poly mul(const Poly& p, const Poly& q) {
    Poly r; r.a.assign(p.a.size() + q.a.size() - 1, BigRat(0));
    for (size_t i = 0; i < p.a.size(); ++i)
        for (size_t j = 0; j < q.a.size(); ++j)
            r.a[i + j] = r.a[i + j] + (p.a[i] * q.a[j]);
    r.normalize(); return r;
}
static Poly mul_scalar(const Poly& p, const BigRat& s) {
    Poly r = p;
    for (auto& c : r.a) c *= s;
    r.normalize(); return r;
}
static Poly poly_x_minus(const cpp_int& t) {
    Poly p(1);
    p.a[0] = BigRat(-t);
    p.a[1] = BigRat(1);
    return p;
}
static BigRat eval(const Poly& p, const cpp_int& x) {
    BigRat acc(0);
    for (int i = (int)p.a.size() - 1; i >= 0; --i) {
        acc = acc * BigRat(x) + p.a[i];
    }
    return acc;
}

// Lagrange interpolation on given k points (distinct x)
static Poly interpolate(const std::vector<std::pair<cpp_int, cpp_int>>& pts) {
    int k = (int)pts.size();
    Poly P(0); P.a[0] = BigRat(0);
    for (int i = 0; i < k; ++i) {
        cpp_int xi = pts[i].first;
        cpp_int yi = pts[i].second;
        Poly numer(0); numer.a[0] = BigRat(1);
        cpp_int denom = 1;
        for (int j = 0; j < k; ++j) if (j != i) {
            numer = mul(numer, poly_x_minus(pts[j].first));
            denom *= (xi - pts[j].first);
        }
        if (denom == 0) throw std::runtime_error("Duplicate x in subset");
        BigRat scale(yi, denom);
        Poly term = mul_scalar(numer, scale);
        P = add(P, term);
    }
    P.normalize();
    return P;
}

// generate all k-combinations of indices [0..n-1]
static void choose_k(int n, int k, int start, std::vector<int>& cur, std::vector<std::vector<int>>& out) {
    if ((int)cur.size() == k) { out.push_back(cur); return; }
    for (int i = start; i <= n - (k - (int)cur.size()); ++i) {
        cur.push_back(i);
        choose_k(n, k, i + 1, cur, out);
        cur.pop_back();
    }
}

int main() {
    std::ios::sync_with_stdio(false);
    std::cin.tie(nullptr);

    // Read entire stdin as JSON text
    std::string input((std::istreambuf_iterator<char>(std::cin)), std::istreambuf_iterator<char>());
    if (input.empty()) {
        std::cerr << "Error: no JSON provided on stdin.\n";
        return 1;
    }

    json J = json::parse(input);

    int n = J["keys"]["n"].get<int>();
    int k = J["keys"]["k"].get<int>();
    int m = k - 1;

    // Collect (x, y) points
    std::vector<std::pair<cpp_int, cpp_int>> points;
    points.reserve(n);
    for (auto it = J.begin(); it != J.end(); ++it) {
        if (it.key() == "keys") continue;
        // key is x (integer in string)
        int x = std::stoi(it.key());
        int base = std::stoi(it.value().at("base").get<std::string>());
        std::string val = it.value().at("value").get<std::string>();
        cpp_int y = parse_in_base(val, base);
        points.push_back({ cpp_int(x), y });
    }

    if ((int)points.size() != n) {
        // Not fatal; proceed with what we have
        n = (int)points.size();
    }

    // All k-subsets
    std::vector<std::vector<int>> subsets;
    std::vector<int> cur;
    choose_k(n, k, 0, cur, subsets);

    // Search for polynomial with maximum agreement
    int best_match = -1;
    Poly best_poly;
    bool got = false;

    for (const auto& idxs : subsets) {
        // build subset, check duplicate x
        std::unordered_set<std::string> seen;
        std::vector<std::pair<cpp_int, cpp_int>> sub;
        sub.reserve(k);
        bool dupx = false;
        for (int id : idxs) {
            std::string sx = points[id].first.convert_to<std::string>();
            if (seen.count(sx)) { dupx = true; break; }
            seen.insert(sx);
            sub.push_back(points[id]);
        }
        if (dupx) continue;

        Poly P;
        try { P = interpolate(sub); }
        catch (...) { continue; }

        // verify on all n points
        int ok = 0;
        for (int i = 0; i < n; ++i) {
            BigRat v = eval(P, points[i].first);
            if (v.den == 0) continue;
            if (v == BigRat(points[i].second)) ++ok;
        }

        if (!got || ok > best_match) {
            got = true;
            best_match = ok;
            best_poly = P;
            if (ok == n) break; // perfect fit
        }
    }

    if (!got) {
        std::cerr << "Failed to interpolate a polynomial. Check input.\n";
        return 2;
    }

    // Scale to integer coefficients
    cpp_int L = 1;
    for (const auto& c : best_poly.a) {
        L = lcm_cpp(L, abs_cpp(c.den));
    }
    std::vector<cpp_int> coeff(best_poly.a.size(), 0);
    for (size_t i = 0; i < best_poly.a.size(); ++i) {
        cpp_int num = best_poly.a[i].num;
        cpp_int den = best_poly.a[i].den;
        if (den < 0) { den = -den; num = -num; }
        coeff[i] = (L / den) * num; // exact
    }
    // trim leading zeros
    while (coeff.size() > 1 && coeff.back() == 0) coeff.pop_back();
    int deg = (int)coeff.size() - 1;

    // ---- Output ----
    std::cout << "degree " << deg << " (expected " << m << ")\n";
    std::cout << "fit_points " << best_match << " / " << n << "\n";

    // Ascending a0..am
    std::cout << "coeff_ascending:";
    for (size_t i = 0; i < coeff.size(); ++i) {
        std::cout << (i ? " " : " ") << coeff[i];
    }
    std::cout << "\n";

    // Descending am..a0
    std::cout << "coeff_descending:";
    for (int i = (int)coeff.size() - 1; i >= 0; --i) {
        std::cout << " " << coeff[i];
    }
    std::cout << "\n";

    // If quadratic, also print a b c and c only (for convenience)
    if (deg == 2) {
        cpp_int a2 = coeff[2], b1 = coeff[1], c0 = coeff[0];
        // If scaled, divide by L to get exact rationals
        if (L != 1) {
            std::cout << "note L " << L << " (coeffs shown are integer-scaled by L)\n";
        }
        std::cout << "quadratic_a_b_c " << a2 << " " << b1 << " " << c0 << "\n";
        std::cout << "c_only " << c0 << "\n";
    } else {
        if (L != 1) std::cout << "note L " << L << "\n";
        // Also print constant term for all degrees
        std::cout << "c (constant term) " << coeff[0] << "\n";
    }

    return 0;
}
