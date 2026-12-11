// Independent Konavle sieve. Run via grid.py, which reads primes.json.
// This program checks each lifted triple by addition in the reduced curve.
// No subgroup indexing, discrete logarithms, or bit masks are used.
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <set>
#include <utility>
#include <vector>

#ifdef NDEBUG
#error Enable assertions for verification.
#endif

using Int = std::int64_t;
using Point = std::pair<int, int>;
using Triple = std::array<int, 3>;
constexpr Point O{-1, 0};

struct Field {
    int p;
    std::vector<int> inverse;
    std::vector<bool> square, good;
    Point generators[3];
    std::vector<Point> multiples[3];

    int mod(Int x) const {
        int z = x % p;
        return z < 0 ? z + p : z;
    }

    Point add(Point a, Point b) const {
        if (a == O) return b;
        if (b == O) return a;
        Int x = a.first, y = a.second, u = b.first, v = b.second;
        if (x == u && mod(v + y) == 0) return O;
        Int slope = x == u ? mod((3*x*x - 48*x - 1404) * inverse[mod(2*y)])
                           : mod((v-y) * inverse[mod(u-x)]);
        int h = mod(slope*slope + 24 - x - u);
        return {h, mod(slope*(u-h) - v)};
    }

    Point times(Point a, int n) const {
        if (!n) return O;
        if (n < 0) return times({a.first, mod(-a.second)}, -n);
        auto b = times(add(a, a), n/2);
        return n % 2 ? add(a, b) : b;
    }

    bool accepts(Point s) const {
        if (s == O || s == Point{0, 0}) return true;
        auto [x, y] = s;
        int n = mod(5*y + 24*x + 936), d = mod(5*y - 51*x - 936);
        if (!n && !d) {
            // The alternate chart yields -u. The test only uses u squared.
            auto [u, v] = add(s, Point{0, 0});
            n = mod(5*v + 24*u + 936);
            d = mod(5*v - 51*u - 936);
        }
        // Unusable denominators cannot justify a rejection.
        return !d || good[mod(Int(n)*inverse[d])];
    }

    Field(int prime, int q, const std::vector<int>& factors, int next_modulus)
        : p(prime), inverse(p), square(p), good(p) {
        assert(p > 5 && p <= 65536 && p != 13 && p != 43);
        for (int i = 2; i*i <= p; ++i) assert(p % i);
        for (int i = 0; i < p; ++i) square[mod(Int(i)*i)] = true;
        inverse[1] = 1;
        for (int i = 2; i < p; ++i)
            inverse[i] = mod(-Int(p/i)*inverse[p%i]);
        for (int i = 0; i < p; ++i) {
            Int t = mod(Int(i)*i), power = 1, value = 0;
            for (int c : {256, -2816, -1184, 17200, 47617, 85798, 37057, -8, 2704}) {
                value += power*c;
                power = mod(power*t);
            }
            good[i] = square[mod(value)];
        }
        generators[0] = {mod(-27), mod(27)};
        generators[1] = {mod(-26), mod(52)};
        generators[2] = {mod(-18), mod(108)};
        for (int i = 0; i < 3; ++i) {
            Point step = generators[i];
            Int x = step.first, y = step.second;
            assert(mod(y*y - x*(x*x - 24*x - 1404)) == 0);
            for (int m : factors) step = times(step, m);
            assert(times(step, q) == O);
            // During the initial stages, store jG for every coefficient j.
            // Thereafter store jMG for the q lifts around a known vector.
            if (next_modulus) step = generators[i];
            Point cur = O;
            for (int k = 0; k < (next_modulus ? next_modulus : q); ++k) {
                multiples[i].push_back(cur);
                cur = add(cur, step);
            }
            assert(cur == O);
        }
    }

    Point combination(Triple v) const {
        return add(add(times(generators[0], v[0]), times(generators[1], v[1])),
                   times(generators[2], v[2]));
    }

    Point at(int i, int j, int k) const {
        return add(add(multiples[0][i], multiples[1][j]), multiples[2][k]);
    }
};

void check_lifts(const std::vector<Field>& fields, Triple v, int q) {
    // Reuse the two prefix sums, then test each of the q^3 triples.
    const int n = int(fields.size());
    std::vector<Point> base, first(n), second(n);
    for (const auto& f : fields) base.push_back(f.combination(v));
    for (int i = 0; i < q; ++i) {
        for (int w = 0; w < n; ++w)
            first[w] = fields[w].add(base[w], fields[w].multiples[0][i]);
        for (int j = 0; j < q; ++j) {
            for (int w = 0; w < n; ++w)
                second[w] = fields[w].add(first[w], fields[w].multiples[1][j]);
            for (int k = 0; k < q; ++k) {
                bool alive = true;
                for (int w = 0; w < n; ++w) {
                    const auto& f = fields[w];
                    if (!f.accepts(f.add(second[w], f.multiples[2][k]))) {
                        alive = false;
                        break;
                    }
                }
                assert(alive == (i == 0 && j == 0 && k == 0));
            }
        }
    }
}

int main() {
    std::vector<Triple> current{{0, 0, 0}};
    std::vector<int> factors;
    std::set<int> primes;
    int m = 1, q, n;
    bool initial = true;
    while (std::cin >> q >> n) {
        if (q == -1) {
            assert(initial && m == 110880 && current.size() == 24);
            initial = false;
            m /= 2;
            factors = {m};
            std::set<Triple> reduced;
            for (auto v : current) {
                for (int& x : v) x = (x + m/2) % m - m/2;
                reduced.insert(v);
            }
            assert(reduced.size() == 8);
            current.assign(reduced.begin(), reduced.end());
            for (auto v : current)
                std::cout << "base " << v[0] << " " << v[1] << " " << v[2] << '\n';
            continue;
        }
        assert(q >= 2 && q <= 139 && n >= 0 && n <= 736);
        assert(!initial || m*q <= 110880);
        std::vector<Field> fields;
        fields.reserve(n);
        for (int i = 0; i < n; ++i) {
            int p;
            if (!(std::cin >> p)) return 1;
            assert(p > 5 && p <= 65536 && primes.insert(p).second);
            fields.emplace_back(p, q, factors, initial ? m*q : 0);
        }
        if (initial) {
            std::vector<Triple> next;
            for (auto [a, b, c] : current)
                for (int i = a; i < m*q; i += m)
                    for (int j = b; j < m*q; j += m)
                        for (int k = c; k < m*q; k += m) {
                            bool good = true;
                            for (const auto& f : fields)
                                if (!f.accepts(f.at(i, j, k))) {
                                    good = false;
                                    break;
                                }
                            if (good) next.push_back({i, j, k});
                        }
            current.swap(next);
            m *= q;
            std::cout << "initial " << m << " " << current.size() << '\n';
        } else {
            for (const auto& v : current) check_lifts(fields, v, q);
            std::cout << "extension " << q << " " << 8LL*q*q*q << '\n';
        }
        factors.push_back(q);
    }
    assert(!initial && primes.size() == 736);
    std::cout << "primes " << primes.size() << '\n';
}
