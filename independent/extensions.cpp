// Second implementation of the extension test. Use extensions.py for input.
// No obligatory numerator factor, prime-power sign rules, or real cuts.
#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <map>
#include <numeric>
#include <utility>
#include <vector>

#ifdef NDEBUG
#error Enable assertions for verification.
#endif

using I = std::int64_t;
using Wide = __int128;
using Point = std::pair<I, I>;
using Points = std::vector<Point>;
constexpr I MaxHeight = 1'000'000'000'000;
std::vector<int> primes;

I mod(I x, I p) {
    return (x % p + p) % p;
}

I power(I x, I e, I p) {
    I r = 1;
    x = mod(x, p);
    while (e) {
        if (e & 1) r = r*x % p;
        e >>= 1;
        x = x*x % p;
    }
    return r;
}

I root(Wide n) {
    assert(n >= 0);
    I t = I(std::sqrt(static_cast<long double>(n)));
    while (Wide(t)*t > n) --t;
    while (Wide(t+1)*(t+1) <= n) ++t;
    return t;
}

I squarefree(I n) {
    for (I p : primes) {
        if (p*p > n) break;
        while (n % (p*p) == 0) n /= p*p;
    }
    return n;
}

struct Rule {
    I p;
    std::vector<I> ok;
};

struct Search {
    Points xs;
    I B;
    I denominators = 0, roots = 0, numerators = 0;
    Points hits;

    // For each known entry with order below e, test valuation parity
    // and, at odd primes, agreement of the characters of the unit parts.
    bool local(I p, int e) const {
        I unit = 0;
        for (auto [a, b] : xs) {
            int order = 0;
            while (a % p == 0) { a /= p; ++order; }
            while (b % p == 0) { b /= p; --order; }
            if (order < e) {
                if ((e-order) % 2 != 0) return false;
                if (p > 2) {
                    I ch = power(a*b, (p-1)/2, p);
                    if (unit && ch != unit) return false;
                    unit = ch;
                }
            }
        }
        return true;
    }

    bool valid(I n, I d) const {
        if (!n || std::abs(n) > B || std::gcd(n, d) != 1) return false;
        for (auto [a, b] : xs) {
            if (n == a && d == b) return false;
            Wide value = Wide(b*d)*(b*d+a*n);
            if (value < 0) return false;
            I r = root(value);
            if (Wide(r)*r != value) return false;
        }
        return true;
    }

    // For m coprime to p, evaluate all possibilities for t/m modulo p.
    std::vector<Rule> make_rules(I D, I A, I R, I C) const {
        std::vector<Rule> rules;
        for (I p : primes) {
            if (p > 257) break;
            if (p < 23 || A % p == 0 || D % p == 0) continue;
            std::vector<I> ok;
            std::vector<bool> square(p);
            for (I i = 0; i < p; ++i) square[i*i % p] = true;
            I factor = mod(C*power(A, p-2, p), p);
            for (I j = 0; j < p; ++j) {
                I n = mod((j*j-R*R)*factor, p);
                bool pass = true;
                for (auto [a, b] : xs) {
                    if (!square[mod((b*D % p)*(b*D+a*n), p)]) {
                        pass = false;
                        break;
                    }
                }
                if (pass) ok.push_back(j);
            }
            rules.push_back({p, ok});
        }
        std::sort(rules.begin(), rules.end(), [](const Rule& x, const Rule& y) {
            I lhs = I(x.ok.size())*y.p, rhs = I(y.ok.size())*x.p;
            return lhs == rhs ? x.p < y.p : lhs < rhs;
        });
        return rules;
    }

    void scan_class(I D, const std::vector<int>& bad2) {
        // bD = C R². Choose the pivot A/b with the smallest upper bound on t.
        I A = 0, R = 0, C = 0, H = 1'000'000'001;
        for (auto [a, b] : xs) {
            I c = squarefree(D*b), r = root(D*b/c);
            assert(c*r*r == b*D);
            I T = root((b+std::abs(a))*B/c);
            if (T < H) { A = a; R = r; C = c; H = T; }
        }
        assert(A && H <= 100'000'000);
        auto rules = make_rules(D, A, R, C);
        int M = int(root(B/D));
        std::vector<bool> allowed(M+1, true);
        for (int p : bad2) {
            if (p > M) break;
            if (D % p) for (int j = p; j <= M; j += p) allowed[j] = false;
        }
        for (int p : primes) {
            if (p > M || p > D) break;
            if (D % p == 0 && !local(p, 3))
                for (int j = p; j <= M; j += p) allowed[j] = false;
        }
        std::map<std::vector<int>, std::vector<I>> classes;
        for (I m = 1; m <= M; ++m) {
            if (!allowed[m]) continue;
            ++denominators;
            I L = 1;
            std::vector<int> key;
            for (int i = 0; i < int(rules.size()) && L <= H; ++i) {
                if (m % rules[i].p) {
                    L *= rules[i].p;
                    key.push_back(i);
                }
            }
            assert(L > H);
            if (!classes.count(key)) {
                std::vector<I> lifts{0};
                for (int i : key) {
                    std::vector<I> next;
                    I p = rules[i].p;
                    I idempotent = (L/p)*power(L/p, p-2, p) % L;
                    for (I z : rules[i].ok)
                        for (I t : lifts)
                            next.push_back((z*idempotent+t) % L);
                    lifts.swap(next);
                }
                classes[key] = lifts;
            }
            // L exceeds the full t range. Each residue gives at most one t.
            I d = D*m*m;
            for (I z : classes[key]) {
                I t = (z*m) % L;
                if (t > H) continue;
                ++roots;
                I value = C*(t*t-R*R*m*m);
                if (value % A) continue;
                ++numerators;
                if (valid(value/A, d)) hits.emplace_back(value/A, d);
            }
        }
    }

    void run() {
        I g = 0;
        for (auto [x, y] : xs) g = std::gcd(g, x*y);
        std::vector<I> classes{1};
        std::vector<int> bad2;
        for (auto p : primes) {
            if (g % p == 0 && local(p, 1)) {
                auto size = classes.size();
                for (std::size_t i = 0; i < size; ++i) classes.push_back(classes[i]*p);
            }
            if (I(p)*p > B && p > g) break;
            if (!local(p, 2)) bad2.push_back(p);
        }
        for (I d : classes) scan_class(d, bad2);
    }
};

int main() {
    std::vector<bool> sieve(1'000'001, true);
    for (int i = 2; i <= 1'000'000; ++i) {
        if (!sieve[i]) continue;
        primes.push_back(i);
        for (int j = i+i; j <= 1'000'000; j += i) sieve[j] = false;
    }
    int size;
    I bound;
    while (std::cin >> size >> bound) {
        assert((size == 5 || size == 6) && bound >= 1 && bound <= MaxHeight);
        Search test;
        test.B = bound;
        for (int i = 0; i < size; ++i) {
            I x, y;
            if (!(std::cin >> x >> y)) return 1;
            assert(x && x >= -5000 && x <= 5000 && y > 0 && y <= 5000);
            assert(std::gcd(x, y) == 1);
            test.xs.emplace_back(x, y);
        }
        test.run();
        std::cout << test.denominators << ' ' << test.roots << ' ' << test.numerators;
        for (auto [a, b] : test.hits) std::cout << ' ' << a << '/' << b;
        std::cout << '\n';
    }
}
