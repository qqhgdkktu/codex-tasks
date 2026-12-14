// SubsetConnectivity(9,6), bounded-degree branch. C++17, no external libraries.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <numeric>
#include <vector>
using namespace std;
#ifdef NDEBUG
#error Assertions must be enabled
#endif
using u = unsigned long long;
static_assert(sizeof(u) == 8);
struct Mask {
    u a = 0, b = 0;
    inline Mask operator|(Mask x) const { return {a | x.a, b | x.b}; }
    inline Mask operator&(Mask x) const { return {a & x.a, b & x.b}; }
    inline Mask operator-(Mask x) const { return {a & ~x.a, b & ~x.b}; }
    inline bool operator==(Mask x) const { return a == x.a && b == x.b; }
    inline int size() const { return __builtin_popcountll(a) + __builtin_popcountll(b); }
    inline int gain(Mask used) const { return (*this - used).size(); }
};
constexpr int N = 9;
Mask triples[512], All, inc[9];
int subsets[84], edgebit[9][9], edges[36];
using Perm = array<int, N>;
using Tree = array<int, N>;
struct Item {
    Mask m;
    u e;
};
vector<Item> candidates[17];
vector<Tree> shapes;
int pc(int x) { return __builtin_popcount(x); }
int bit(int x) { return __builtin_ctz(x); }
void init() {
    int i = 0;
    for (int s = 0; s < 512; s++)
        if (pc(s) == 3) {
            subsets[i] = s;
            Mask m = i < 64 ? Mask{1ull << i, 0} : Mask{0, 1ull << (i - 64)};
            triples[s] = m;
            All = All | m;
            for (int j = 0; j < N; j++)
                if (s >> j & 1)
                    inc[j] = inc[j] | m;
            i++;
        }
    i = 0;
    for (int j = 0; j < 9; j++)
        for (int k = 0; k < j; k++) {
            edgebit[j][k] = edgebit[k][j] = i;
            edges[i++] = (1 << j) | (1 << k);
        }
}
inline u code(const Tree &t) {
    u e = 0;
    for (int j = 0; j < 9; j++)
        for (int b = t[j] & ((1 << j) - 1); b; b &= b - 1)
            e |= 1ull << edgebit[j][bit(b)];
    return e;
}
inline u relabel(u e, const Perm &p) {
    u s = 0;
    while (e) {
        int x = edges[__builtin_ctzll(e)];
        e &= e - 1;
        s |= 1ull << edgebit[p[bit(x)]][p[bit(x & (x - 1))]];
    }
    return s;
}
inline Mask cover(const Tree &t) {
    Mask m;
    for (int j = 0; j < N; j++)
        for (int b = t[j]; b; b &= b - 1)
            for (int c = b & (b - 1); c; c &= c - 1)
                m = m | triples[(1 << j) | (b & -b) | (c & -c)];
    return m;
}
// Scores >=14: either the double star (degrees 5 and 4), or three
// internal vertices (5,3,2), distinguished by the middle degree.
int shape(const Tree &t) {
    int cnt = 0, mid = 0;
    for (int x : t)
        if (pc(x) > 1) {
            int d = 0;
            for (int b = x; b; b &= b - 1)
                if (pc(t[bit(b)]) > 1)
                    ++d;
            ++cnt;
            if (d == 2)
                mid = pc(x);
        }
    return cnt == 2 ? 0 : mid;
}
// Enumerate all 9^7 Pruefer sequences. A vertex occurring x times has
// degree x+1; the tree covers sum x(x+1)/2 triples.
void makeTrees() {
    bool seen[8] = {};
    int num = 0;
    for (int w = 0; w < 4782969; w++) {
        int x = w, seq[7], deg[9] = {}, leaves = 0, top = 0, score = 0;
        for (int i = 0; i < 7; i++) {
            int j = x % 9;
            x /= 9;
            seq[i] = j;
            score += ++deg[j];
            top = max(top, deg[j]);
        }
        if (top > 4 || score < 10)
            continue;
        for (int i = 0; i < N; i++)
            if (!deg[i])
                leaves |= 1 << i;
        Tree t = {};
        for (int j : seq) {
            int l = bit(leaves);
            leaves &= leaves - 1;
            t[l] |= 1 << j;
            t[j] |= 1 << l;
            if (!--deg[j])
                leaves |= 1 << j;
        }
        int j = bit(leaves), k = bit(leaves & (leaves - 1));
        t[j] |= 1 << k;
        t[k] |= 1 << j;
        auto m = cover(t);
        assert(m.size() == score);
        candidates[score].push_back({m, code(t)});
        if (score >= 14 && !seen[shape(t)]) {
            shapes.push_back(t);
            seen[shape(t)] = true;
        }
        num++;
    }
    for (int i = 10; i <= 16; i++)
        printf("score %d: %zu\n", i, candidates[i].size());
    assert(shapes.size() == 4);
    printf("high score shapes %zu among %d candidates\n", shapes.size(), num);
    fflush(stdout);
}
bool common(Mask miss) {
    // Try deleting a leaf v with a partner w present in every nonsingleton
    // missed triple containing v, discarding singleton traces.
    int live = 511;
    while (live) {
        bool found = false;
        for (int x = live; x; x &= x - 1) {
            int v = bit(x), b = live ^ (1 << v);
            Mask mv = miss & inc[v];
            if (mv == Mask{}) {
                live = b;
                found = true;
                break;
            }
            for (int y = b; y; y &= y - 1) {
                int w = bit(y);
                if ((mv - inc[w]) == Mask{}) {
                    for (int z = 511 ^ live; z; z &= z - 1)
                        miss = miss - triples[(1 << v) | (1 << w) | (z & -z)];
                    live = b;
                    found = true;
                    break;
                }
            }
            if (found)
                break;
        }
        if (!found)
            return false;
    }
    return true;
}
// A second test uses the maximum spanning tree criterion. For each
// uncovered pair or triple S, give every edge of K[S] one unit of weight.
// A tree attains sum (|S|-1) precisely when it meets all demands.
bool maximumTree(Mask missing, u absent) {
    int weights[N][N] = {}, target = __builtin_popcountll(absent) + 2 * missing.size();
    while (absent) {
        int pair = edges[__builtin_ctzll(absent)];
        absent &= absent - 1;
        int x = bit(pair), y = bit(pair & (pair - 1));
        ++weights[x][y];
        ++weights[y][x];
    }
    while (missing.a || missing.b) {
        int s;
        if (missing.a) {
            s = subsets[__builtin_ctzll(missing.a)];
            missing.a &= missing.a - 1;
        } else {
            s = subsets[64 + __builtin_ctzll(missing.b)];
            missing.b &= missing.b - 1;
        }
        for (int a = s; a; a &= a - 1)
            for (int b = a & (a - 1); b; b &= b - 1) {
                ++weights[bit(a)][bit(b)];
                ++weights[bit(b)][bit(a)];
            }
    }
    int best[N] = {}, unseen = 511, weight = 0;
    while (unseen) {
        int v = bit(unseen);
        for (int b = unseen; b; b &= b - 1)
            if (best[bit(b)] > best[v])
                v = bit(b);
        weight += best[v];
        unseen ^= 1 << v;
        for (int b = unseen; b; b &= b - 1)
            best[bit(b)] = max(best[bit(b)], weights[v][bit(b)]);
    }
    return weight == target;
}

// An uncovered four-set A and two uncovered pairs v-x, v-y with
// v outside A and x,y in A cannot all be connected in a sixth tree:
// inside A there would already be a path from x to y.
bool forkObstruction(const array<u, 5> &prefix, u absent) {
    for (int s = 0; s < 512; s++)
        if (pc(s) == 4) {
            u internal = 0;
            for (int j = 0; j < 36; j++)
                if ((edges[j] & s) == edges[j])
                    internal |= 1ull << j;
            bool missing = true;
            for (u e : prefix)
                if (__builtin_popcountll(e & internal) == 3)
                    missing = false;
            if (!missing)
                continue;
            for (int v = 0; v < N; v++)
                if (!(s >> v & 1)) {
                    int x = -1;
                    for (int b = s; b; b &= b - 1) {
                        int y = bit(b);
                        if (!(absent >> edgebit[v][y] & 1))
                            continue;
                        if (x >= 0) {
                            printf("certificate");
                            for (u e : prefix)
                                printf(" %llu", e);
                            printf(" %d %d %d %d\n", s, v, x, y);
                            return true;
                        }
                        x = y;
                    }
                }
        }
    return false;
}

u nr[9] = {};
void go(const Tree &t) {
    vector<Perm> aut;
    Perm p;
    iota(p.begin(), p.end(), 0);
    u first = code(t);
    Mask a = cover(t);
    do {
        if (relabel(first, p) == first)
            aut.push_back(p);
    } while (next_permutation(p.begin(), p.end()));
    printf("first %llu shape %d aut %zu\n", first, shape(t), aut.size());
    fflush(stdout);
    int g1 = a.size();
    // Greedy order inside a hypothetical cover: the next tree maximises
    // the gain among the remaining trees. We break ties by increasing edge
    // code only from position three, after the two symmetry reductions.
    vector<Item> pool2;
    for (int w = g1; w >= 14; --w)
        for (auto y : candidates[w]) {
            int g = y.m.gain(a);
            if (g < (84 - g1 + 4) / 5)
                continue;
            bool keep = true;
            for (const auto &q : aut)
                if (relabel(y.e, q) < y.e) {
                    keep = false;
                    break;
                }
            if (keep)
                pool2.push_back(y);
        }
    printf("second %zu\n", pool2.size());
    fflush(stdout);

    for (auto y : pool2) {

        Mask b = a | y.m;
        int g2 = b.size() - g1;
        // The next r gains cannot exceed g2. Even after r maximal steps,
        // the next gain is at least the ceiling of the new average.
        int req3 = (84 - b.size() + 3) / 4;
        int req4 = (84 - b.size() - g2 + 2) / 3;
        int req5 = (84 - b.size() - g2 * 2 + 1) / 2;
        assert(req5 >= 10);
        vector<Item> third, fourth, fifth;
        for (int w = g1; w >= req5; w--)
            for (auto z : candidates[w]) {
                int h = z.m.gain(b);
                if (h < req5 || z.m.gain(a) > g2)
                    continue;
                if (h >= req3)
                    third.push_back(z);
                if (h >= req4)
                    fourth.push_back(z);
                fifth.push_back(z);
            }
        nr[2]++;
        nr[3] += third.size();
        for (auto z : third) {

            Mask c = b | z.m;
            int g3 = c.size() - b.size();
            int min4 = (84 - c.size() + 2) / 3;
            vector<Item> fourthNow;
            for (auto t4 : fourth)
                if (t4.m.gain(c) >= min4 &&
                    (t4.m.gain(b) < g3 || (t4.m.gain(b) == g3 && t4.e > z.e)))
                    fourthNow.push_back(t4);
            if (fourthNow.empty())
                continue;
            int min5 = (84 - c.size() - g3 + 1) / 2;
            vector<Item> fifthNow;
            for (auto t5 : fifth)
                if (t5.m.gain(c) >= min5 &&
                    (t5.m.gain(b) < g3 || (t5.m.gain(b) == g3 && t5.e > z.e)))
                    fifthNow.push_back(t5);
            nr[4] += fourthNow.size();
            for (auto t4 : fourthNow) {

                Mask d = c | t4.m;
                int g4 = d.size() - c.size();
                int need5 = (84 - d.size() + 1) / 2;
                for (auto t5 : fifthNow) {
                    int h = t5.m.gain(d);
                    if (h < need5 || t5.m.gain(c) > g4 ||
                        (t5.m.gain(c) == g4 && t5.e <= t4.e))
                        continue;
                    nr[5]++;
                    Mask missing = All - (d | t5.m);
#ifdef MST_ONLY
                    if (!maximumTree(missing, 0))
                        continue;
#else
                    if (!common(missing))
                        continue;
                    assert(maximumTree(missing, 0));
#endif
                    nr[6]++;
                    u absent = ((1ull << 36) - 1) & ~(first | y.e | z.e | t4.e | t5.e);
                    if (!maximumTree(missing, absent))
                        continue;
                    nr[7]++;
                    if (!forkObstruction({first, y.e, z.e, t4.e, t5.e}, absent))
                        nr[8]++;
                }
            }
        }
        if (nr[2] % 500 == 0) {
            printf("g %d %d pool %zu %zu %zu; ", g1, g2, third.size(), fourth.size(),
                   fifth.size());
            for (int i = 2; i <= 8; i++)
                printf("%llu ", nr[i]);
            puts("");
            fflush(stdout);
        }
    }
    for (int i = 2; i <= 8; i++)
        printf("%llu ", nr[i]);
    puts("");
    fflush(stdout);
}
int main() {
    init();
    assert(common(triples[7] | triples[11]));
    assert(!common(triples[7] | triples[11] | triples[13] | triples[14]));
    assert(maximumTree(triples[7], 3) && !maximumTree(triples[7], 7));
    makeTrees();
    for (auto t : shapes)
        go(t);
    printf(
        "prefixes 2, 3, 4, 5; completable for triples; for pairs and triples; not excluded:");
    for (int i = 2; i <= 8; i++)
        printf(" %llu", nr[i]);
    puts("");
    if (nr[8] != 0)
        return 1;
    puts("PASS: no six trees of maximum degree at most five cover all pairs, triples and "
         "four-sets on nine vertices.");
}
