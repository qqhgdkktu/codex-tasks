// Independent cross-check for the bounded degree case on nine vertices.
// Compile with clang++ -std=c++20 -O3 independent.cpp -o independent.
#include <algorithm>
#include <array>
#include <bit>
#include <cassert>
#include <cstdio>
#include <fstream>
#include <map>
#include <set>
#include <string>
#include <unordered_set>
#include <vector>
#ifdef NDEBUG
#error Enable assertions to run this cross-check.
#endif
using namespace std;
using P = array<int, 9>;
using E = unsigned long long;
using Rows = __uint128_t;
E edge[9][9], tr[84];
int a[36], b[36];
constexpr Rows all = (Rows(1) << 84) - 1;
int sizeOf(Rows r) { return popcount(E(r)) + popcount(E(r >> 64)); }
int low(Rows r) { return E(r) ? countr_zero(E(r)) : 64 + countr_zero(E(r >> 64)); }
struct Candidate {
    Rows rows;
    E e;
};
vector<Candidate> bank[17];
void init() {
    int k = 0;
    for (int j = 1; j < 9; j++)
        for (int i = 0; i < j; i++) {
            a[k] = i;
            b[k] = j;
            edge[i][j] = edge[j][i] = 1ULL << k++;
        }
    k = 0;
    for (int i = 0; i < 9; i++)
        for (int j = i + 1; j < 9; j++)
            for (int l = j + 1; l < 9; l++)
                tr[k++] = edge[i][j] | edge[i][l] | edge[j][l];
    assert(k == 84);
}
Rows triples(E graph) {
    Rows result = 0;
    for (int i = 0; i < 84; i++)
        if (popcount(graph & tr[i]) == 2)
            result |= Rows(1) << i;
    return result;
}
E perm(E graph, const P &p) {
    E out = 0;
    while (graph) {
        int i = countr_zero(graph);
        out |= edge[p[a[i]]][p[b[i]]];
        graph &= graph - 1;
    }
    return out;
}
// Rooted tree encoding: a sorted list of child encodings in parentheses.
// Minimizing over all roots removes the choice of the root.
string rooted(int x, int parent, E graph) {
    vector<string> parts;
    for (int y = 0; y < 9; y++)
        if (y != parent && (edge[x][y] & graph))
            parts.push_back(rooted(y, x, graph));
    sort(parts.begin(), parts.end());
    string s = "(";
    for (const auto &part : parts)
        s += part;
    return s + ")";
}
string shape(E graph, int n) {
    string best = "x";
    for (int i = 0; i < n; i++)
        best = min(best, rooted(i, -1, graph));
    return best;
}
// Only these representatives and the edge numbering are taken from the
// primary search. Check that they hit each high-score orbit exactly once.
const E anchors[] = {270566549, 270566565, 270570641, 270566693};
void generate() {
    map<string, E> universe = {{"()", 0}};
    for (int n = 2; n <= 9; n++) {
        map<string, E> larger;
        for (auto &kv : universe)
            for (int v = 0; v < n - 1; v++) {
                E next = kv.second | edge[v][n - 1];
                larger[shape(next, n)] = next;
            }
        universe.swap(larger);
    }
    size_t total = 0;
    set<E> unused(begin(anchors), end(anchors));
    assert(universe.size() == 47);
    printf("Tree shapes: %zu\n", universe.size());
    for (auto &kv : universe) {
        E rep = kv.second;
        P p = {0, 1, 2, 3, 4, 5, 6, 7, 8};
        unordered_set<E> orbit;
        do {
            orbit.insert(perm(rep, p));
        } while (next_permutation(p.begin(), p.end()));
        total += orbit.size();
        int md = 0;
        for (int i = 0; i < 9; i++) {
            int d = 0;
            for (int j = 0; j < 9; j++)
                d += bool(rep & edge[i][j]);
            md = max(md, d);
        }
        if (md > 5)
            continue;
        int score = sizeOf(triples(rep));
        if (score < 10)
            continue;
        if (score >= 14) {
            int matches = 0;
            for (E e : anchors)
                if (orbit.contains(e)) {
                    matches++;
                    size_t removed = unused.erase(e);
                    assert(removed == 1);
                }
            assert(matches == 1);
        }
        assert(score <= 16);
        for (E e : orbit)
            bank[score].push_back({triples(e), e});
    }
    assert(unused.empty());
    printf("Distinct labelled trees: %zu\n", total);
    assert(total == 4782969);
    for (int i = 10; i <= 16; i++)
        printf("score %d: %zu\n", i, bank[i].size());
    fflush(stdout);
}
// Kruskal with integer weights. Components are represented by vertex masks.
// Any nonempty subset of size s can contribute at most s-1 to the weight.
bool feasible(Rows r, E pairs, E extra = 0) {
    unsigned char weight[36] = {};
    int target = 2 * sizeOf(r) + popcount(pairs) + (extra ? 3 : 0);
    for (; r; r &= r - 1)
        for (E u = tr[low(r)]; u; u &= u - 1)
            ++weight[countr_zero(u)];
    for (; pairs; pairs &= pairs - 1)
        ++weight[countr_zero(pairs)];
    for (; extra; extra &= extra - 1)
        ++weight[countr_zero(extra)];
    // At most seven triples, one pair and one four-set contain an edge.
    E bucket[10] = {};
    for (int i = 0; i < 36; i++)
        bucket[weight[i]] |= 1ULL << i;
    unsigned comp[] = {1, 2, 4, 8, 16, 32, 64, 128, 256};
    for (int w = 9; w > 0; w--)
        for (E edges = bucket[w]; edges; edges &= edges - 1) {
            int i = countr_zero(edges);
            if (comp[a[i]] == comp[b[i]])
                continue;
            target -= w;
            unsigned merged = comp[a[i]] | comp[b[i]];
            for (unsigned v = merged; v; v &= v - 1)
                comp[countr_zero(v)] = merged;
        }
    return target == 0;
}
using Prefix = array<E, 5>;
set<Prefix> terminals;
long long n2 = 0, n3 = 0, n4 = 0, n5 = 0, trip = 0, pairtrip = 0, remaining = 0;
void terminal(Rows r, E f, E g, E h, E i, E j) {
    if (!feasible(r, 0))
        return;
    ++trip;
    E missing = ((1ULL << 36) - 1) & ~(f | g | h | i | j);
    if (!feasible(r, missing))
        return;
    ++pairtrip;
    terminals.insert({f, g, h, i, j});
    printf("terminal %llu %llu %llu %llu %llu\n", f, g, h, i, j);
    // Test one extra uncovered four-set at a time. A single failure is
    // sufficient to rule out the prefix. No fork certificates are used.
    for (int s = 0; s < 512; s++)
        if (popcount(unsigned(s)) == 4) {
            E sub = 0;
            for (int z = 0; z < 36; z++)
                if ((s >> a[z] & 1) && (s >> b[z] & 1))
                    sub |= 1ULL << z;
            bool required = true;
            for (E t : {f, g, h, i, j})
                if (popcount(t & sub) == 3)
                    required = false;
            if (required && !feasible(r, missing, sub))
                return;
        }
    ++remaining;
}
struct Step {
    Rows hit;
    E e;
    int gain;
};
inline bool canFollow(const Step &x, const Step &y) {
    return x.gain < y.gain || (x.gain == y.gain && x.e > y.e);
}
void search(E f) {
    vector<P> group;
    P p = {0, 1, 2, 3, 4, 5, 6, 7, 8};
    do {
        if (perm(f, p) == f)
            group.push_back(p);
    } while (next_permutation(p.begin(), p.end()));
    Rows missing1 = all ^ triples(f);
    int top = 84 - sizeOf(missing1);
    vector<Step> seconds;
    for (int score = 14; score <= top; score++)
        for (auto t : bank[score]) {
            Rows hit = t.rows & missing1;
            if (5 * sizeOf(hit) < sizeOf(missing1))
                continue;
            if (any_of(group.begin(), group.end(),
                       [&](const P &q) { return perm(t.e, q) < t.e; }))
                continue;
            seconds.push_back({hit, t.e, sizeOf(hit)});
        }
    printf("anchor %llu, stabilizer %zu, second choices %zu\n", f, group.size(),
           seconds.size());
    fflush(stdout);
    vector<Step> thirds, fourths, fifths;
    for (auto y : seconds) {
        n2++;
        Rows missing2 = missing1 ^ y.hit;
        int r2 = sizeOf(missing2);
        thirds.clear();
        // Keep every tree that can be used up to and including fifth position.
        // The next two gains cannot exceed y.gain, and the final two
        // cannot exceed the fifth tree's gain against the current prefix.
        for (int score = top; 2 * score + 2 * y.gain >= r2; --score) {
            assert(score >= 10);
            for (const auto &t : bank[score]) {
                Rows hit = missing2 & t.rows;
                int gain = sizeOf(hit);
                if (2 * gain + 2 * y.gain >= r2 && sizeOf(t.rows & missing1) <= y.gain)
                    thirds.push_back({hit, t.e, gain});
            }
        }
        for (const auto &z : thirds) {
            if (4 * z.gain < r2)
                continue;
            ++n3;
            fourths.clear();
            fifths.clear();
            int r3 = r2 - z.gain;
            for (const auto &t : thirds) {
                if (!canFollow(t, z))
                    continue;
                Rows hit = t.hit & ~z.hit;
                int gain = sizeOf(hit);
                if (2 * gain + z.gain < r3)
                    continue;
                fifths.push_back({hit, t.e, gain});
                if (3 * gain >= r3)
                    fourths.push_back({hit, t.e, gain});
            }
            n4 += fourths.size();
            for (auto w : fourths) {
                int r4 = r3 - w.gain;
                for (auto v : fifths) {
                    if (!canFollow(v, w) || 2 * sizeOf(v.hit & ~w.hit) < r4)
                        continue;
                    ++n5;
                    terminal(missing2 & ~(z.hit | w.hit | v.hit), f, y.e, z.e, w.e, v.e);
                }
            }
        }
    }
    printf("cumulative %lld %lld %lld %lld %lld %lld %lld\n", n2, n3, n4, n5, trip, pairtrip,
           remaining);
    fflush(stdout);
}
// Optional comparison. The four final fields are checked by terminal.py.
// The search does not read the file until its own enumeration has finished.
void compare(const char *path) {
    ifstream in(path);
    assert(in);
    set<Prefix> reference;
    string tag;
    while (in >> tag) {
        assert(tag == "certificate");
        Prefix trees;
        for (auto &tree : trees)
            in >> tree;
        int row, v, x, y;
        in >> row >> v >> x >> y;
        assert(in);
        auto inserted = reference.insert(trees);
        assert(inserted.second);
    }
    assert(in.eof() && reference == terminals);
    puts("Terminal prefixes agree with the supplied file.");
}
int main(int argc, char **argv) {
    if (argc > 2) {
        fprintf(stderr, "Usage: %s [terminal.txt]\n", argv[0]);
        return 2;
    }
    init();
    generate();
    for (E f : anchors)
        search(f);
    assert(!remaining);
    assert(n2 == 2468 && n3 == 2299018 && n4 == 62467198 && n5 == 15496670);
    assert(trip == 8 && pairtrip == 8 && terminals.size() == 8);
    if (argc == 2)
        compare(argv[1]);
    puts("PASS: no six trees of maximum degree at most five cover all pairs, triples and "
         "four-sets.");
}
