// Can five labelled spanning trees and a forest of two edges cover all
// nonempty induced subsets of eight vertices?  Single-threaded C++20.
// See README.md for the two exhaustive cases and their reductions.
#include <algorithm>
#include <array>
#include <bit>
#include <bitset>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <string_view>
#include <unordered_map>
#include <vector>

using namespace std;
using Edges = uint32_t;
using Mask = uint64_t;
using Rows = __uint128_t;  // 127 subsets containing vertex 7 and another vertex

void require(bool ok, const char* message) {
    if (!ok) throw runtime_error(message);
}

template <class F>
void each_bit(Edges mask, F use) {
    for (; mask; mask &= mask - 1) use(countr_zero(mask));
}

// A set of edges is encoded by a bit mask in lexicographic order.
// K7 and K8 have *different* edge positions, with explicit conversions.
struct Graph {
    int n, pairs = 0, triples = 0;
    int a[28]{}, b[28]{}, number[8][8]{};
    Edges inside[256]{}, triple_edges[56]{};

    explicit Graph(int n) : n(n) {
        for (int i = 0; i < n; ++i) for (int j = i + 1; j < n; ++j) {
            number[i][j] = number[j][i] = pairs;
            a[pairs] = i;
            b[pairs++] = j;
        }
        for (int s = 1; s < (1 << n); ++s) {
            for (int e = 0; e < pairs; ++e)
                if ((s >> a[e] & 1) && (s >> b[e] & 1)) inside[s] |= 1u << e;
            if (popcount(unsigned(s)) == 3) triple_edges[triples++] = inside[s];
        }
    }

    Edges edge(int x, int y) const { return 1u << number[x][y]; }

    // Only called on forests and nonempty sets.
    bool connected(Edges e, int s) const {
        return popcount(e & inside[s]) + 1 == popcount(unsigned(s));
    }

    Mask covered_triples(Edges e) const {
        Mask result = 0;
        for (int i = 0; i < triples; ++i)
            if (popcount(e & triple_edges[i]) == 2) result |= Mask(1) << i;
        return result;
    }

    // Independent reachability check. Also used to enumerate the components
    // of a forest before reattaching vertex 7.
    unsigned component(Edges e, int x) const {
        unsigned seen = 1u << x, old = 0;
        while (old != seen) {
            old = seen;
            each_bit(e, [&](int i) {
                unsigned uv = (1u << a[i]) | (1u << b[i]);
                if (seen & uv) seen |= uv;
            });
        }
        return seen;
    }

    bool forest(Edges e) const {
        Edges used = 0;
        while (e) {
            int i = countr_zero(e);
            if (component(used, a[i]) >> b[i] & 1) return false;
            used |= 1u << i;
            e &= e - 1;
        }
        return true;
    }

    Edges translate(Edges e, const Graph& target) const {
        Edges out = 0;
        each_bit(e, [&](int i) { out |= target.edge(a[i], b[i]); });
        return out;
    }
};
const Graph g7(7), g8(8);

bool verify(const array<Edges, 6>& family, int extra_budget) {
    for (int i = 0; i < 6; ++i) {
        if (!g8.forest(family[i])) return false;
        int k = popcount(family[i]);
        if (i < 5 ? k != 7 : k > extra_budget) return false;
    }
    for (unsigned s = 1; s < 256; ++s) {
        bool ok = false;
        for (Edges t : family)
            if (g8.component(t & g8.inside[s], countr_zero(s)) == s) ok = true;
        if (!ok) return false;
    }
    return true;
}

void controls() {
    // At budget three a cover exists: complementary paths on vertices
    // 0,1,2,3 and a star centred at each of the four other vertices.
    array<Edges, 6> f{};
    for (int i = 4; i < 8; ++i) {
        for (int j = 0; j < 8; ++j)
            if (j != i) f[i-4] |= g8.edge(i, j);
        f[4] |= g8.edge(0, i);
    }
    f[4] |= g8.edge(0, 1) | g8.edge(1, 2) | g8.edge(2, 3);
    f[5] = g8.edge(0, 2) | g8.edge(0, 3) | g8.edge(1, 3);
    require(verify(f, 3), "control cover with three edges rejected");
    f[5] ^= g8.edge(0, 2);
    require(!verify(f, 2), "control missing edge 02 accepted");
    cout << "Controls passed (three edges suffice, deleting 02 loses a pair).\n";
}

// Case I. Five trees of maximum degree at most four. The extra forest
// accounts for at most one triple, so the five trees must cover at least 55.
void small_degree() {
    array<vector<Mask>, 57> by_count;
    for (int word = 0; word < (1 << 18); ++word) { // 8^6 Pruefer words
        int code[6], degree[8];
        fill_n(degree, 8, 1);
        for (int i = 0; i < 6; ++i) {
            code[i] = (word >> (3*i)) & 7;
            ++degree[code[i]];
        }
        if (*max_element(degree, degree + 8) > 4) continue;
        Edges tree = 0;
        for (int x : code) {
            int leaf = find(degree, degree + 8, 1) - degree;
            tree |= g8.edge(leaf, x);
            --degree[leaf];
            --degree[x];
        }
        int a = find(degree, degree + 8, 1) - degree;
        int b = find(degree + a + 1, degree + 8, 1) - degree;
        tree |= g8.edge(a, b);
        Mask t = g8.covered_triples(tree);
        by_count[popcount(t)].push_back(t);
    }
    const auto& doubles = by_count[12];
    require(doubles.size() == 560 && by_count[11].empty(), "double-star counts");
    for (int i = 13; i <= 56; ++i) require(by_count[i].empty(), "triple bound");
    // At least three trees must be double-stars. All double-stars are
    // isomorphic, so relabel to include the first. Repetitions cannot reach 55.
    uint64_t three = 0, four = 0;
    for (size_t i = 1; i < doubles.size(); ++i)
    for (size_t j = i + 1; j < doubles.size(); ++j) {
        Mask t = doubles[0] | doubles[i] | doubles[j];
        if (popcount(t) + 24 < 55) continue;
        ++three;
        // List the final two trees in nonincreasing order of triple count.
        for (int x : {12, 10}) {
            if (popcount(t) + 2*x < 55) continue;
            for (size_t k = (x == 12 ? j + 1 : 0); k < by_count[x].size(); ++k) {
                Mask u = t | by_count[x][k];
                if (popcount(u) + x < 55) continue;
                ++four;
                for (int y = x; y >= 55 - popcount(u); --y)
                for (size_t l = (x == y ? k + 1 : 0); l < by_count[y].size(); ++l)
                    require(popcount(u | by_count[y][l]) < 55,
                            "triple obstruction failed, no conclusion");
            }
        }
    }
    cout << "Degree <= 4: " << three << " triples of double-stars, " << four
         << " four-tree prefixes, no five trees cover 55 triples.\n";
}

// Case II. Delete a vertex of degree at least five, relabelled 7.
// The remaining four ordinary forests will be lifted back to trees.
// Their possible lifts are indexed by the rows they can cover.
constexpr Rows all_rows = (Rows(1) << 127) - 1;
array<int, 127> row_order;

Rows covered_rows(Edges e) {
    Rows result = 0;
    for (int k = 0; k < 127; ++k)
        if (g8.connected(e, 128 | row_order[k])) result |= Rows(1) << k;
    return result;
}

struct Option {
    Edges tree;
    Rows rows;
};
struct Lifts {
    vector<Option> choices;
    uint16_t at[127]{};
    explicit Lifts(Edges e) {
        // Exactly one edge from vertex 7 to each component is necessary
        // and sufficient to produce a tree with deletion equal to e.
        vector<unsigned> parts;
        unsigned rest = 127;
        while (rest) {
            unsigned part = g7.component(e, countr_zero(rest));
            parts.push_back(part);
            rest &= ~part;
        }
        require(parts.size() + popcount(e) == 7, "input to lift is cyclic");
        auto build = [&](auto& self, size_t i, Edges t) -> void {
            if (i < parts.size()) {
                each_bit(parts[i], [&](int x) { self(self, i+1, t | g8.edge(x, 7)); });
                return;
            }
            size_t j = choices.size();
            require(j < 16 && popcount(t) == 7, "invalid lift");
            Rows r = covered_rows(t);
            choices.push_back({t, r});
            for (int k = 0; k < 127; ++k)
                if ((r >> k) & 1) at[k] |= uint16_t(1u << j);
        };
        build(build, 0, g7.translate(e, g8));
    }
};

// The high-degree tree leaves at most two edges on K7. The extra forest
// can be padded to exactly two edges on K8. Index it by all subcollections
// of the pairs and triples it covers on K7.
struct Residual {
    Edges e;
    Mask triples;
    Lifts lifts;
};
struct Fixed {
    Edges high, extra;
    Rows rows;
};
vector<Residual> residuals;
unordered_map<Mask, vector<Edges>> extra_index;
unordered_map<Mask, vector<Fixed>> memo;

Mask key(Edges pairs, Mask triples) { return Mask(pairs) | (triples << 21); }

void index_fixed() {
    int k = 0;
    for (int size = 1; size <= 7; ++size)
        for (unsigned s = 1; s < 128; ++s)
            if (popcount(s) == size) row_order[k++] = s;

    for (Edges e = 0; e < (1u << 21); ++e)
        if (popcount(e) <= 2) residuals.push_back({e, g7.covered_triples(e), Lifts(e)});
    require(residuals.size() == 232, "residual forest count");
    for (int a = 0; a < 28; ++a) for (int b = a + 1; b < 28; ++b) {
        Edges w = (1u << a) | (1u << b);
        Edges e = g8.translate(w & g8.inside[127], g7);
        Mask t = g7.covered_triples(e);
        for (Edges sub = e;; sub = (sub - 1) & e) {
            extra_index[key(sub, 0)].push_back(w);
            if (t) extra_index[key(sub, t)].push_back(w);
            if (!sub) break;
        }
    }
}

const vector<Fixed>& fixed_options(Edges pairs, Mask triples) {
    auto [it, fresh] = memo.try_emplace(key(pairs, triples));
    auto& out = it->second;
    if (!fresh) return out;
    for (const auto& h : residuals) {
        auto ex = extra_index.find(key(pairs & ~h.e, triples & ~h.triples));
        if (ex == extra_index.end()) continue;
        for (const auto& opt : h.lifts.choices) {
            size_t start = out.size();
            for (Edges w : ex->second) {
                Rows r = opt.rows | covered_rows(w);
                // The required K7 rows are already satisfied. For this fixed
                // high-degree tree retain only maximal K8 row sets.
                bool keep = true;
                for (size_t p = start; p < out.size();) {
                    Rows both = out[p].rows & r;
                    if (both == r) { keep = false; break; }
                    if (both == out[p].rows) {
                        out[p] = out.back();
                        out.pop_back();
                    } else ++p;
                }
                if (keep) out.push_back({opt.tree, w, r});
            }
        }
    }
    return out;
}

array<Edges, 6> solution;
template <int left>
bool complete(Rows missing, unsigned active, const Lifts* const choices[]) {
    if (!missing) {
        each_bit(active, [&](int i) { solution[i] = choices[i]->choices[0].tree; });
        return true;
    }
    if constexpr (left > 0) {
        int row = Mask(missing) ? countr_zero(Mask(missing))
                                : 64 + countr_zero(Mask(missing >> 64));
        // Every completion must cover this row in one of the unused trees.
        for (unsigned m = active; m; m &= m-1) {
            int i = countr_zero(m);
            const auto& lifts = *choices[i];
            for (unsigned use = lifts.at[row]; use; use &= use-1) {
                const auto& opt = lifts.choices[countr_zero(use)];
                if (complete<left-1>(missing & ~opt.rows, active ^ (1u << i), choices)) {
                    solution[i] = opt.tree;
                    return true;
                }
            }
        }
    }
    return false;
}

// On K7 there are exactly 64 subsets of size at least four.
// A forest in position i must cover {i,4,5,6} and every connected
// induced set of size >= 4 in that forest must contain i.
constexpr int per_position = 1559;
constexpr int group_order = 4 * 3 * 2 * 3 * 2;
struct Permutation {
    array<int, 7> map, inverse;
};
vector<Permutation> group;

struct Forest {
    Edges edges;
    Mask triples, large;
    Lifts lifts;
    // Rank first by edge count, then by edge mask. The permutations
    // preserve the two vertex classes {0,1,2,3} and {4,5,6}.
    Edges rank, minimum;
    array<Edges, group_order> image{};
    Forest(Edges e, Mask big, int center)
        : edges(e), triples(g7.covered_triples(e)), large(big), lifts(e),
          rank((Edges(popcount(e)) << 21) | e), minimum(~0u) {
        for (size_t j = 0; j < group.size(); ++j) {
            const auto& p = group[j].map;
            Edges permuted = 0;
            each_bit(e, [&](int z) { permuted |= g7.edge(p[g7.a[z]], p[g7.b[z]]); });
            image[j] = (rank & ~g7.inside[127]) | permuted;
            if (p[center] == 0) minimum = min(minimum, image[j]);
        }
    }
};
array<vector<Forest>, 4> catalogue;
using Filter = bitset<per_position>;
Filter compatible[4][4][per_position];
Mask needs[16]{};

void prepare_forests() {
    array<int, 7> p = {0,1,2,3,4,5,6};
    do {
        do {
            array<int, 7> inverse{};
            for (int i = 0; i < 7; ++i) inverse[p[i]] = i;
            group.push_back({p, inverse});
        } while (next_permutation(p.begin()+4, p.end()));
    } while (next_permutation(p.begin(), p.begin()+4));
    require(group.size() == group_order, "permutation group size");

    int set[64], count = 0;
    for (unsigned s = 1; s < 128; ++s) if (popcount(s) >= 4) {
        needs[s & 15] |= Mask(1) << count;
        set[count++] = s;
    }
    require(count == 64, "large subset count");
    for (Edges e = 0; e < (1u << 21); ++e) {
        if (popcount(e) < 3 || popcount(e) > 6 || !g7.forest(e)) continue;
        Mask covered = 0;
        int common = 15;
        for (int r = 0; r < 64; ++r) if (g7.connected(e, set[r])) {
            covered |= Mask(1) << r;
            common &= set[r];
        }
        for (int i = 0; i < 4; ++i)
            if ((common >> i & 1) && g7.connected(e, 112 | (1 << i)))
                catalogue[i].emplace_back(e, covered, i);
    }
    for (const auto& f : catalogue)
        require(f.size() == per_position, "unexpected size of forest catalogue");

    // A large set whose only centroids are i and j must be covered by
    // one of these two forests. Precompute this necessary pairwise test.
    for (int i = 0; i < 4; ++i) for (int j = i+1; j < 4; ++j) {
        Mask must = needs[(1<<i) | (1<<j)];
        for (int a = 0; a < per_position; ++a) {
            Mask missing = must & ~catalogue[i][a].large;
            for (int b = 0; b < per_position; ++b)
                if (!(missing & ~catalogue[j][b].large)) compatible[i][j][a].set(b);
        }
    }
}

// Keep the lexicographically least ordered quadruple in each orbit.
// A permutation also moves the position of each forest with its centroid.
bool canonical(const Forest* const f[]) {
    for (int g = 0; g < group_order; ++g) {
        for (int i = 0; i < 4; ++i) {
            Edges image = f[group[g].inverse[i]]->image[g];
            if (image < f[i]->rank) return false;
            if (image > f[i]->rank) break;
        }
    }
    return true;
}

uint64_t quadruples = 0, searched = 0, fixed_pairs = 0;
void lift_four(const Forest& a, const Forest& b, const Forest& c, const Forest& d,
               bool symmetry) {
    constexpr Mask all_triples = (Mask(1) << 35) - 1;
    Edges missing = g7.inside[127] & ~(a.edges | b.edges | c.edges | d.edges);
    Mask triples = all_triples & ~(a.triples | b.triples | c.triples | d.triples);
    // Each of the two residual forests can supply at most two edges and
    // at most one triple. Supplying a triple uses both edges inside it.
    if (popcount(missing) > 4 || popcount(triples) > 2) return;
    Edges outside = missing;
    for (Mask t = triples; t; t &= t-1) outside &= ~g7.triple_edges[countr_zero(t)];
    if (popcount(outside) > 4 - 2*popcount(triples)) return;
    ++quadruples;
    const Forest* f[4] = {&a, &b, &c, &d};
    if (symmetry && !canonical(f)) return;
    ++searched;
    const Lifts* choices[4] = {&a.lifts, &b.lifts, &c.lifts, &d.lifts};
    const auto& fixed = fixed_options(missing, triples);
    fixed_pairs += fixed.size();
    for (const auto& q : fixed) if (complete<4>(all_rows & ~q.rows, 15, choices)) {
        solution[4] = q.high;
        solution[5] = q.extra;
        require(verify(solution, 2), "invalid witness, no conclusion");
        cout << "Cover found. Five trees and the extra forest follow.\n";
        for (Edges tree : solution) {
            each_bit(tree, [&](int e) { cout << g8.a[e] << '-' << g8.b[e] << ' '; });
            cout << '\n';
        }
        exit(1);
    }
}

void large_degree(bool symmetry) {
    index_fixed();
    prepare_forests();
    for (int i = 0; i < per_position; ++i) {
        const auto& a = catalogue[0][i];
        // Always choose a sparsest forest first and relabel it minimally
        // among the permutations fixing its centroid at 0.
        if (a.rank != a.minimum) continue;
        for (int j = 0; j < per_position; ++j) {
            const auto& b = catalogue[1][j];
            if (!compatible[0][1][i][j] || popcount(a.edges) > popcount(b.edges)) continue;
            Filter cs = compatible[0][2][i] & compatible[1][2][j];
            Filter ds = compatible[0][3][i] & compatible[1][3][j];
            if (cs.none() || ds.none()) continue;
            for (int k = 0; k < per_position; ++k) if (cs[k]) {
                const auto& c = catalogue[2][k];
                if (popcount(a.edges) > popcount(c.edges)) continue;
                Mask lacking = ~(a.large | b.large | c.large);
                if (lacking & needs[7]) continue; // no centroid 3 in these sets
                Filter last = ds & compatible[2][3][k];
                if (last.none()) continue;
                for (int l = 0; l < per_position; ++l) if (last[l]) {
                    const auto& d = catalogue[3][l];
                    if (popcount(a.edges) > popcount(d.edges)) continue;
                    if (!(lacking & ~d.large)) lift_four(a, b, c, d, symmetry);
                }
            }
        }
    }
    cout << "Degree >= 5: " << per_position << " forests per centroid, "
         << quadruples << " candidate quadruples, " << searched
         << " searched, " << fixed_pairs << " fixed pairs tried.\n";
    require(quadruples == 2535754 && searched > 0 && fixed_pairs > 0, "search count");
}

int main(int argc, char** argv) {
    if (argc > 2 || (argc == 2 && string_view(argv[1]) != "--expanded")) {
        cerr << "Usage: cover8 [--expanded]\n";
        return 2;
    }
    controls();
    small_degree();
    large_degree(argc == 1);
    cout << "NO COVER: five spanning trees plus a forest of at most two edges on K8.\n";
}
