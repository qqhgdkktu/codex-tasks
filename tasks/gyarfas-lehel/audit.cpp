// Exhaust the oriented profiles in CATERPILLARS.md, with interior zeros allowed.
// Build the tree backwards and colour its complement directly, without zigzags.
#include <array>
#include <cstdio>
#include <cstdlib>

constexpr int max_order = 22;
using Row = std::array<int, max_order>;

struct Stats {
    long long accepted = 0, outside = 0, positive = 0, edges = 0;
};

void require(bool ok, int n, int mask, const char* message) {
    if (!ok) {
        std::fprintf(stderr, "n=%d mask=%d: %s\n", n, mask, message);
        std::exit(EXIT_FAILURE);
    }
}

void inspect(int n, int mask, Stats& stats) {
    auto check = [=](bool ok, const char* message) { require(ok, n, mask, message); };

    // Every nonempty cut mask gives a composition of n-2 into at least two
    // parts. Part 0 counts root leaves. Subsequent parts count children.
    Row parts{}, gap{}, spine{}, parent{}, degree{};
    int last = 0;
    parts[0] = 1;
    for (int k = 0; k < n - 3; ++k) {
        if (mask & (1 << k)) ++last;
        ++parts[last];
    }
    bool positive = true;
    int spare = parts[0];
    for (int i = 1; i <= last; ++i) {
        if (i < last && parts[i] == 1) positive = false;
        if (parts[i] % 2 == 0 && (i == 1 || parts[i - 1] == 1)) {
            --spare;
            gap[i] = 1;
        }
    }
    if (spare < 0) {
        check(!positive, "positive profile skipped");
        ++stats.outside;
        return;
    }
    ++stats.accepted;
    stats.positive += positive;

    // Recover each parent's label from the high end of its child block.
    int first = spare + 1;
    for (int i = last; i >= 1; --i) {
        int high = first + parts[i] - 1;
        spine[i] = high + 2 - (parts[i] & 1);
        check(spine[i] < n, "parent label out of range");
        for (int x = first; x <= high; ++x) parent[x] = spine[i];
        first = high + 1 + gap[i];
    }
    check(first == n - 1 && spine[1] == n - 1, "wrong initial block");
    for (int x = 1; x < n; ++x) {
        check(parent[x] == 0 || x < parent[x], "non-increasing parent");
        ++degree[x];
        ++degree[parent[x]];
    }
    check(degree[0] == parts[0] + 1, "wrong root degree");
    for (int i = 1; i <= last; ++i) {
        check(parent[spine[i]] == spine[i - 1], "wrong spine");
        check(degree[spine[i]] == parts[i] + 1, "wrong child count");
    }

    // A non-tree edge 0--y takes the colour of the transferred edge y--parent[y].
    // Each colour must induce a forest of maximum degree two with just two ends.
    std::array<Row, max_order> deg{}, dsu{};
    Row size{}, histogram{};
    for (int p = 2; p < n; ++p) {
        for (int x = 0; x < n; ++x) dsu[p][x] = x;
    }
    auto root = [&](int p, int x) {
        while (dsu[p][x] != x) x = dsu[p][x];
        return x;
    };
    int tree_edges = 0;
    for (int y = 1; y < n; ++y) {
        for (int x = 0; x < y; ++x) {
            if ((x == 0 && parent[y] == 0) || (x > 0 && parent[x] == y)) {
                ++tree_edges;
                continue;
            }
            int p = ((x == 0 ? parent[y] : x) + y + 1) / 2;
            check(p >= 2 && p < n, "invalid colour");
            ++deg[p][x];
            ++deg[p][y];
            check(deg[p][x] <= 2 && deg[p][y] <= 2, "branching path");
            int rx = root(p, x), ry = root(p, y);
            check(rx != ry, "cycle");
            dsu[p][rx] = ry;
            ++size[p];
        }
    }
    check(tree_edges == n - 1, "wrong number of tree edges");
    for (int p = 2; p < n; ++p) {
        int ends = 0;
        for (int x = 0; x < n; ++x) ends += deg[p][x] == 1;
        check(ends == 2, "wrong endpoint count");
        check(size[p] >= 1 && size[p] <= n - 2, "wrong path length");
        ++histogram[size[p]];
        check(histogram[size[p]] == 1, "repeated path length");
    }
    stats.edges += n * (n - 1) / 2;
}

int main() {
    Stats stats;
    for (int n = 4; n <= max_order; ++n) {
        for (int mask = 1; mask < (1 << (n - 3)); ++mask) inspect(n, mask, stats);
        std::printf("n<=%d: accepted %lld, all-positive %lld, outside %lld, edges %lld\n",
                    n, stats.accepted, stats.positive, stats.outside, stats.edges);
    }
    require(stats.accepted == 682301 && stats.positive == 28635 &&
            stats.outside == 366254 && stats.edges == 143012340,
            max_order, 0, "unexpected profile totals");
}
