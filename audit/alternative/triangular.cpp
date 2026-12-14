// Build with c++ -std=c++17 -O3 triangular.cpp -o triangular
// All output is verified by signed integer arithmetic, with double arithmetic
// only to find the candidate triangular factors.
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <stdexcept>
#include <utility>
using namespace std;
using Z = int64_t;
using Wide = __int128;
constexpr int N = 63, M = N * (N + 1) / 2;
constexpr Z Lbound = Z(1) << 44;
constexpr int B = 48, C = 39, SHIFT = 20, RES = 33, MAXDEPTH = 30;
constexpr Z one = Z(1) << B;
constexpr Z shift = Z(1) << (B - SHIFT);
constexpr Z radius = Z(1) << (2 * C - RES);
struct I {
    Z a, b;
};
static_assert(sizeof(I) == 16, "Two signed 64-bit components required");
struct D {
    double a, b;
};
struct Mat {
    I v[M];
    bool good;
};
struct Point {
    Z x[4];
};
struct Tet {
    Point x[4];
    Mat *m[4][4];
};
Mat initial[10], added[MAXDEPTH + 1][5];
long long tested, passed, leaves, mass;
int depth;
Z largest;
#define ensure(t)                                                                            \
    do {                                                                                     \
        if (!(t)) {                                                                          \
            throw runtime_error(#t);                                                         \
        }                                                                                    \
    } while (0)
// Entries 1,...,63 in row-major order omit W_00. Of these, the seven
// multiples of 9 are diagonal. The squared Frobenius norm after removal
// of the scalar is the form with matrix Pi=I-vv*/8, where v is their
// indicator. Its least eigenvalue is 1/8.
Z adjust(int i, int j) {
    return (i == j ? shift : 0) - (((i + 1) % 9 == 0 && (j + 1) % 9 == 0) ? shift / 8 : 0);
}
bool pass(const Mat &m) {
    // Find a Cholesky decomposition for the fixed point matrix minus shift.
    D L[N][N];
    I U[N][N];
    int h = 0;
    for (int i = 0; i < N; i++) {
        for (int j = 0; j <= i; j++, h++) {
            double a = double(m.v[h].a - adjust(i, j)) / one;
            double b = double(m.v[h].b) / one;
            for (int k = 0; k < j; k++) {
                a -= L[i][k].a * L[j][k].a + L[i][k].b * L[j][k].b;
                b -= L[i][k].b * L[j][k].a - L[i][k].a * L[j][k].b;
            }
            if (i == j) {
                if (!(a > 0))
                    return false;
                ensure(m.v[h].b == 0);
                L[i][j] = {sqrt(a), 0};
            } else {
                L[i][j] = {a / L[j][j].a, b / L[j][j].a};
            }
            if (!(abs(L[i][j].a) < 16.0 && abs(L[i][j].b) < 16.0))
                return false;
            U[i][j] = {llround(L[i][j].a * (Z(1) << C)), llround(L[i][j].b * (Z(1) << C))};
            ensure(abs(U[i][j].a) <= Lbound && abs(U[i][j].b) <= Lbound);
        }
    }
    // Certify residual in every component. Absolute products <= 2^88;
    // all partial sums and differences are < 2^97.
    h = 0;
    for (int i = 0; i < N; i++)
        for (int j = 0; j <= i; j++, h++) {
            Wide a = Wide(m.v[h].a - adjust(i, j)) * (Wide(1) << (2 * C - B));
            Wide b = Wide(m.v[h].b) * (Wide(1) << (2 * C - B));
            for (int k = 0; k <= j; k++) {
                a -= Wide(U[i][k].a) * U[j][k].a + Wide(U[i][k].b) * U[j][k].b;
                b -= Wide(U[i][k].b) * U[j][k].a - Wide(U[i][k].a) * U[j][k].b;
            }
            ensure(a > -radius && a < radius && b > -radius && b < radius);
            largest = max(largest, max(abs(Z(a)), abs(Z(b))));
        }
    return true;
}
void verify(Mat &x, bool corner) {
    tested++;
    x.good = pass(x);
    ensure(!corner || x.good);
    passed += x.good;
}
// Midpoint substitution for one argument of a polarization. Entering a
// child uses at most two such averages. Through depth 30 this adds at
// most 60 units of 2^-48 error to the initial rounding in each component.
void average(Mat &target, const Mat &x, const Mat &y) {
    for (int i = 0; i < M; i++)
        target.v[i] = {(x.v[i].a + y.v[i].a) / 2, (x.v[i].b + y.v[i].b) / 2};
}
void visit(Tet t, int level) {
    depth = max(depth, level);
    int l = -1, r = -1;
    Wide maximum = 0;
    for (int i = 0; i < 4; i++)
        for (int j = i + 1; j < 4; j++)
            if (!t.m[i][j]->good) {
                Wide z = 0;
                for (int k = 0; k < 4; k++) {
                    Z delta = t.x[i].x[k] - t.x[j].x[k];
                    z += Wide(delta) * delta;
                }
                ensure(z > 0);
                if (z > maximum) {
                    maximum = z;
                    l = i;
                    r = j;
                }
            }
    if (l < 0) {
        leaves++;
        mass += Z(1) << (MAXDEPTH - level);
        return;
    }
    ensure(level < MAXDEPTH);
    Point mid;
    for (int k = 0; k < 4; k++) {
        Z z = t.x[l].x[k] + t.x[r].x[k];
        ensure(z % 2 == 0);
        mid.x[k] = z / 2;
    }
    // Reuse the four unaltered vertices as arguments of the bilinear form.
    // h[4] is the new midpoint paired with itself. No children share
    // mutable working space at this level.
    Mat *h = added[level];
    for (int i = 0; i < 4; i++) {
        average(h[i], *t.m[l][i], *t.m[r][i]);
        verify(h[i], false);
    }
    average(h[4], h[l], h[r]);
    verify(h[4], true);
    for (const int swap : {l, r}) {
        Tet child = t;
        child.x[swap] = mid;
        for (int i = 0; i < 4; i++)
            child.m[i][swap] = child.m[swap][i] = &h[i];
        child.m[swap][swap] = &h[4];
        visit(child, level + 1);
    }
}
int main() try {
    long long tCount = 0, pCount = 0, sCount = 0;
    int maxDepth = 0;
    for (int index = 0; index < 180; index++) {
        Tet t = {{{6, 0, 0, 0}, {6, 6, 0, 0}, {6, 3, 3, 0}, {6, 2, 2, 2}}, {}};
        for (auto &x : t.x)
            for (auto &e : x.x)
                e *= Z(1) << MAXDEPTH;
        tested = passed = leaves = depth = mass = 0;
        int w = 0;
        for (int i = 0; i < 4; i++)
            for (int j = i; j < 4; j++, w++) {
                Mat &m = initial[w];
                ensure(fread(m.v, sizeof(I), M, stdin) == M);
                for (auto &e : m.v)
                    ensure(e.a >= -32 * one && e.a <= 32 * one && e.b >= -32 * one &&
                           e.b <= 32 * one);
                verify(m, i == j);
                t.m[i][j] = t.m[j][i] = &m;
            }
        visit(t, 0);
        ensure(tested == 10 + 5 * (leaves - 1));
        ensure(mass == Z(1) << MAXDEPTH);
        printf("%d %d %lld %lld %lld %d\n", index / 15 - 1, index % 15, tested, passed,
               leaves, depth);
        fflush(stdout);
        tCount += tested;
        pCount += passed;
        sCount += leaves;
        maxDepth = max(maxDepth, depth);
    }
    ensure(getchar() == EOF && !ferror(stdin));
    printf("Total checks %lld, accepted %lld, simplices %lld, max depth %d, largest residual "
           "%lld / 2^78\n",
           tCount, pCount, sCount, maxDepth, (long long)largest);
    ensure(fflush(stdout) == 0 && !ferror(stdout));
    return 0;
} catch (const exception &e) {
    fprintf(stderr, "Matrix-unit certificate failed: %s\n", e.what());
    return 1;
}
