// Exact dyadic intervals with three shared affine coordinates.
// The search can propose any tangent. Only the integer test can accept a leaf.
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <limits>
#include <vector>
namespace cpl {
using I = int64_t;
using Z = __int128;
constexpr I S = I(1) << 40;
constexpr I MAX = I(1) << 60;
struct Failure {
    int code;
};
static inline void check(bool b, int code = 2) {
    if (!b)
        throw Failure{code};
}
static inline I safe(Z v) {
    check(v > -MAX && v < MAX);
    return I(v);
}
static inline I ab(I x) { return x < 0 ? -x : x; }
static inline Z absz(Z x) { return x < 0 ? -x : x; }
static_assert((Z(-3) >> 1) == -2, "A signed shift must round down.");
static inline I floorS(Z x) { return safe(x >> 40); }
static inline I ceilS(Z x) { return safe(-((-x) >> 40)); }
static inline I ceilD(Z x, I y) {
    check(x >= 0 && y > 0);
    return safe((x + y - 1) / y);
}
struct A {
    I m = 0, d[3] = {}, e = 0;
    I rad() const { return safe(Z(e) + ab(d[0]) + ab(d[1]) + ab(d[2])); }
    I norm() const { return safe(Z(rad()) + ab(m)); }
    I lo() const { return m - rad(); }
    A &operator+=(const A &b) {
        m = safe(Z(m) + b.m);
        e = safe(Z(e) + b.e);
        for (int i = 0; i < 3; i++)
            d[i] = safe(Z(d[i]) + b.d[i]);
        return *this;
    }
    A operator-() const { return {-m, {-d[0], -d[1], -d[2]}, e}; }
};
static A times(const A &a, I v, I err = 0) {
    check(ab(v) < MAX && err >= 0 && err < MAX);
    A r;
    r.m = floorS(Z(a.m) * v);
    for (int i = 0; i < 3; i++)
        r.d[i] = floorS(Z(a.d[i]) * v);
    r.e = safe(4 + ceilS(Z(a.e) * ab(v) + Z(err) * a.norm()));
    return r;
}
static A over(const A &a, int v) {
    check(v > 0);
    A r;
    r.m = a.m / v;
    for (int i = 0; i < 3; i++)
        r.d[i] = a.d[i] / v;
    r.e = 5 + a.e / v;
    return r;
}
static A mul(const A &a, const A &b) {
    A r;
    r.m = floorS(Z(a.m) * b.m);
    for (int i = 0; i < 3; i++)
        r.d[i] = floorS(Z(a.m) * b.d[i] + Z(b.m) * a.d[i]);
    r.e = safe(4 + ceilS(Z(ab(a.m)) * b.e + Z(ab(b.m)) * a.e + Z(a.rad()) * b.rad()));
    return r;
}
static A relative(const A &x) {
    check(x.m > 0);
    A t;
    for (int i = 0; i < 3; i++)
        t.d[i] = safe(Z(x.d[i]) * S / x.m);
    t.e = safe(3 + ceilD(Z(x.e) * S, x.m));
    return t;
}
static bool ratio(const A &x, const A &y, A &out) {
    if (y.lo() < S / 8 || y.norm() > 8 * S)
        return false;
    A t = relative(y);
    I r = t.rad();
    if (r >= S)
        return false;
    // 1/(1+t) = 1-t+t^2/(1+t).
    A f = -t;
    f.m = S;
    f.e = safe(Z(f.e) + ceilD(Z(r) * r, S - r));
    if (f.e > 20 * S)
        return false;
    out = times(mul(x, f), safe(Z(S) * S / y.m), 1);
    return true;
}
static bool volume(const A &x, const A &y, A &out) {
    if (x.m <= 0 || y.m <= 0 || x.m > S || y.m > S)
        return false;
    if (2 * x.rad() > x.m || 2 * y.rad() > y.m)
        return false;
    const A u = relative(x), v = relative(y);
    I a = u.rad(), b = v.rad(), d = S - std::max(a, b);
    if (d < S / 3)
        return false;
    // The cube of the centre in fixed units is 59*x^2*y/200.
    Z cube = Z(x.m) * x.m * y.m;
    Z p = (cube / 200) * 59 + ((cube % 200) * 59) / 200;
    I m = S;
    while (m > 0) {
        I next = I((2 * Z(m) + p / (Z(m) * m)) / 3);
        if (next >= m)
            break;
        m = next;
    }
    check(Z(m) * m * m <= p && Z(m + 1) * (m + 1) * (m + 1) > p);
    A f = u;
    f += u;
    f += v;
    f = over(f, 3);
    f.m = S;
    // The remainder is at most (a+b)^2/(9*(1-max(a,b))^3).
    I r = ceilD(Z(a + b) * (a + b), d);
    r = ceilD(Z(r) * S, d);
    r = ceilD(Z(r) * S, 9 * d);
    f.e = safe(Z(f.e) + r);
    out = times(f, m, 1);
    return true;
}
struct Box {
    I m[3], r[3];
};
struct Proof {
    const I *nodes, *err, *tab, *cuts, *data;
    int n;
    const double *W;
    I target;
    I stats[9] = {};
    std::vector<int32_t> tree;
    const int32_t *buf = nullptr;
    int size = 0, pos = 0;
    bool replay = false;
    I maxnodes = 0;
    int32_t get() {
        check(pos < size, 5);
        return buf[pos++];
    }
    bool cut(const Box &box) const {
        for (int i = 0; i < 8; i++) {
            const I *v = cuts + 5 * i;
            Z m = 0, r = 160 * Z(S);
            for (int j = 0; j < 3; j++) {
                m += Z(v[j]) * box.m[j];
                r += Z(ab(v[j])) * box.r[j];
            }
            if (m + r < Z(v[3]) * S || m - r > Z(v[4]) * S)
                return true;
        }
        return false;
    }
    // f(q)=(1+exp(q))^(-1/2). The analytic Taylor remainder is below 3 units.
    I logistic(I q) const {
        if (q <= -32 * S)
            return S;
        if (q >= 64 * S)
            return 0;
        I j = (q + (S >> 5)) >> 36;
        I x = q - j * (S >> 4);
        const I *a = tab + (j + 512) * 7;
        I y = a[6];
        for (int i = 5; i >= 0; i--)
            y = a[i] + I((Z(y) * x) >> 40);
        return std::min(S, std::max(I(0), y));
    }
    A value(const Box &b, const I *v) const {
        Z z = 0;
        I d[3], r = 0;
        for (int j = 0; j < 3; j++) {
            z += Z(v[j + 1]) * b.m[j];
            d[j] = I((Z(v[j + 1]) * b.r[j]) >> 40);
            r += ab(d[j]);
        }
        I q = v[0] + I(z >> 40);
        // The true argument differs from q + sum(d_i delta_i) by at most 128 units.
        I m = logistic(q);
        I t = I((Z(m) * m) >> 40);
        I g = (I((Z(t) * m) >> 40) - m) / 2;
        A f;
        f.m = m;
        for (int j = 0; j < 3; j++)
            f.d[j] = I((Z(g) * d[j]) >> 40);
        I rr = ceilS(Z(r) * r);
        f.e = 256 + ceilS(Z(64) * r) + (rr + 19) / 20;
        // Far from the transition use the one-sided decay of the second derivative.
        if (r > S / 8 || q < -2 * S || q > 3 * S) {
            I l = logistic(q + r), u = logistic(q - r);
            I h = std::min(S - I((Z(l) * l) >> 40) + 64, u + 32);
            I e = 256 + ceilS(Z(64) * r) + ceilS(Z(h) * rr) / 4 + 1;
            f.e = std::min(f.e, e);
            if (u - l + 512 < 2 * f.rad()) {
                f.m = (l + u) / 2;
                f.d[0] = f.d[1] = f.d[2] = 0;
                f.e = (u - l) / 2 + 256;
            }
        }
        return f;
    }
    void add(A &a, const A &f, I w) const {
        // Each entry of the quadrature array has radius two units.
        a.m += I((Z(f.m) * w) >> 40);
        for (int j = 0; j < 3; j++)
            a.d[j] += I((Z(f.d[j]) * w) >> 40);
        a.e += 5 + I((Z(ab(w)) * f.e + 2 * Z(f.norm())) >> 40);
    }
    bool calc(const Box &box, A *u, A &L, A &Q) const {
        A x[17];
        bool sn = false;
        for (int i = 0; i < 17; i++)
            x[i].e = err[i];
        for (int k = 0; k < n; k++) {
            const I *v = nodes + 8 * k;
            A f = value(box, v);
            int i = int(v[7]);
            if (i == 14) {
                f = -f;
                f.m += S;
                add(x[16], f, v[4]);
            } else {
                add(x[i], f, v[4]);
                if (i < 7 && !empty) {
                    add(x[14], f, v[5]);
                    add(x[15], f, v[6]);
                    sn = true;
                }
            }
        }
        if (!volume(x[0], x[7], u[0]))
            return false;
        if (sn && !ratio(x[14], x[15], Q))
            return false;
        A y = x[0];
        for (int i = 1; i <= 6; i++) {
            y += x[i];
            u[i == 6 ? 12 : 2 * i - 1] = y;
            u[i == 6 ? 11 : 2 * i] = x[7 + i];
        }
        y += -x[16];
        L = times(y, data[26], 2);
        for (int j = 0; j < 13; j++)
            L += times(u[j], data[13 + j], 2);
        return true;
    }
    bool empty = false;
    // The tangent is rounded to multiples of 2^-16.
    I test(const A *u, A L, A Q, const int32_t *h) const {
        A correction;
        Z cen = 0, sum = 0;
        for (int i = 0; i < 13; i++) {
            I x = I(h[i]);
            check(ab(x) < 2048 * 65536, 4);
            L += times(u[i], x * (S >> 16));
            cen += Z(x) * data[i] * 131072;
            sum += ab(x);
            for (int j = 0; j < 13; j++)
                cen += Z(x) * h[j] * data[27 + i * 13 + j];
        }
        correction.m = safe(cen >> 33);
        correction.e = safe(2 + ((2 * sum * 131072 + 2 * sum * sum) >> 33));
        Q += -correction;
        A a = L, b = L;
        if (empty) {
            a += over(times(Q, 20 * S), 1058);
            b += over(times(Q, 20 * S), 1091);
        } else {
            a += over(Q, 50);
            b += over(Q, 56);
        }
        return std::min(a.lo(), b.lo());
    }
    // Floating point supplies a proposal only. The proof does not use the optimum of this program.
    void propose(const A *u, const A &L, const A &Q, int32_t *h) const {
        double rmin = empty ? 20. / 1091 : 1. / 56, rmax = empty ? 20. / 1058 : 1. / 50;
        double r0 = (rmin + rmax) * .5, rad = (rmax - rmin) * .5;
        double M[13][5], F[5][5] = {}, R[13][5] = {}, xx[5] = {0, 0, 0, 0, 1};
        for (int i = 0; i < 13; i++) {
            for (int j = 0; j < 3; j++)
                M[i][j] = double(u[i].d[j]) / S;
            M[i][3] = -rad * data[i] / S;
            M[i][4] = (u[i].m - r0 * data[i]) / S;
        }
        for (int i = 0; i < 13; i++)
            for (int l = 0; l < 13; l++)
                if (W[i * 13 + l]) {
                    for (int j = 0; j < 5; j++)
                        R[i][j] += 54 * W[i * 13 + l] * M[l][j];
                }
        for (int i = 0; i < 4; i++)
            for (int j = 0; j < 5; j++) {
                for (int k = 0; k < 13; k++)
                    F[i][j] += M[k][i] * R[k][j];
            }
        for (int i = 0; i < 3; i++)
            F[i][4] += (L.d[i] + r0 * Q.d[i]) / S;
        F[3][4] += rad * Q.m / S;
        for (int k = 0; k < 72; k++) {
            double maxchange = 0;
            for (int i = 0; i < 4; i++) {
                double v = F[i][4];
                for (int j = 0; j < 4; j++)
                    if (j != i)
                        v += F[i][j] * xx[j];
                double y = std::min(1., std::max(-1., -v / (F[i][i] + 1.e-25)));
                maxchange = std::max(maxchange, std::abs(y - xx[i]));
                xx[i] = y;
            }
            if (maxchange < 1.e-9)
                break;
        }
        double proj[13], q = double(Q.m) / S;
        for (int j = 0; j < 3; j++)
            q += xx[j] * Q.d[j] / S;
        double a0 = 0, b0 = 2 * q;
        for (int i = 0; i < 13; i++) {
            proj[i] = double(u[i].m) / S;
            for (int j = 0; j < 3; j++)
                proj[i] += xx[j] * M[i][j];
        }
        for (int i = 0; i < 13; i++)
            for (int j = 0; j < 13; j++) {
                a0 += proj[i] * proj[j] * W[13 * i + j];
                b0 += double(data[i]) / S * double(data[j]) / S * W[13 * i + j];
            }
        double r = std::min(rmax, std::max(rmin, std::sqrt(a0 / std::max(1.e-9, b0))));
        for (int i = 0; i < 13; i++) {
            double z = 0;
            for (int j = 0; j < 13; j++)
                z += W[13 * i + j] * (proj[j] / r - double(data[j]) / S);
            h[i] = int32_t(std::round(65536 * std::min(500., std::max(-500., z))));
        }
    }
    bool visit(const Box &box, int depth) {
        check(depth < 100, 6);
        stats[0]++;
        if (stats[0] > maxnodes)
            throw Failure{8};
        stats[1] = std::max(stats[1], I(depth));
        int op = replay ? get() : -1;
        if (replay && (op < 0 || op > 5))
            throw Failure{9};
        if (op == 3 || (!replay && cut(box))) {
            check(cut(box), 7);
            stats[2]++;
            if (!replay)
                tree.push_back(3);
            return true;
        }
        if (!replay || op >= 4) {
            A u[13], L, Q;
            bool ok = calc(box, u, L, Q);
            if (ok) {
                int32_t h[13] = {};
                if (replay) {
                    if (op == 5)
                        for (auto &v : h)
                            v = get();
                } else
                    propose(u, L, Q, h);
                I bound = test(u, L, Q, h);
                if (!replay && bound < target) {
                    int32_t zero[13] = {};
                    I trial = test(u, L, Q, zero);
                    if (trial > bound) {
                        bound = trial;
                        std::memset(h, 0, sizeof(h));
                    }
                }
                if (bound >= target) {
                    stats[3]++;
                    stats[4] = std::min(stats[4], bound - target);
                    if (!replay) {
                        bool nz = false;
                        for (int z : h)
                            nz |= z != 0;
                        tree.push_back(nz ? 5 : 4);
                        if (nz)
                            for (int z : h)
                                tree.push_back(z);
                    }
                    return true;
                }
                if (depth >= 63) {
                    for (int i = 0; i < 3; i++)
                        stats[5 + i] = box.m[i];
                    stats[8] = bound - target;
                    throw Failure{11};
                }
            }
            if (replay)
                throw Failure{10};
            op = 0;
            if (box.r[1] > box.r[0])
                op = 1;
            if (box.r[2] > 2 * box.r[op])
                op = 2;
            tree.push_back(op);
        }
        check(op >= 0 && op < 3 && box.r[op] > 0 && box.r[op] % 2 == 0, 12);
        Box child = box;
        child.r[op] /= 2;
        child.m[op] -= child.r[op];
        visit(child, depth + 1);
        child.m[op] += 2 * child.r[op];
        visit(child, depth + 1);
        return true;
    }
    void validate() {
        check(n > 0 && n < 2000);
        Z sum[3] = {};
        for (int i = 0; i < n; i++) {
            const I *v = nodes + 8 * i;
            for (int j = 0; j < 4; j++)
                check(absz(v[j]) <= 24 * S);
            for (int j = 4; j < 7; j++)
                sum[j - 4] += absz(v[j]);
            check(v[7] >= 0 && v[7] <= 14);
        }
        for (Z s : sum)
            check(s < 4096 * S);
        empty = (sum[1] == 0 && sum[2] == 0);
        for (int j = 0; j < 17; j++)
            check(err[j] >= 0 && err[j] < S);
        for (int j = 0; j < 1537 * 7; j++)
            check(absz(tab[j]) <= S);
        for (int j = 0; j < 40; j++)
            check(absz(cuts[j]) <= 128 * S);
        for (int j = 0; j < 196; j++)
            check(absz(data[j]) <= 128 * S);
        check(absz(target) < 32 * S);
        stats[4] = MAX;
    }
};
extern "C" int cover(int n, const I *nodes, const I *err, const I *tab, const I *cuts, const I *data,
                     const double *W, I target, I maxnodes, int32_t *path, int capacity, I *report,
                     int replay) {
    Proof p{nodes, err, tab, cuts, data, n, W, target};
    p.maxnodes = maxnodes;
    p.replay = replay;
    p.buf = path;
    p.size = capacity;
    int code = 1;
    try {
        p.validate();
        Box box = {{-S / 2, -5 * S / 2, -11 * S / 2}, {7 * S / 2, 17 * S / 2, 33 * S / 2}};
        p.visit(box, 0);
        if (replay) {
            check(p.pos == capacity, 13);
        } else {
            check(p.tree.size() <= size_t(capacity), 14);
            std::copy(p.tree.begin(), p.tree.end(), path);
        }
    } catch (Failure f) {
        code = -f.code;
    }
    for (int j = 0; j < 9; j++)
        report[j] = p.stats[j];
    report[9] = replay ? p.pos : p.tree.size();
    return code;
}
} // namespace cpl
