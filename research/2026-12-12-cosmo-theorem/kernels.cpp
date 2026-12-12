// Integer kernels for the proof. The caller supplies contiguous row-major arrays.
#include <algorithm>
#include <cstdint>
#include <cstdlib>
#include <limits>
#include <vector>
using I = int64_t;
using Z = __int128;
using B = int32_t;
static Z mag(Z x) { return x < 0 ? -x : x; }
static Z floor_div(Z x, Z y) { return x / y - (x % y < 0); }
static Z shift_floor(Z x, int e) { return e >= 0 ? x * (Z(1) << e) : floor_div(x, Z(1) << (-e)); }
// Bound the error of a candidate inverse with two exact integer products.
static I dot(const B *a, const B *b, int n) {
    I s = 0;
    for (int k = 0; k < n; ++k)
        s += I(a[k]) * b[k];
    return s;
}
extern "C" int inverse(int n, const B *c, const I *w) {
    if (n != 1590)
        return 0;
    std::vector<B> lo(n * n), hi(n * n);
    const I radix = I(1) << 26;
    for (int i = 0; i < n * n; ++i) {
        if (mag(w[i]) > (Z(1) << 51))
            return 0;
        lo[i] = B(w[i] % radix);
        hi[i] = B(w[i] / radix);
    }
    const Z unit = Z(200000000) << 40;
    for (int i = 0; i < n; ++i) {
        I norm = 0;
        for (int j = 0; j < n; ++j) {
            if (w[i * n + j] != w[j * n + i] || c[i * n + j] != c[j * n + i])
                return 0;
            norm += mag(c[i * n + j]);
        }
        if (norm > 2000000000)
            return 0;
        Z row = 0;
        for (int j = 0; j < n; ++j) {
            Z sum = dot(&c[i * n], &lo[j * n], n) + Z(radix) * dot(&c[i * n], &hi[j * n], n);
            row += mag(sum - (i == j ? unit : 0));
        }
        if (row * 10000000 >= unit)
            return 0;
    }
    return 1;
}
// Verify positive definiteness by strict diagonal dominance of a Gram residual.
extern "C" int positive(int n, const I *x, int bits, const B *scale, const B *L) {
    if (n <= 0 || n > 2000 || bits < 24 || bits > 45)
        return 0;
    for (int i = 0; i < n; ++i) {
        if (scale[i] < -12 || scale[i] > 12)
            return 0;
        Z norm = 0;
        for (int j = 0; j < n; ++j)
            norm += Z(L[n * i + j]) * L[n * i + j];
        if (norm >= (Z(1) << 61))
            return 0;
    }
    std::vector<Z> budget(n);
    for (int i = 0; i < n; ++i) {
        for (int j = 0; j <= i; ++j) {
            if (x[i * n + j] != x[j * n + i])
                return 0;
            const int k = 60 - bits - scale[i] - scale[j];
            if (k > 60)
                return 0;
            Z residual = shift_floor(x[n * i + j], k) - dot(&L[n * i], &L[n * j], n);
            if (i == j)
                budget[i] += residual;
            else {
                Z cost = mag(residual) + 1;
                budget[i] -= cost;
                budget[j] -= cost;
            }
        }
    }
    for (Z remaining : budget)
        if (remaining <= 0)
            return 0;
    return 1;
}
// Return a lower matrix for the projection that removes the free offset.
extern "C" int projected(int n, const I *w, I multiplier, I *t) {
    if (n <= 0 || n > 2000 || multiplier < 1 || multiplier >= 131072)
        return 0;
    std::vector<Z> rows(n);
    Z total = 0;
    for (int i = 0; i < n; ++i) {
        Z size = 0;
        for (int j = 0; j < n; ++j) {
            size += mag(w[i * n + j]);
            rows[i] += w[i * n + j];
        }
        if (size >= (Z(1) << 54) || mag(rows[i]) >= (Z(1) << 53))
            return 0;
        total += rows[i];
    }
    if (total <= (Z(1) << 54) || total >= (Z(1) << 57))
        return 0;
    for (int i = 0; i < n; ++i)
        for (int j = 0; j < n; ++j) {
            if (mag(w[i * n + j]) >= (Z(1) << 53))
                return 0;
            Z v = Z(w[i * n + j]) * total - rows[i] * rows[j];
            if (mag(v) >= (Z(1) << 110))
                return 0;
            Z k = floor_div(multiplier * v, total << 22);
            if (mag(k) >= (Z(1) << 55))
                return 0;
            t[n * i + j] = I(k) - (i == j ? n : 0);
        }
    return 1;
}

// Tensor Bernstein lower bounds. Both coordinates are in [0,1].
// A control point holds a lower bound in units of 1/(144*2^36).
struct Surface {
    I b[5][5];
};
static inline I half(I x, I y) {
    I sum = x + y;
    return sum / 2 - (sum % 2 < 0);
}
static void split(const Surface &s, Surface &l, Surface &r, bool y) {
    for (int i = 0; i < 5; ++i) {
        I q[5];
        for (int j = 0; j < 5; ++j)
            q[j] = y ? s.b[i][j] : s.b[j][i];
        for (int k = 0; k < 5; ++k) {
            if (y) {
                l.b[i][k] = q[0];
                r.b[i][4 - k] = q[4 - k];
            } else {
                l.b[k][i] = q[0];
                r.b[4 - k][i] = q[4 - k];
            }
            for (int j = 0; j < 4 - k; ++j)
                q[j] = half(q[j], q[j + 1]);
        }
    }
}
struct Cover {
    static constexpr int unit = 1 << 20;
    I vmin, vmax, bmin, cap, tol, limit, count = 0;
    I best = I(1) << 61;
    I lower = I(1) << 61;
    bool inside(I x, I y) const {
        // x represents v and y represents p/cap. The function is decreasing in each argument.
        Z lhs = Z(bmin) * x * x;
        lhs += cap == 1 ? Z(y) * unit * unit : Z(y) * y * unit;
        return lhs <= Z(unit) * unit * unit;
    }
    void visit(const Surface &s, int x, int y, int h, int k) {
        ++count;
        if (x > vmax || x + h < vmin || !inside(x, y))
            return;
        I lo = s.b[0][0];
        for (auto &row : s.b)
            for (I v : row)
                lo = std::min(lo, v);
        if (x >= vmin)
            best = std::min(best, s.b[0][0]);
        if (x + h <= vmax && x + h >= vmin && inside(x + h, y))
            best = std::min(best, s.b[4][0]);
        if (x >= vmin && inside(x, y + k))
            best = std::min(best, s.b[0][4]);
        if (lo >= best - tol || count > limit || (h == 1 && k == 1)) {
            lower = std::min(lower, lo);
            return;
        }
        // Choose a direction by the size of the second differences.
        I d0 = 0, d1 = 0;
        for (int i = 0; i < 5; ++i)
            for (int j = 0; j < 3; ++j) {
                d0 = std::max(d0, I(mag(s.b[j][i] + s.b[j + 2][i] - 2 * s.b[j + 1][i])));
                d1 = std::max(d1, I(mag(s.b[i][j] + s.b[i][j + 2] - 2 * s.b[i][j + 1])));
            }
        bool along = k > 1 && (h == 1 || (k > 4 * h) || (h <= 4 * k && d1 > d0));
        Surface left, right;
        split(s, left, right, along);
        int h0 = along ? h : h / 2, k0 = along ? k / 2 : k;
        int x1 = along ? x : x + h0, y1 = along ? y + k0 : y;
        if (left.b[2][2] < right.b[2][2]) {
            visit(left, x, y, h0, k0);
            visit(right, x1, y1, h0, k0);
        } else {
            visit(right, x1, y1, h0, k0);
            visit(left, x, y, h0, k0);
        }
    }
};
extern "C" int thermo(int n, const I *q, I *out) {
    // Convert an ordinary power basis to Bernstein coefficients of degree four.
    constexpr I f[5][5] = {
        {12, 0, 0, 0, 0}, {12, 3, 0, 0, 0}, {12, 6, 2, 0, 0}, {12, 9, 6, 3, 0}, {12, 12, 12, 12, 12}};
    for (int z = 0; z < n; ++z, q += 31, out += 2) {
        Cover d{q[25], q[26], q[27], q[28], q[29], q[30]};
        if (d.vmin < 0 || d.vmax > Cover::unit || d.vmin > d.vmax || d.bmin < 0 ||
            d.bmin > 40 * Cover::unit || (d.cap != 1 && d.cap != 2) || d.tol < 0 ||
            d.tol > (I(1) << 50) || d.limit < 10 || d.limit > 200000)
            return 0;
        Surface s;
        for (int i = 0; i < 5; ++i)
            for (int j = 0; j < 5; ++j) {
                Z v = 0;
                for (int k = 0; k <= i; ++k)
                    for (int l = 0; l <= j; ++l)
                        v += Z(q[k * 5 + l]) * f[i][k] * f[j][l];
                if (mag(v) >= (Z(1) << 60))
                    return 0;
                s.b[i][j] = I(v);
            }
        d.visit(s, 0, 0, Cover::unit, Cover::unit);
        if (d.lower == (I(1) << 61))
            return 0;
        out[0] = d.lower;
        out[1] = d.count;
    }
    return 1;
}

// Evaluate a dense precision matrix on a scaled residual.
// Each binary64 weight is decoded exactly before arithmetic starts.
#include <cstring>
static bool quantized(double val, int exp, I &out) {
    uint64_t u;
    std::memcpy(&u, &val, 8);
    int m = int((u >> 52) & 2047);
    if (m == 2047)
        return false;
    int power = (m ? m - 1023 : -1022) - 52 + exp;
    uint64_t mant = (u & ((uint64_t(1) << 52) - 1)) + (m ? (uint64_t(1) << 52) : 0);
    if (power > 6)
        return false;
    uint64_t v = power >= 0 ? mant << power : power <= -64 ? 0 : mant >> (-power);
    out = (u >> 63) ? -I(v) : I(v);
    return true;
}
extern "C" int sky_quad(int n, const double *w, const B *p, const I *x, I *y) {
    if (sizeof(double) != 8 || !std::numeric_limits<double>::is_iec559 || n < 1 || n > 2500)
        return 0;
    const I unit = I(1) << 50;
    for (int i = 0; i < n; i++)
        if (mag(x[i]) > 300 * unit || p[i] < -30 || p[i] > 50)
            return 0;
    for (int i = 0; i < n; i++) {
        Z s = 0;
        for (int j = 0; j < n; j++) {
            I v;
            if (!quantized(w[i * n + j], 50 - p[i] - p[j], v) || mag(v) > 8 * unit)
                return 0;
            s += Z(v) * x[j];
        }
        s = floor_div(s, unit);
        if (mag(s) >= (Z(1) << 62))
            return 0;
        y[i] = I(s);
    }
    return 1;
}
