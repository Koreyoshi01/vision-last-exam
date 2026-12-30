// Astrometry from relative detections in an orthographic, curved focal plane.
// Catalog chords supply an orthonormal basis on each candidate triangle.
#include <algorithm>
#include <array>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <vector>

using Star = std::array<double, 3>;
struct Vec {
    double x, y;
};
Vec operator+(Vec a, Vec b) { return {a.x + b.x, a.y + b.y}; }
Vec operator-(Vec a, Vec b) { return {a.x - b.x, a.y - b.y}; }
Vec operator*(double t, Vec a) { return {t * a.x, t * a.y}; }
double dot(Vec a, Vec b) { return a.x * b.x + a.y * b.y; }
double area(Vec a, Vec b) { return a.x * b.y - a.y * b.x; }
double sq(double x) { return x * x; }
double norm2(Vec a) { return dot(a, a); }
double distance(Star a, Star b) {
    return std::sqrt(sq(a[0] - b[0]) + sq(a[1] - b[1]) + sq(a[2] - b[2]));
}
double volume(Star a, Star b, Star c) {
    return a[0] * (b[1] * c[2] - b[2] * c[1]) + a[1] * (b[2] * c[0] - b[0] * c[2]) +
           a[2] * (b[0] * c[1] - b[1] * c[0]);
}

constexpr double field = .12187, lo = .009;
constexpr int stride = 68, steps = 16;
constexpr double half = field / steps;
double k, m, limit;
double bend(double x) { return x * x * (k + m * x); }
double slope(double x) { return x * (2 * k + 3 * m * x); }
int cell(double d) { return std::clamp(int(stride * d / limit), 0, stride - 1); }
int key(int a, int b, int c) { return (a * stride + b) * stride + c; }

struct Triangle {
    int i, j, k;
    double d1, d2, d3;
    // s_j-s_i=(l,0,0), s_k-s_i=(t,h,0), s_i=(u,v,w).
    double l, t, h, u, v, w;
    bool positive;
    int next;
};

std::vector<int> grid(stride * stride * stride, -1);
std::vector<Triangle> triangles;

void build(const std::vector<Star> &stars) {
    int n = stars.size();
    for (int i = 0; i < n; i++) {
        std::vector<std::pair<int, double>> neighbors;
        for (int j = 0; j < n; j++) {
            double d = distance(stars[i], stars[j]);
            if (d > lo && d < limit)
                neighbors.emplace_back(j, d);
        }
        for (auto [j, l] : neighbors)
            for (auto [r, b] : neighbors) {
                if (r == j)
                    continue;
                double c = distance(stars[j], stars[r]);
                if (c < lo || c > limit)
                    continue;
                double t = (l * l + b * b - c * c) / (2 * l);
                double h = std::sqrt(std::max(0., b * b - t * t));
                if (l * h < .14 * sq(std::max({l, b, c})))
                    continue;
                double u = -.5 * l, v = (-.5 * b * b - u * t) / h,
                       w = std::sqrt(1 - u * u - v * v);
                int id = key(cell(l), cell(b), cell(c));
                triangles.push_back({i, j, r, l * l, b * b, c * c, l, t, h, u, v, w,
                                     volume(stars[i], stars[j], stars[r]) > 0, grid[id]});
                grid[id] = int(triangles.size()) - 1;
            }
    }
}

struct Span {
    int beg, end;
    // Intervals in X map to intervals of admissible chords. The inverse
    // orthographic derivative has norm at most sec(7 degrees).
    Span(Vec d, double a, double b) {
        double dv = std::abs(d.y - bend(b) + bend(a));
        double drift = std::abs(d.x) * half *
                           (std::abs(2 * k + 3 * m * (a + b)) + 3 * std::abs(m) * half) +
                       1e-8;
        double lower = std::sqrt(sq(d.x) + sq(std::max(0., dv - drift)));
        double upper = 1.00752 * std::sqrt(sq(d.x) + sq(dv + drift));
        beg = lower > limit || upper < lo ? stride : cell(lower);
        end = cell(upper);
    }
};

struct Ray {
    Vec q, gradZ;
    double z, dy;
    // q.y = Y0 + delta_v + g(X0) - g(X0 + delta_u).
    bool init(Vec center, Vec d) {
        q = {center.x + d.x, center.y + d.y + bend(center.x) - bend(center.x + d.x)};
        double r = norm2(q);
        if (r > .017)
            return false;
        z = std::sqrt(1 - r);
        dy = slope(center.x) - slope(q.x);
        gradZ = {-(q.x + dy * q.y) / z, -q.y / z};
        return true;
    }
};

// Refine X0,Y0 with the three chord equations. A fifth independent
// scalar constraint is left over in the original four relative coordinates
// for three rotation parameters.
bool refine(Vec center, Vec a, Vec b, const Triangle &tr, Ray *p) {
    double lengths[3] = {tr.d1, tr.d2, tr.d3};
    for (int it = 0; it < 6; it++) {
        if (!p[0].init(center, {0, 0}) || !p[1].init(center, a) || !p[2].init(center, b))
            return false;
        double xx = 0, xy = 0, yy = 0;
        Vec rhs{0, 0};
        int n = 0;
        bool ok = true;
        for (int i = 0; i < 2; i++)
            for (int j = i + 1; j < 3; j++) {
                auto &x = p[i];
                auto &y = p[j];
                double dz = x.z - y.z;
                Vec deriv = dz * (x.gradZ - y.gradZ);
                deriv.x += (x.q.y - y.q.y) * (x.dy - y.dy);
                double residual = .5 * (lengths[n] - norm2(x.q - y.q) - dz * dz);
                if (residual * residual > 4e-18 * lengths[n])
                    ok = false;
                rhs = rhs + residual * deriv;
                xx += sq(deriv.x);
                xy += deriv.x * deriv.y;
                yy += sq(deriv.y);
                n++;
            }
        if (ok)
            return true;
        double det = xx * yy - xy * xy;
        if (det < 1e-29)
            return false;
        center =
            center + Vec{(yy * rhs.x - xy * rhs.y) / det, (xx * rhs.y - xy * rhs.x) / det};
    }
    return false;
}

void compare(int i, int j, int r, Vec a, Vec b, double mid, const Triangle &tr) {
    // The X component is undistorted. Dot products with two edges
    // determine the X axis in the triangle plane. Its normal component
    // has two signs. Each sign gives the absolute X at the first star.
    Vec x{a.x / tr.l, (b.x - a.x / tr.l * tr.t) / tr.h};
    double c2 = 1 - norm2(x);
    if (c2 < 2e-6 || c2 > .15)
        return;
    for (double c : {std::sqrt(c2), -std::sqrt(c2)}) {
        double X = tr.u * x.x + tr.v * x.y + tr.w * c;
        if (std::abs(X - mid) > half + 1e-4)
            continue;
        double Yj = a.y + bend(X) - bend(X + a.x);
        double Yr = b.y + bend(X) - bend(X + b.x);
        Vec y{Yj / tr.l, (Yr - Yj / tr.l * tr.t) / tr.h};
        if ((area(x, y) > 0) != tr.positive)
            continue;
        double z = -dot(x, y) / c;
        if (std::abs(norm2(y) + z * z - 1) > 2e-4)
            continue;
        double Y = tr.u * y.x + tr.v * y.y + tr.w * z;
        Ray rays[3];
        if (!refine({X, Y}, a, b, tr, rays))
            continue;
        std::cout << i << ' ' << j << ' ' << r << ' ' << tr.i << ' ' << tr.j << ' ' << tr.k;
        for (auto &p : rays)
            std::cout << ' ' << p.q.x << ' ' << p.q.y << ' ' << p.z;
        std::cout << '\n';
    }
}

struct Lift {
    int id;
    Vec p;
    Span s;
};
int main() {
    int n, count;
    if (!(std::cin >> n >> count >> limit >> k >> m))
        return 1;
    std::vector<Star> stars(n);
    std::vector<Vec> obs(count);
    for (auto &p : stars)
        for (double &x : p)
            std::cin >> x;
    for (auto &p : obs)
        std::cin >> p.x >> p.y;
    Vec col, row;
    std::cin >> col.x >> col.y >> row.x >> row.y;
    if (!std::cin)
        return 2;
    build(stars);
    std::cout << std::setprecision(16);
    for (int i = 0; i < count; i++)
        for (int s = 0; s < steps; s++) {
            double u = -field + half * (2 * s + 1);
            std::vector<Lift> lifts;
            for (int j = i + 1; j < count; j++)
                for (int h = -9; h <= 9; h++)
                    for (int v = -9; v <= 9; v++) {
                        Vec a = (obs[j] - obs[i]) + h * col + v * row;
                        if (std::abs(a.x) > limit || std::abs(u + a.x) > field + half ||
                            std::abs(a.y) > 1.9 * limit)
                            continue;
                        Span q(a, u, u + a.x);
                        if (q.beg <= q.end)
                            lifts.push_back({j, a, q});
                    }
            for (size_t j = 0; j < lifts.size(); j++)
                for (size_t r = j + 1; r < lifts.size(); r++) {
                    auto &a = lifts[j];
                    auto &b = lifts[r];
                    if (a.id == b.id)
                        continue;
                    Span c(b.p - a.p, u + a.p.x, u + b.p.x);
                    if (c.beg > c.end)
                        continue;
                    for (int l = a.s.beg; l <= a.s.end; l++)
                        for (int h = b.s.beg; h <= b.s.end; h++)
                            for (int v = c.beg; v <= c.end; v++)
                                for (int t = grid[key(l, h, v)]; t >= 0; t = triangles[t].next)
                                    compare(i, a.id, b.id, a.p, b.p, u, triangles[t]);
                }
        }
}
