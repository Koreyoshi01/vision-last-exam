// Astrometry from a sheared, sliced and periodically folded focal plane.
// Catalog chords supply an orthonormal basis on each candidate triangle.
#include <algorithm>
#include <array>
#include <cmath>
#include <iomanip>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

namespace {
std::istringstream input;
std::ostringstream output;

using Star = std::array<double, 3>;
struct Vec {
    double x, y;
};
Vec operator+(Vec a, Vec b) { return {a.x + b.x, a.y + b.y}; }
Vec operator-(Vec a, Vec b) { return {a.x - b.x, a.y - b.y}; }
Vec operator*(double t, Vec a) { return {t * a.x, t * a.y}; }
double dot(Vec a, Vec b) { return a.x * b.x + a.y * b.y; }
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
double coupling, k, m, limit, omega[4], ss[4], cc[4], amplitude;
double bend(double x) {
    double r = x * x * (k + m * x);
    for (int i = 0; i < 4; ++i)
        r += ss[i] * std::sin(omega[i] * x) + cc[i] * std::cos(omega[i] * x);
    return r;
}
double slope(double x) {
    double r = x * (2 * k + 3 * m * x);
    for (int i = 0; i < 4; ++i)
        r += omega[i] * (ss[i] * std::cos(omega[i] * x) - cc[i] * std::sin(omega[i] * x));
    return r;
}

// A tabulation only for the initial screening. Candidate refinement below
// uses the exact analytic scan and its derivative.
constexpr int samples = 25000;
double table[samples + 1];
double estimate(double x) {
    double z = (x + .125) * 100000;
    int i = int(z);
    return table[i] + (z - i) * (table[i + 1] - table[i]);
}

struct Triangle {
    int i, j, k;
    double d1, d2, d3;
    // s_j-s_i=(l,0,0), s_k-s_i=(t,h,0), s_i=(u,v,w).
    double l, t, h, u, v, w;
    bool positive;
    double max_c2, skew, len, volume, maxerror;
};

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
                double cone = (field + std::hypot(u, v)) / w;
                triangles.push_back(
                    {i, j, r, l * l, b * b, c * c, l, t, h, u, v, w,
                     volume(stars[i], stars[j], stars[r]) > 0, sq(cone),
                     1 - w * .99254 + std::hypot(u, v) * field, b,
                     volume(stars[i], stars[j], stars[r]) > 0 ? l * h : -l * h,
                     l * h * (1 - w * .99254 + std::hypot(u, v) * field) +
                         l * b * c * (k + 3 * field * std::abs(m)) +
                         amplitude * (l + b + c) + 1e-6});
            }
    }
}

struct Ray {
    Vec q, gradZ, gradX, gradY;
    double z;
    bool init(Vec center, Vec d) {
        q.x = center.x + d.x - coupling * d.y * (2 * center.y + d.y);
        if (std::abs(q.x) > field + .00002)
            return false;
        q.y = center.y + d.y - bend(q.x);
        double r = norm2(q);
        if (r > .015)
            return false;
        z = std::sqrt(1 - r);
        gradX = {1, -2 * coupling * d.y};
        gradY = Vec{0, 1} - slope(q.x) * gradX;
        gradZ = (-1 / z) * (q.x * gradX + q.y * gradY);
        return true;
    }
};

// The unknowns are the anchor X and V. Match three spherical chords
// after subtracting the two scan deflections in reverse order.
bool refine(Vec center, Vec a, Vec b, const Triangle &tr, Ray *p) {
    double lengths[3] = {tr.d1, tr.d2, tr.d3};
    for (int it = 0; it < 8; it++) {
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
                Vec deriv = dz * (x.gradZ - y.gradZ) +
                            (x.q.x - y.q.x) * (x.gradX - y.gradX) +
                            (x.q.y - y.q.y) * (x.gradY - y.gradY);
                double residual = .5 * (lengths[n] - norm2(x.q - y.q) - dz * dz);
                if (residual * residual > 1e-14 * lengths[n])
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
        Vec step = {(yy * rhs.x - xy * rhs.y) / det, (xx * rhs.y - xy * rhs.x) / det};
        if (it > 3 && norm2(step) > sq(.001))
            return false;
        center = center + step;
    }
    return false;
}

struct Lift {
    int id;
    Vec p;
    int order;
};
constexpr double extent = .168;
double tang;
bool valid(Vec p) {
    double cross = std::abs(p.y);
    return cross < (1 + tang) * limit + 2 * amplitude &&
           std::abs(p.x) < limit + 2 * extent * coupling * cross;
}

constexpr double pitch = .0105, stepSize = .028;
int branch(double x) { return std::abs(int(std::floor(x / pitch))) % 2; }
bool compatible(double v, const Lift &a, const Lift &b) {
    int t = branch(v);
    return branch(v + a.p.y) - t == a.order && branch(v + b.p.y) - t == b.order;
}
void compare(int i, const Lift &a, const Lift &b) {
    Vec p = a.p, q = b.p;
    if (std::abs(a.order - b.order) > 1 || !valid(q - p))
        return;
    double shift[4] = {0., -p.y, -q.y, pitch};
    for (int j = 1; j < 3; ++j)
        shift[j] -= pitch * std::floor(shift[j] / pitch);
    std::sort(shift + 1, shift + 3);
    // The relative shift pair is constant between consecutive strip
    // crossings. Store the compatible intervals in one two-strip period.
    Vec allowed[6];
    int count = 0;
    for (double base : {0., pitch})
        for (int j = 0; j < 3; ++j) {
            double t = (shift[j] + shift[j + 1]) * .5 + base;
            if (compatible(t, a, b))
                allowed[count++] = {shift[j] + base, shift[j + 1] + base};
        }
    if (!count)
        return;
    // For any absolute transverse origin v, the first coordinate differences
    // are f - 2*lambda*v*p.y and g - 2*lambda*v*q.y. Their determinant
    // with the V differences is independent of the unknown origin.
    double f = p.x - coupling * sq(p.y), g = q.x - coupling * sq(q.y);
    double vol = f * q.y - g * p.y;
    double vmin = -extent - std::min({p.y, q.y, 0.}),
           vmax = extent - std::max({p.y, q.y, 0.});
    double width = 2 * amplitude;
    for (const auto &tr : triangles) {
        if (std::abs(vol - tr.volume) > tr.maxerror ||
            std::abs(p.y) > tr.l * (1 + tang) + width ||
            std::abs(q.y) > tr.len * (1 + tang) + width)
            continue;
        // The first two components of the camera X axis in the triangle
        // basis form an affine line in v. Intersect its vertical extension
        // with the unit sphere to obtain a circle of possible X axes.
        Vec origin = {f / tr.l, (g - (f / tr.l) * tr.t) / tr.h};
        Vec dy = {p.y / tr.l, (q.y - (p.y / tr.l) * tr.t) / tr.h};
        Vec axis = (-2 * coupling) * dy;
        double denom = norm2(axis);
        if (denom < .005)
            continue;
        double center = -dot(origin, axis) / denom;
        Vec offset = origin + center * axis;
        double r2 = 1 - norm2(offset);
        if (r2 < .000001)
            continue;
        double range2 = r2 / denom;
        if (center < vmin && sq(vmin - center) > range2)
            continue;
        if (center > vmax && sq(vmax - center) > range2)
            continue;
        // Bound the normal component of X from the circular field stop.
        // Each signed branch is one interval of transverse origins.
        double dist = std::sqrt(range2);
        double gap = std::sqrt(std::max(0., (r2 - tr.max_c2) / denom));
        double gain = std::sqrt(denom);
        for (double s : {-1., 1.}) {
            double lo =
                s < 0 ? std::max(vmin, center - dist) : std::max(vmin, center + gap);
            double hi =
                s < 0 ? std::min(vmax, center - gap) : std::min(vmax, center + dist);
            if (hi < lo)
                continue;
            if (hi - lo < 2 * pitch) {
                bool pass = false;
                for (int z = 0; z < count; ++z) {
                    double turn = std::floor((hi - allowed[z].x + 1e-6) / (2 * pitch));
                    if (allowed[z].y + turn * (2 * pitch) + 1e-6 >= lo) {
                        pass = true;
                        break;
                    }
                }
                if (!pass)
                    continue;
            }
            // Prune at the branch midpoint. The in-plane rows of X and
            // Y differ from a signed quarter-turn by at most tr.skew.
            double mid = .5 * (lo + hi), width = .5 * (hi - lo);
            Vec projected = origin + mid * axis;
            double dx = projected.x * tr.l;
            double ex = projected.x * tr.t + projected.y * tr.h;
            double sign = tr.positive ? 1. : -1.;
            // Dominant in-plane components
            double ry = p.y + sign * projected.y * tr.l;
            double sy = q.y - sign * (projected.x * tr.h - projected.y * tr.t);
            double pax = std::abs(dx) + 2 * coupling * std::abs(p.y) * width;
            double pbx = std::abs(ex) + 2 * coupling * std::abs(q.y) * width;
            if (std::abs(ry) >
                tr.l * (tr.skew + gain * width) + tang * pax + 2 * amplitude)
                continue;
            if (std::abs(sy) >
                tr.len * (tr.skew + gain * width) + tang * pbx + 2 * amplitude)
                continue;
            double near = s < 0 ? hi : lo, far = s < 0 ? lo : hi;
            double cmin = std::sqrt(std::max(0., r2 - denom * sq(far - center)));
            double cmax = std::sqrt(std::max(0., r2 - denom * sq(near - center)));
            double xa = tr.u * projected.x + tr.v * projected.y;
            double eps = .5 * (cmax - cmin) * tr.w +
                         std::abs(tr.u * axis.x + tr.v * axis.y) * width;
            double gc = std::sqrt(r2);
            for (double sc : {-1., 1.}) {
                double anchor = xa + .5 * (cmax + cmin) * sc * tr.w;
                if (std::abs(anchor) > field + eps)
                    continue;
                double beta = 3 * m * anchor + k;
                double slope = 2 * k * anchor + 3 * m * sq(anchor);
                double fa = dx * (slope + dx * (beta + m * dx));
                double fb = ex * (slope + ex * (beta + m * ex));
                double sa = tr.l * (tr.skew + gain * width) +
                            tang * 2 * coupling * std::abs(p.y) * width + 2 * amplitude;
                double sb = tr.len * (tr.skew + gain * width) +
                            tang * 2 * coupling * std::abs(q.y) * width + 2 * amplitude;
                if (std::abs(ry - fa) >
                    sa + (2 * k + 6 * std::abs(m) * field) * pax * eps)
                    continue;
                if (std::abs(sy - fb) >
                    sb + (2 * k + 6 * std::abs(m) * field) * pbx * eps)
                    continue;
                // Arc-length sampling keeps the X increment under control
                // near the turning points, where stepping in v would fail.
                double begin = std::asin(std::min(1., cmin / gc));
                double end = std::asin(std::min(1., cmax / gc));
                int steps = std::max(1, int(std::ceil((end - begin) * gc / .00068)));
                double d = (end - begin) / steps;
                double ds = std::sin(d), dc = std::cos(d);
                double z = gc * std::sin(begin + .5 * d),
                       w = gc * std::cos(begin + .5 * d);
                double local1 = tr.l * tr.skew + .00105,
                       local2 = tr.len * tr.skew + .00105;
                for (int step = 0; step < steps; ++step) {
                    double v = center + s * w / gain;
                    Vec x = origin + v * axis;
                    double X = tr.u * x.x + tr.v * x.y + tr.w * sc * z;
                    double save = w;
                    w = dc * w - ds * z;
                    z = dc * z + ds * save;
                    if (std::abs(X) > field + .00045)
                        continue;
                    double Xj = X + x.x * tr.l;
                    double Xk = X + x.x * tr.t + x.y * tr.h;
                    if (std::abs(Xj) > field + .00045 || std::abs(Xk) > field + .00045)
                        continue;
                    double h = estimate(X), Y = v - h;
                    if (sq(X) + sq(Y) > .0157)
                        continue;
                    double diffj = p.y + sign * x.y * tr.l + h - estimate(Xj);
                    if (std::abs(diffj) > local1)
                        continue;
                    double diffk =
                        q.y - sign * (x.x * tr.h - x.y * tr.t) + h - estimate(Xk);
                    if (std::abs(diffk) > local2)
                        continue;
                    if (!compatible(v, a, b) && !compatible(v + .0003, a, b) &&
                        !compatible(v - .0003, a, b))
                        continue;
                    Ray rays[3];
                    if (!refine({X, v}, p, q, tr, rays))
                        continue;
                    if (!compatible(rays[0].q.y + bend(rays[0].q.x), a, b))
                        continue;
                    output << i << ' ' << a.id << ' ' << b.id << ' ' << tr.i << ' '
                           << tr.j << ' ' << tr.k;
                    for (auto &ray : rays)
                        output << ' ' << ray.q.x << ' ' << ray.q.y << ' ' << ray.z;
                    output << '\n';
                    break;
                }
            }
        }
    }
}

int run() {
    int n, count;
    if (!(input >> n >> count >> limit >> k >> m >> coupling))
        return 1;
    for (int i = 0; i < 4; ++i) {
        input >> omega[i] >> ss[i] >> cc[i];
        amplitude += std::hypot(ss[i], cc[i]);
    }
    std::vector<Star> stars(n);
    std::vector<Vec> obs(count);
    for (auto &p : stars)
        for (double &x : p)
            input >> x;
    for (auto &p : obs)
        input >> p.x >> p.y;
    Vec col, row;
    input >> col.x >> col.y >> row.x >> row.y;
    if (!input)
        return 2;
    build(stars);
    for (int i = 0; i <= samples; ++i)
        table[i] = bend(i * .00001 - .125);
    output << std::setprecision(16);

    tang = 2 * k * field + 3 * std::abs(m) * field * field;
    // Neighboring pairs of rows represent the two aliases of one event.
    // A triangle may use either alias but never twice the same event.
    for (int i = 0; i < count - 4; ++i) {
        std::vector<Lift> lifts;
        int span = int(std::ceil(2 + (12500 * (2.3 * limit + 2 * amplitude) +
                                      15000 * (limit + 2 * amplitude)) /
                                         1080));
        for (int j = (i/2+1)*2; j < count; ++j)
            for (int h = -span; h <= span; ++h)
                for (int v = -span; v <= span; ++v) {
                    Vec d = (obs[j] - obs[i]) + h * col + v * row;
                    for (int order = -1; order <= 1; ++order) {
                        Vec e{d.x - order * stepSize, d.y};
                        if (valid(e))
                            lifts.push_back({j, e, order});
                    }
                }
        for (size_t j = 0; j < lifts.size(); ++j)
            for (size_t k = j + 1; k < lifts.size(); ++k)
                if (lifts[j].id/2 != lifts[k].id/2)
                    compare(i, lifts[j], lifts[k]);
    }
    return 0;
}

} // namespace

extern "C" const char *match(const char *data) {
    static std::string result;
    input.clear();
    input.str(data);
    output.clear();
    output.str("");
    triangles.clear();
    amplitude = 0;
    if (run())
        return nullptr;
    result = output.str();
    return result.c_str();
}
