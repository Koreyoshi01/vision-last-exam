// Streaming chord-length index. Nothing here uses an unwrapped camera pose.
#include <algorithm>
#include <array>
#include <cmath>
#include <iostream>
#include <vector>

using Ray = std::array<double, 3>;
using Indices = std::array<int, 3>;
constexpr double limit = 0.090, epsilon = 0.0000009;
constexpr int stride = 1024;
constexpr double bin = 0.000100;
struct Triangle {
    Ray edges;
    Indices ids;
};

double dist(const Ray& a, const Ray& b) {
    double v = 0;
    for (int i = 0; i < 3; ++i) v += (a[i]-b[i])*(a[i]-b[i]);
    return std::sqrt(v);
}

template<typename Action>
void enumerate(const std::vector<Ray>& points, const std::vector<int>& source, Action act) {
    int n = int(points.size());
    std::vector<int> near;
    std::vector<double> length(n);
    for (int i = 0 ; i < n; ++i) {
        near.clear();
        for (int j = i+1; j < n; ++j) {
            if (source[i] == source[j]) continue;
            double d = dist(points[i], points[j]);
            if (d > 0.012 && d < limit) {
                near.push_back(j);
                length[j] = d;
            }
        }
        for (int a = 0; a < int(near.size()); ++a) {
            const int j = near[a];
            for (int b = a+1; b < int(near.size()); ++b) {
                const int k = near[b];
                if (source[k] == source[j]) continue;
                double d = dist(points[j], points[k]);
                if (d < 0.012 || d > limit) continue;
                // Each vertex is identified by its opposite side.
                Triangle t{{d, length[k], length[j]}, {i,j,k}};
                auto order = [&](int p, int q) {
                    if (t.edges[p] > t.edges[q]) {
                        std::swap(t.edges[p],t.edges[q]);
                        std::swap(t.ids[p],t.ids[q]);
                    }
                };
                order(0,1); order(1,2); order(0,1);
                if (t.edges[1]-t.edges[0] < 4*epsilon || t.edges[2]-t.edges[1] < 4*epsilon) continue;
                act(t);
            }
        }
    }
}

int main() {
    // The first table is the catalog, the second is the full set of lifted rays.
    int n, m;
    if (!(std::cin >> n >> m)) return 1;
    std::vector<Ray> sky(n), lift(m);
    std::vector<int> sid(n), rid(m);
    for (int i = 0; i < n; ++i) {
        sid[i] = i;
        for (double& x : sky[i]) std::cin >> x;
    }
    for (int i = 0; i < m; ++i) {
        for (double& x : lift[i]) std::cin >> x;
        std::cin >> rid[i];
    }
    if (!std::cin) return 2;
    // Pad the catalog bins by the allowed errors for boundary-safe lookup.
    std::vector<std::vector<Triangle>> grid(stride*stride);
    enumerate(sky, sid, [&](const Triangle& t) {
        for (int a = int((t.edges[0]-epsilon)/bin); a <= int((t.edges[0]+epsilon)/bin); ++a)
            for (int b = int((t.edges[2]-epsilon)/bin); b <= int((t.edges[2]+epsilon)/bin); ++b)
                grid[a*stride+b].push_back(t);
    });
    enumerate(lift, rid, [&](const Triangle& t) {
        const auto& bucket = grid[int(t.edges[0]/bin)*stride + int(t.edges[2]/bin)];
        for (const auto& s : bucket) {
            if (std::abs(t.edges[1]-s.edges[1]) > epsilon ||
                std::abs(t.edges[0]-s.edges[0]) > epsilon ||
                std::abs(t.edges[2]-s.edges[2]) > epsilon) continue;
            for (int i : t.ids) std::cout << i << ' ';
            for (int i : s.ids) std::cout << i << ' ';
            std::cout << '\n';
        }
    });
}
