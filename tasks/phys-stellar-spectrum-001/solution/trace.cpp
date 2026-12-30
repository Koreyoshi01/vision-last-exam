// Exhaustive quadratic trajectories, subject to five occupied cells at every epoch.
#include <vector>

namespace {
constexpr int p = 67, area = p * p, step = 2 * p;
struct Pair {
    int x, y;
};
Pair split(int i) { return {i % p, i / p}; }
int encode(Pair r) { return r.x + step * r.y; }
Pair scale(Pair r, int a) { return {r.x * a % p, r.y * a % p}; }
Pair add(Pair a, Pair b) { return {(a.x + b.x) % p, (a.y + b.y) % p}; }
struct Cell {
    std::vector<Pair> pts;
    std::vector<int> scaled;
    unsigned char good[step * step] = {};
};
} // namespace
extern "C" int tracks(const unsigned char *masks, const int *times, const int *coeff,
                      int *out, int capacity) {
    std::vector<Cell> v(p * 7);
    for (int t = 0; t < 7; ++t)
        for (int z = 0; z < p; ++z) {
            int index = t * p + z;
            Cell &l = v[index];
            for (int i = 0; i < area; i++)
                if (masks[index * area + i]) {
                    Pair r = split(i);
                    l.pts.push_back(r);
                    if (t == 2)
                        l.scaled.push_back(encode(scale(r, coeff[2])));
                    int h = encode(r);
                    // Tile the occupancy to allow a sum of two offsets without
                    // reduction.
                    for (int a : {0, p})
                        for (int b : {0, p * step})
                            l.good[h + a + b] = 1;
                }
        }
    int n = 0;
    for (int line = 0; line < p; ++line)
        for (int drift = 0; drift < p; ++drift) {
            const Cell *data[7];
            for (int t = 0; t < 7; t++)
                data[t] = &v[t * p + (line + drift * times[t]) % p];
            auto &a = *data[0], &b = *data[1], &c = *data[2];
            for (unsigned i = 0; i < a.pts.size(); i++)
                for (unsigned j = 0; j < b.pts.size(); j++) {
                    Pair r = add(scale(a.pts[i], coeff[0]), scale(b.pts[j], coeff[1]));
                    int start = encode(r);
                    // The fourth position is r plus the pre-scaled third point.
                    const unsigned char *allowed = data[3]->good + start;
                    for (unsigned k = 0; k < c.pts.size(); k++) {
                        if (!allowed[c.scaled[k]])
                            continue;
                        // Check the same quadratic against the last three observations.
                        bool ok = true;
                        for (int t = 4; t < 7; t++) {
                            const int *q = coeff + (t - 3) * 3;
                            int pos = encode(
                                add(add(scale(a.pts[i], q[0]), scale(b.pts[j], q[1])),
                                    scale(c.pts[k], q[2])));
                            if (!data[t]->good[pos]) {
                                ok = false;
                                break;
                            }
                        }
                        if (!ok)
                            continue;
                        if (n >= capacity)
                            return -1;
                        for (Pair pt : {a.pts[i], b.pts[j], c.pts[k]}) {
                            *out++ = pt.x;
                            *out++ = pt.y;
                        }
                        *out++ = line;
                        *out++ = drift;
                        n++;
                    }
                }
        }
    return n;
}
