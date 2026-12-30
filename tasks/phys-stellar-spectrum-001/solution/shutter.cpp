// Recover four missing exposure times from moments of the spectral coordinate.
#include <array>
#include <algorithm>
#include <vector>

namespace {
constexpr int p = 67;
int mod(int x) { return (x % p + p) % p; }
int sq(int x) { return x * x % p; }
int cube(int x) { return sq(x) * x % p; }
int fourth(int x) { return sq(sq(x)); }
struct Sample {
    int t, image, g, residual;
};
struct Interp {
    // Weights for quadratic interpolation on the three known clock ticks.
    int t, a, b, c, inv_product;
    int at(int x,int y,int z) const {
        return (a*x + b*y + c*z) % p;
    }
};
struct Solver {
    std::vector<Interp> ticks;
    int *out;
    int count = 0, capacity;
    int inv[p] = {};
    const int *m2, *m3, *m4;
    std::array<Sample,7> path;
    // Stack of choices for each image and cubic coefficient.
    Sample options[4][p][54];
    int size[4][p];

    void extend(int i, int coeff, int early) {
        if (early>2 || i-early>2) return;
        if (i==4) {
            if (count<capacity) {
                auto sorted=path;
                std::sort(sorted.begin(),sorted.end(),[](Sample a,Sample b){return a.t<b.t;});
                for (const auto &v: sorted) {
                    *out++=v.t;
                    *out++=v.image;
                    *out++=v.g;
                }
            }
            ++count;
            return;
        }
        for (int k=0;k<size[i][coeff];++k) {
            auto x=options[i][coeff][k];
            bool fresh=true;
            for (int j=0;j<i;++j)
                if (path[3+j].t==x.t) fresh=false;
            if (!fresh) continue;
            if (i>=2) {
                // The quartic residual divided by the anchor product is linear.
                auto a=path[3], b=path[4];
                if (((x.residual-a.residual)*(b.t-a.t) -
                     (b.residual-a.residual)*(x.t-a.t))%p) continue;
            }
            path[3+i]=x;
            extend(i+1,coeff,early+(x.t<0));
        }
    }

    void complete() {
        int values[3][3];
        int available[4], pos=0;
        for (int j=0;j<7;++j)
            if (j!=path[0].image && j!=path[1].image && j!=path[2].image)
                available[pos++]=j;
        for (int j=0;j<3;++j) {
            auto v=path[j];
            values[0][j]=sq(v.g)*m2[v.image]%p;
            values[1][j]=cube(v.g)*m3[v.image]%p;
            values[2][j]=fourth(v.g)*m4[v.image]%p;
        }
        auto base=[&](int r, Interp point){
            auto u=values[r];
            return point.at(u[0],u[1],u[2]);
        };
        for (auto &v:size) std::fill(v,v+p,0);
        for (auto h:ticks) {
            int v=base(0,h);
            if (!v) continue;
            int q=base(1,h), w=base(2,h);
            for (int k=0;k<4;++k) {
                int j=available[k];
                int root=roots[v*inv[m2[j]]%p];
                if (!root) continue;
                int r=mod((fourth(root)*m4[j]-w)*h.inv_product);
                for (int g:{root,p-root}) {
                    int key=mod((cube(g)*m3[j]-q)*h.inv_product);
                    options[k][key][size[k][key]++]={h.t,j,g,r};
                }
            }
        }
        for (int key=0;key<p;++key)
            if (size[0][key] && size[1][key] && size[2][key] && size[3][key])
                extend(0,key,0);
    }

    int roots[p] = {};
    void solve(const int *anchor) {
        for (int i=1;i<p;++i) {
            roots[sq(i)]=i;
            for (int j=1;j<p;++j)
                if (i*j%p==1) inv[i]=j;
        }
        for (int t=-15;t<=13;++t) {
            if (t==-1 || t==0) continue;
            ticks.push_back({t,mod(t*(t-14)*inv[15]),
                mod(-(t+1)*(t-14)*inv[14]),mod((t+1)*t*inv[210%p]),
                inv[mod((t+1)*t*(t-14))]});
        }
        for (int i=0;i<7;++i)
            for (int j=0;j<7;++j) if (j!=i && anchor[j])
                for (int k=0;k<7;++k) if (k!=i && k!=j) {
                    path[1]={0,j,anchor[j],0};
                    for (int a=1;a<p;++a) {
                        path[0]={-1,i,a,0};
                        for (int b=1;b<p;++b) {
                            path[2]={14,k,b,0};
                            complete();
                        }
                    }
                }
    }
};
}  // namespace
extern "C" int shutters(const int *data, int *out, int capacity) {
    Solver search;
    search.out=out;
    search.capacity=capacity;
    search.m2=data;
    search.m3=data+7;
    search.m4=data+14;
    search.solve(data+21);
    return search.count;
}
