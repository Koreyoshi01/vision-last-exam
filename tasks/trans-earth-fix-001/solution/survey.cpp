// Joint scans on three long interferometer arms and pairwise sums.
#include <algorithm>
#include <cmath>
#include <vector>
#include <array>

namespace {
constexpr int grid=1<<18;
struct Slot {int index=-1;};
}

extern "C" int closures(int n, double center, const double* a,const double* b,
                        const double* c, int capacity, int* candidates) {
    // Look up records of the third scan within 3e-7 of the tentative
    // sum. A spot can be reached by rounding from either side of a bin.
    std::vector<Slot> bins(grid);
    std::vector<int> next(2*n);
    for(int i=0;i<n;++i) {
        int k=int(std::floor(c[i]*grid));
        int alt=c[i]*grid-k<.5?-1:1;
        for(int t=0;t<2;++t){
            Slot& item=bins[(k+alt*t)&(grid-1)];
            next[2*i+t]=item.index;
            item.index=2*i+t;
        }
    }
    int count=0;
    for(int i=0;i<n;++i) {
        double x=a[i]+center+2.;
        for(int j=0;j<n;++j){
            double y=x+b[j];
            int k=int(y*grid)&(grid-1);
            for(int r=bins[k].index;r>=0;r=next[r]){
                double z=c[r/2]-y;
                if(std::abs(z-std::nearbyint(z))<3e-7) {
                    if(count>=capacity)return -1;
                    candidates[3*count]=i;
                    candidates[3*count+1]=j;
                    candidates[3*count+2]=r/2;
                    ++count;
                }
            }
        }
    }
    return count;
}

extern "C" void nearby_shell(int n, const double* periods, const double* G,
                            int mx, int my, double tolerance, int* counts, double* solutions) {
    // G is the symmetric metric in phase coordinates. Complete the
    // square in the third coordinate and solve the unit sphere equation.
    double f=G[2]/G[8], g=G[5]/G[8];
    double h=G[0]-f*G[2], k=G[1]-f*G[5], r=G[4]-g*G[5];
    for(int i=0;i<n;++i){
        auto p=periods+3*i;
        auto out=solutions+3*i;
        for (int a=-mx;a<=mx;++a){
            double x=a+p[0], t=1.-h*x*x;
            for(int b=-my;b<=my;++b) {
                double y=b+p[1], d=t-y*(2*k*x+r*y);
                if(d < -tolerance)continue;
                double offset=f*x+g*y;
                double dist=std::sqrt(std::max(0.,d)/G[8]);
                double lo=std::ceil(-offset-dist-p[2]-0.5);
                double hi=std::ceil(-offset+dist-p[2]-0.5);
                for(double z: {lo+p[2],hi+p[2]}) {
                    if(std::abs(G[8]*(z+offset)*(z+offset)-d)<tolerance){
                        out[0]=x;out[1]=y;out[2]=z;
                        ++counts[i];
                    }
                    if(lo==hi)break;
                }
            }
        }
    }
}

extern "C" int cloud(int n, const double* periods, const double* G, int mx, int my,
                 double radius, double width, int capacity, double* out) {
    // Enumerate the slab between concentric ellipsoids, intersecting
    // each (x,y) column with a pair of intervals in the third axis.
    int count=0;
    double f=G[2]/G[8], g=G[5]/G[8];
    double h=G[0]-f*G[2], k=G[1]-f*G[5], r=G[4]-g*G[5];
    for(int i=0;i<n;++i){
        auto p=periods+3*i;
        for (int a=-mx;a<=mx;++a){
            double x=a+p[0], t=radius*radius-h*x*x;
            for(int b=-my;b<=my;++b) {
                double y=b+p[1], d=t-y*(2*k*x+r*y);
                if(d < -width)continue;
                double offset=f*x+g*y+p[2];
                double outer=std::sqrt((d+width)/G[8]);
                double inner=std::sqrt(std::max(0.,d-width)/G[8]);
                for(int j=0;j<2;++j){
                    double lo=(j?inner:-outer)-offset, hi=(j?outer:-inner)-offset;
                    for(int c=int(std::ceil(lo));c<hi;++c){
                        if(count>=capacity)return -1;
                        out[count*3]=x;
                        out[count*3+1]=y;
                        out[count*3+2]=c+p[2];
                        ++count;
                    }
                }
            }
        }
    }
    return count;
}
