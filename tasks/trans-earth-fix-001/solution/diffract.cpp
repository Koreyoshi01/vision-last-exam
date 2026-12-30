// Search for a clocked diffraction train via the recurrence in horizontal coordinates.
#include <cmath>
#include <vector>
#include <algorithm>
namespace {
inline double wrap(double x){return x-1080.*std::nearbyint(x/1080.);}
}
extern "C" int comb(int n, const double* x, int* list,int capacity,double tolerance){
    int found=0;
    std::vector<double> d(n*n);
    for(int i=0;i<n;++i)for(int j=0;j<n;++j)d[i*n+j]=wrap(x[j]-x[i]);
    std::vector<std::vector<int>> edges(n);
    for (int i=0;i<n;++i) for (int j=0;j<n;++j)
        if (i!=j && d[i*n+j]>-199.01 && d[i*n+j]<362.01) edges[i].push_back(j);
    std::vector<int> order(n);
    for(int i=0;i<n;++i)order[i]=i;
    std::sort(order.begin(),order.end(),[&](int i,int j){return x[i]<x[j];});
    for(int i=0;i<n;++i)
    for(int j:edges[i])
    for(int k:edges[j])if(k!=i){
        double r=d[j*n+k]-d[i*n+j];
        if(std::abs(r)<24 || std::abs(r)>501)continue;
        for(int l:edges[k])if(l!=i&&l!=j){
            double s=d[k*n+l]-d[j*n+k];
            if(std::abs(s)<24 || std::abs(s)>501)continue;
            for(int m:edges[l])if(m!=i&&m!=j&&m!=k){
                double t=d[l*n+m]-d[k*n+l];
                if(std::abs(t)<24 || std::abs(t)>501)continue;
                double alpha=(t+r)/s;
                if(std::abs(alpha)<.2 || std::abs(alpha)>1.58)continue;
                double dx=(d[i*n+j]+d[k*n+l]-alpha*d[j*n+k])/(2-alpha);
                if(dx<50.99||dx>112.01)continue;
                // The first differences, centered on dx, form a sinusoid.
                // Its amplitude is sqrt(2-alpha) times the scan amplitude.
                double a0=d[i*n+j]-dx, a1=d[j*n+k]-dx;
                double power=(a0*a0+a1*a1-alpha*a0*a1)/((1-.25*alpha*alpha)*(2-alpha));
                if(power<64.*64.||power>126.*126.) continue;
                double predicted=wrap(x[m]+d[l*n+m]+alpha*t-s);
                auto a=std::lower_bound(order.begin(),order.end(),predicted-tolerance,[&](int a,double b){return x[a]<b;});
                for(;a!=order.end()&&x[*a]<=predicted+tolerance;++a){
                    int z=*a;
                    if(z==i||z==j||z==k||z==l||z==m) continue;
                    if(found>=capacity)return -1;
                    for(int h:{i,j,k,l,m,z}) *list++=h;
                    ++found;
                }
            }
        }
    }
    return found;
}
