// Exhaustive Stokes propagation, keeping only triples in the given survey.
#include <cstdint>
#include <cstdio>
#include <vector>

struct Entry {
    long long key = -1;
    int id = 0;
};
constexpr int mask = (1<<20)-1;
std::vector<Entry> table(mask+1);
Entry& slot(long long key) {
    int i=(uint64_t(key)*11400714819323198485ULL)>>(64-20);
    while(table[i].key!=-1 && table[i].key!=key) i=(i+1)&mask;
    return table[i];
}
extern "C" int scan(int m,const long long* keys,const double* y,const double* h,int* out,int limit) {
    constexpr int n=1<<13;
    int count=0;
    if(m<1 || m>mask/2) return -1;
    for(int i=0;i<m;++i) slot(keys[i])={keys[i],i};
    for(int b=0;b<n;++b) {
        const double* a=h+b*9;
        for(int j=0;j<n;++j) {
            const double* p=y+3*j;
            long long key=0;
            for(int k=0;k<9;k+=3){
                double s=a[k]*p[0]+a[k+1]*p[1]+a[k+2]*p[2];
                key=key*8192+static_cast<int>((1.+s)*4095.5+0.5);
            }
            const Entry& row=slot(key);
            if(row.key==key){
                if(count>=limit) return -1;
                out[2*count]=row.id;
                out[2*count+1]=b*n+j;
                ++count;
            }
        }
    }
    return count;
}
