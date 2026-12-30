// Per-frame normal equations for the overlapping microlens images.
// Each grid site contributes only to a 32 by 32 patch.
#include <cmath>
#include <vector>
#include <algorithm>

namespace {
constexpr int width=248, height=234, nx=16, ny=15, n=nx*ny;
constexpr int tile=32, vars=8;
constexpr double inv2=1./(1.42*1.42);
struct Site {
    int i;
    double d[vars];
};
struct Sample {
    int count;
    Site site[9];
    double signal;
};
}

extern "C" double normal(const double* parameters,const double* data,double* rhs,double* blocks){
    std::vector<Sample> frame(width*height);
    for(int i=0;i<n;++i){
        int y0=(i/nx)*14+3, x0=(i%nx)*14+3;
        const double* p=parameters+i*vars;
        double grad[tile*tile][vars]={};
        double light[tile*tile]={};
        for(int k=0;k<6;k++){
            double c=std::cos(k*std::acos(-1.)/3), s=std::sin(k*std::acos(-1.)/3);
            double dx=15.5+p[0]+p[2]*c-p[3]*s,dy=15.5+p[1]+p[2]*s+p[3]*c;
            double sign=k<3?1.:-1., v=p[4]+sign*p[5+k%3];
            double fx[tile],fy[tile];
            for(int j=0;j<tile;j++){
                fx[j]=std::exp(-.5*inv2*(j-dx)*(j-dx));
                fy[j]=std::exp(-.5*inv2*(j-dy)*(j-dy));
            }
            for(int y=0;y<tile;y++)for(int x=0;x<tile;x++){
                double value=fx[x]*fy[y], vx=value*v*inv2*(x-dx), vy=value*v*inv2*(y-dy);
                double* g=grad[y*tile+x];
                g[0]+=vx;g[1]+=vy;g[2]+=c*vx+s*vy;g[3]+=c*vy-s*vx;
                g[4]+=value;g[5+k%3]+=sign*value;
                light[y*tile+x]+=value*v;
            }
        }
        for(int y=0;y<tile;y++)for(int x=0;x<tile;x++){
            int index=y*tile+x;
            auto& pixel=frame[(y+y0)*width+x+x0];
            pixel.signal+=light[index];
            if(grad[index][4]<1e-7)continue;
            auto& j=pixel.site[pixel.count++];
            j.i=i;
            std::copy(grad[index],grad[index]+vars,j.d);
        }
    }
    double peak=0;
    for(int r=0;r<width*height;r++){
        auto& pt=frame[r];
        double e=data[r]-pt.signal;
        peak=std::max(peak,std::abs(e));
        for(int i=0;i<pt.count;i++){
            auto& a=pt.site[i];
            for(int k=0;k<vars;k++)rhs[vars*a.i+k]+=e*a.d[k];
            for(int j=0;j<=i;j++){
                auto& b=pt.site[j];
                int m=(a.i/nx-b.i/nx)*5+2+(a.i%nx-b.i%nx);
                double* d=blocks+(a.i*15+m)*vars*vars;
                for(int k=0;k<vars;k++)for(int l=0;l<vars;l++)d[k*vars+l]+=a.d[k]*b.d[l];
            }
        }
    }
    return peak;
}
