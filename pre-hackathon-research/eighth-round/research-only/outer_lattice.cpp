// Enclose every farther node of the same centred source lattice.
// Every detector square can use any probability distribution over its area.
#include "continuous_area.cpp"
namespace {
constexpr int EXTENT=128;
constexpr int N=2*EXTENT;
constexpr int N2=N*N;
I restricted_angle(I z,I psi,I cap,bool hyperbolic) {
    I bound(-cap.h,cap.h);
    if(psi.l>0) {
        I ratio=z/psi;
        bound=I(max(bound.l,ratio.l),min(bound.h,ratio.h));
    }
    assert(bound.l<=bound.h);
    return {angle(bound.l,hyperbolic).l,angle(bound.h,hyperbolic).h};
}
I fraction(double x,double h) { return {x-h,x+h}; }
}
extern "C" void exterior(const double *params,const double *weights,int subdivisions,double *out,L *limits) {
    assert(std::fegetround()==FE_TONEAREST);
    assert(subdivisions>0 && subdivisions<=16 && (subdivisions&(subdivisions-1))==0);
    Lens z(params);
    I B=z.b0.grow((I(z.max_b)/1000000).h),G=z.g0.grow((I(z.max_g)/1000000).h);
    std::vector<double> local(N2);
    std::vector<int> active;
    int smallest=0,largest=0;
    for(int k=0;k<NP;k++) {
        int i=k/SIDE-85,j=k%SIDE-85;
        double w[2]={weights[4*k+1],weights[4*k+3]};
        if(w[0]<=0 && w[1]<=0) continue;
        double half=.5/subdivisions;
        for(int p=0;p<subdivisions;p++) for(int q=0;q<subdivisions;q++) {
            I y=z.pix*fraction(i-.5+(2*p+1)*half,half)-z.oy;
            I x=z.pix*fraction(j-.5+(2*q+1)*half,half)-z.ox;
            I dy=y-z.cy,dx=x-z.cx;
            I u=z.C*dx+z.H*dy,v=z.C*dy-z.H*dx;
            I psi=root(square(z.q)*square(u)+square(v)+z.eps);
            I du=z.fac*restricted_angle(z.f*u,psi,z.f/z.q,false);
            I dv=z.fac*restricted_angle(z.f*v,psi,z.f,true);
            I ax=z.C*du-z.H*dv,ay=z.H*du+z.C*dv;
            I X=z.node*(x-z.g2*dy-B*ax-G*dx)-.5;
            I Y=z.node*(y-z.g2*dx-B*ay+G*dy)-.5;
            int x0=int(floor(X.l)),x1=int(ceil(X.h)),y0=int(floor(Y.l)),y1=int(ceil(Y.h));
            smallest=min(smallest,min(x0,y0)); largest=max(largest,max(x1,y1));
            assert(smallest>=-EXTENT && largest<EXTENT);
            auto hat=[](I a,int k){return min(1.,max(0.,up(1-(a-k).low())));};
            for(int iy=y0;iy<=y1;iy++) {
                double ht=hat(Y,iy);
                for(int ix=x0;ix<=x1;ix++) {
                    if(ix>=-12 && ix<12 && iy>=-12 && iy<12) continue;
                    double top=min(1.,mul(ht,hat(X,ix)));
                    if(top<=0) continue;
                    int r=(iy+EXTENT)*N+(ix+EXTENT);
                    if(local[r]==0) active.push_back(r);
                    local[r]=max(local[r],top);
                }
            }
        }
        for(int r:active) {
            for(int t=0;t<2;t++) if(w[t]>0)
                out[t*N2+r]=add(out[t*N2+r],mul(w[t],local[r]));
            local[r]=0;
        }
        active.clear();
    }
    limits[0]=smallest;
    limits[1]=largest;
}
