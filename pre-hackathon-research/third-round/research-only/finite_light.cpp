// Pre-event research. Compile only with strict floating point and no fused contractions.
// The stored model freezes the six binary64 affine coefficients before the range test.
#include <cmath>
#include <algorithm>
#include <cassert>
#include <cstdint>
using namespace std;
using I=int64_t;
using Z=__int128;
constexpr I Q=I(1)<<28, W=10000000000LL, S=171, K=71, L=S*S;
struct Range {I low,high;};
I floor_div(Z p, I q){return (p>=0 ? p/q : -((-p+q-1)/q));}
Range axis(double origin,double defl,double shear,I radius){
    // Axis is 14.5 + 115/6 * (origin + b*defl + gamma*shear).
    const I B=1200000,G=-178000;
    const I grid=1000000;
    I ld=0,ud=0;
    auto term=[&](double x,I lo,I hi) {
        assert(isfinite(x) && fabs(x)<16);
        I a=I(floor(Q*x)),b=I(ceil(Q*x));
        ld+=min({a*lo,b*lo,a*hi,b*hi});
        ud+=max({a*lo,b*lo,a*hi,b*hi});
    };
    term(origin,grid,grid);term(defl,B-radius,B+radius);term(shear,G-radius,G+radius);
    return {29*Q/2+floor_div(Z(115)*ld,6*grid),29*Q/2-floor_div(Z(-115)*ud,6*grid)};
}
Range hat(const Range a,int k) {
    I x=k*Q;
    return {max(I(0),Q-max(abs(a.low-x),abs(a.high-x))),max(I(0),Q-max({I(0),a.low-x,x-a.high}))};
}
extern "C" void render(int n,I radius, const double *p,const I *amps,I *low,I *high,double *nominal){
    assert(radius>=0 && radius<=1000 && n>0 && n<=128);
    const auto [cy,cx,g2,oy,ox,q,f,c,s,norm]=*reinterpret_cast<const double(*)[10]>(p);
    for (int idx=0;idx<L;idx++){
        int i=idx/S-85,j=idx%S-85;
        Z lower=0,upper=0;
        for(int row=0;row<n;row++)for(int col=0;col<n;col++){
            double x=(j+(col+.5)/n-.5)*.06-ox,y=(i+(row+.5)/n-.5)*.06-oy;
            double dx=x-cx,dy=y-cy,u=c*dx+s*dy,v=c*dy-s*dx;
            double den=sqrt(q*q*u*u+v*v+1e-8);
            double ax=norm*atan(f*u/den),ay=norm*atanh(f*v/den);
            double a=y-g2*dx,d=-c*ay-s*ax,e=x-g2*dy,h=-c*ax+s*ay;
            Range Y=axis(a,d,dy,radius),X=axis(e,h,-dx,radius);
            // Include every hat whose support intersects the interval.
            for(int iy=int(max(I(0),floor_div(Y.low,Q)));iy<=min(I(29),floor_div(Y.high,Q)+1);iy++)
            for(int ix=int(max(I(0),floor_div(X.low,Q)));ix<=min(I(29),floor_div(X.high,Q)+1);ix++){
                I brightness=amps[30*iy+ix];
                if(!brightness)continue;
                Range wy=hat(Y,iy),wx=hat(X,ix);
                lower+=Z(brightness)*wy.low*wx.low;
                upper+=Z(brightness)*wy.high*wx.high;
            }
            // Additional point diagnostics. These do not enter the range proof.
            for(int z=0;z<2;z++){
                if(z==1 && n>16)continue;
                double b=z?.40356:1.2,g=z?-.1778:-.178;
                double r=14.5+(a+b*d+g*dy)*115/6,t=14.5+(e+b*h-g*dx)*115/6;
                int f0=int(floor(r)),f1=int(floor(t));
                for(int iy=max(0,f0);iy<=min(29,f0+1);iy++)
                for(int ix=max(0,f1);ix<=min(29,f1+1);ix++){
                    double weight=(1-abs(iy-r))*(1-abs(ix-t));
                    for(int m=0;m<(n>=32?1:6);m++)if((m==4)==bool(z))
                        nominal[m*L+idx]+=weight*amps[914*m+30*iy+ix]/W;
                }
            }
        }
        // All pre-convolution entries have units of 1/Q.
        Z unit=Z(Q)*n*n*W;
        low[idx]=I(lower/unit);
        high[idx]=I((upper+unit-1)/unit);
        for(int m=0;m<6;m++)nominal[m*L+idx]/=n*n;
    }
}
extern "C" void convolve(const I *lo,const I *hi,const I *kl,const I *kh,const I *centres,I npix,I *res){
    for (int i=0;i<npix;i++){
        Z a=0,b=0;
        int j=int(centres[i]);
        for(int k=0;k<K*K;k++){
            int at=j+(35-k/K)*S+35-k%K;
            assert(at>=0 && at<L && 0<=lo[at] && lo[at]<=hi[at] && hi[at]<33*Q);
            a+=Z(kl[k])*(kl[k]<0?hi[at]:lo[at]);
            b+=Z(kh[k])*(kh[k]<0?lo[at]:hi[at]);
        }
        // Normalized kernel limits have units of 2^-40. Keep 28 fractional bits.
        res[i]=floor_div(a,I(1)<<40);
        res[npix+i]=-floor_div(-b,I(1)<<40);
    }
}
