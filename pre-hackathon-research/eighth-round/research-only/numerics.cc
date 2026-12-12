// Floating-point trial matrices. A candidate needs a separate integer check.
#include <algorithm>
#include <cmath>
#include <cassert>
#include <cstdint>
using namespace std;
extern "C" void build(int n,int k,int h,const double *params,const int *nodes,double *out) {
    const double e=hypot(.128,-.253),phi=atan2(.128,-.253)/2;
    const double q=(1-e)/(1+e), f=sqrt(1-q*q), C=cos(phi), S=sin(phi), N=2*q/((1+q)*f);
    const double g2=.02095511620674982;
    const double weight=1./(n*n);
    int lookup[900];
    for(auto &v:lookup)v=-1;
    for(int p=0;p<h;p++){assert(nodes[p]>=0&&nodes[p]<900);lookup[nodes[p]]=p;}
    for(int i=-85;i<=85;i++)for(int j=-85;j<=85;j++){
        int pixel=(i+85)*171+j+85;
        for(int t=0;t<n;t++)for(int s=0;s<n;s++){
            double y=.06*(i+((t+.5)/n-.5))+.0320002439118;
            double x=.06*(j+((s+.5)/n-.5))+.01593327260276;
            double dy=y+.029,dx=x-.080;
            double u=C*dx+S*dy, v=C*dy-S*dx;
            double den=sqrt(q*q*u*u+v*v+1e-8);
            double ax=N*atan(f*u/den), ay=N*atanh(f*v/den);
            double Y0=y-g2*dx, X0=x-g2*dy;
            double Yb=-C*ay-S*ax,Xb=-C*ax+S*ay;
            for(int z=0;z<k;z++){
                double b=params[z*2],g=params[z*2+1];
                double Y=14.5+115./6*(Y0+b*Yb+g*dy);
                double X=14.5+115./6*(X0+b*Xb-g*dx);
                if(Y<=-1 || X<=-1 || Y>=30 || X>=30)continue;
                int yi=int(floor(Y)), xi=int(floor(X));
                for(int a=yi;a<=yi+1;a++)for(int l=xi;l<=xi+1;l++){
                    if(a<0 || a>=30 || l<0 || l>=30)continue;
                    int index=lookup[a*30+l];
                    if(index<0)continue;
                    out[(z*h+index)*171*171+pixel]+=(1-abs(Y-a))*(1-abs(X-l))*weight;
                }
            }
        }
    }
}
