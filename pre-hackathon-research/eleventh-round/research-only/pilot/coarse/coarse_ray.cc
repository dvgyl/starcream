// Numerical proposal only. The interval replay checks every detector pixel.
#include <cmath>
#include <algorithm>
#include <cassert>
using namespace std;
extern "C" void proposal(int n,double b,double g,double sy,double sx,double scale,double *image) {
    const double e=hypot(.128,-.253),q=(1-e)/(1+e),f=sqrt(1-q*q);
    const double phi=atan2(.128,-.253)/2,C=cos(phi),H=sin(phi),k=2*q/((1+q)*f);
    const double g2=.02095511620674982;
    for(int row=-30;row<=30;row++) for(int col=-30;col<=30;col++) {
        int pos=(row+30)*61+col+30;
        for(int a=0;a<n;a++) for(int d=0;d<n;d++) {
            double y=.06*(row+(a+.5)/n-.5)+.0320002439118;
            double x=.06*(col+(d+.5)/n-.5)+.01593327260276;
            double dy=y+.029,dx=x-.08;
            double u=C*dx+H*dy,v=C*dy-H*dx,psi=sqrt(q*q*u*u+v*v+1e-8);
            double du=k*atan(f*u/psi),dv=k*atanh(f*v/psi);
            double Y=8.5-sy+(y-g2*dx+g*dy-b*(H*du+C*dv))*scale;
            double X=8.5-sx+(x-g2*dy-g*dx-b*(C*du-H*dv))*scale;
            if(X<=-1 || X>=18 || Y<=-1 || Y>=18) continue;
            int y0=floor(Y),x0=floor(X);
            for(int i=max(0,y0);i<=min(17,y0+1);i++) for(int j=max(0,x0);j<=min(17,x0+1);j++)
                image[(i*18+j)*61*61+pos]+=(1-abs(Y-i))*(1-abs(X-j))/(n*n);
        }
    }
}
