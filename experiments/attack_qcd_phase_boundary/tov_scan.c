/* Exploratory TOV and quadrupolar tide integration in enthalpy. */
#include <math.h>
#include <stddef.h>

typedef struct { double x, z, y; } State;
typedef struct { double lo, hi, e_lo, b; } Layer;

static State plus(State a, State b, double h) {
    return (State){a.x+h*b.x, a.z+h*b.z, a.y+h*b.y};
}

static State rate(State s, double p, double e, double b) {
    double d = 1-2*s.z, v = s.z+s.x*p, f = d/v;
    double tide = -s.y*s.y + (6-s.y*(1-s.x*(e-p))-s.x*(5*e+9*p+(e+p)*b))/d
                  +4*(v/d)*(v/d);
    return (State){2*s.x*f,(s.x*e-s.z)*f,tide*f};
}

static double at_p(Layer a, double dh) {
    return a.lo+(a.e_lo+a.lo)*expm1((1+a.b)*dh)/(1+a.b);
}

static State eval(State s, Layer a, double p) {
    return rate(s,p,a.e_lo+a.b*(p-a.lo),a.b);
}

/* Pressures and energy densities use units of 200 MeV/fm^3. */
int surface(const Layer *a, int n, double pc, double hmax, double relative, double *out) {
    int i=0;
    while(i+1<n && a[i].hi<pc) ++i;
    if (pc<=a[i].lo || pc>a[i].hi) return 1;
    double ec=a[i].e_lo+a[i].b*(pc-a[i].lo);
    double H=log1p((pc-a[i].lo)*(1+a[i].b)/(a[i].e_lo+a[i].lo))/(1+a[i].b);
    double depth=fmin(1.e-8,0.05*H);
    double x=2*depth/(ec/3+pc);
    State s={x,x*ec/3,2+x*(-ec/3-11*pc-a[i].b*(ec+pc))/7};
    H-=depth;
    for (;i>=0;--i) {
        Layer l=a[i];
        while (H>0) {
            double h=fmin(H, fmin(hmax,relative*depth));
            /* Resolve the rapid change of d epsilon/dh in the outer layers. */
            h=fmin(h,0.55/(1+l.b));
            double ph=at_p(l,H), pm=at_p(l,H-0.5*h), pl=at_p(l,H-h);
            State k1=eval(s,l,ph), k2=eval(plus(s,k1,0.5*h),l,pm);
            State k3=eval(plus(s,k2,0.5*h),l,pm), k4=eval(plus(s,k3,h),l,pl);
            s=plus(s,k1,h/6); s=plus(s,k2,h/3); s=plus(s,k3,h/3); s=plus(s,k4,h/6);
            depth+=h;
            H-=h;
        }
        double next_e=0;
        if (i>0) {
            Layer lower=a[i-1];
            next_e=lower.e_lo+lower.b*(lower.hi-lower.lo);
            H=log1p((lower.hi-lower.lo)*(1+lower.b)/(lower.e_lo+lower.lo))/(1+lower.b);
        }
        s.y-=s.x*(l.e_lo-next_e)/(s.z+s.x*l.lo);
    }
    if (!isfinite(s.y) || !(s.x>0 && s.z>0 && s.z<0.5)) return 2;
    out[0]=s.x;out[1]=s.z;out[2]=s.y;
    return 0;
}
