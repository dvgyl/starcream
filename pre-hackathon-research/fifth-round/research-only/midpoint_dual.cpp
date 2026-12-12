// Exact real lens on seven regular midpoint grids. Both projections use
// the same spatial evaluations and different lens parameter rectangles.
#include "continuous_area.cpp"

namespace {
constexpr int HATS=784, LEVELS=7, BOXES=2;
struct PointTent {
    I mean;
    int slope[BOXES];
};
struct Coordinate {
    I a,b,g;
    double radius[BOXES];
    int first,last;
    Coordinate(I A,I B,I G,const L *limits):a(A),b(B),g(G) {
        for(int t=0;t<BOXES;t++)
            radius[t]=add(mul(b.top(),limits[2*t]),mul(g.top(),limits[2*t+1]));
        assert(radius[0]>=radius[1]);
        I e=a.grow(radius[0]);
        first=int(max(0.,min(28.,floor(e.l))));
        last=int(max(-1.,min(27.,ceil(e.h))));
    }
    PointTent tent(int k) const {
        I d=a-k;
        PointTent t;
        t.mean=I(max(0.,down(1-d.top())),min(1.,max(0.,up(1-d.low()))));
        assert(t.mean.l<=t.mean.h);
        for(int j=0;j<BOXES;j++) {
            // Include a fixed zero branch if the entire interval is dark.
            double r=radius[j];
            if(d.low()>=add(1,r)) t.slope[j]=2;
            else if(d.low()>=r && add(d.top(),r)<=1) t.slope[j]=d.l>=0 ? -1 : 1;
            else t.slope[j]=0;
        }
        return t;
    }
    bool outside(double spread) const {
        I interval=a.grow(add(radius[0],spread));
        return interval.h<=-1 || interval.l>=28;
    }
};
struct Projection {
    const Lens &z;
    const L *limits;
    const I bmax,shear,rt2;
    std::vector<Proof> local,total;
    I w[BOXES];
    L visited[8]={},omitted[8]={};
    Projection(const Lens &lens,const L *bounds):
        z(lens),limits(bounds),bmax(z.b0.top()+I(z.max_b)/1000000),
        shear(z.g0.top()+I(z.max_g)/1000000+z.g2.top()),rt2(root(2)),
        local(BOXES*LEVELS*HATS),total(BOXES*LEVELS*HATS) {
        assert(z.max_b==bounds[0] && z.max_g==bounds[1]);
        assert(0<=bounds[2] && bounds[2]<=bounds[0] && 0<=bounds[3] && bounds[3]<=bounds[1]);
    }
    void record(const Coordinate &X,const Coordinate &Y,int level) {
        if(X.first>X.last || Y.first>Y.last) return;
        PointTent tx[28];
        for(int j=X.first;j<=X.last;j++) tx[j]=X.tent(j);
        double bb=mul(X.b.top(),Y.b.top());
        double bg=add(mul(X.b.top(),Y.g.top()),mul(X.g.top(),Y.b.top()));
        double gg=mul(X.g.top(),Y.g.top());
        for(int i=Y.first;i<=Y.last;i++) {
            PointTent y=Y.tent(i);
            for(int j=X.first;j<=X.last;j++) {
                PointTent &x=tx[j];
                I mean=x.mean*y.mean;
                for(int t=0;t<BOXES;t++) {
                    int sx=x.slope[t],sy=y.slope[t];
                    if(!w[t].top() || sx==2 || sy==2) continue;
                    int k=(t*LEVELS+level)*HATS+i*28+j;
                    Proof &s=local[k];
                    s.c=s.c+mean;
                    // A known branch gives an exact linear term. Otherwise
                    // the one-Lipschitz tent bounds the missing contribution.
                    if(sx) {
                        s.b=s.b+(sx*y.mean)*X.b;
                        s.g=s.g+(sx*y.mean)*X.g;
                    } else {
                        s.eb=add(s.eb,mul(y.mean.h,X.b.top()));
                        s.eg=add(s.eg,mul(y.mean.h,X.g.top()));
                    }
                    if(sy) {
                        s.b=s.b+(sy*x.mean)*Y.b;
                        s.g=s.g+(sy*x.mean)*Y.g;
                    } else {
                        s.eb=add(s.eb,mul(x.mean.h,Y.b.top()));
                        s.eg=add(s.eg,mul(x.mean.h,Y.g.top()));
                    }
                    s.bb=add(s.bb,bb); s.bg=add(s.bg,bg); s.gg=add(s.gg,gg);
                }
            }
        }
    }
    void visit(double yi,double xi,double d,int depth) {
        ++visited[depth];
        I y=z.pix*yi-z.oy,x=z.pix*xi-z.ox,dy=y-z.cy,dx=x-z.cx;
        I u=z.C*dx+z.H*dy,v=z.C*dy-z.H*dx;
        I psi=root(square(z.q)*square(u)+square(v)+z.eps);
        assert(psi.l>0);
        I du=z.fac*angle(z.f*u/psi,false),dv=z.fac*angle(z.f*v/psi,true);
        I ax=z.C*du-z.H*dv,ay=z.H*du+z.C*dv;
        I sx=13.5+z.node*(x-z.g2*dy-z.b0*ax-z.g0*dx);
        I sy=13.5+z.node*(y-z.g2*dx-z.b0*ay+z.g0*dy);
        I unit=z.node/1000000;
        Coordinate X(sx,-unit*ax,-unit*dx,limits),Y(sy,-unit*ay,unit*dy,limits);
        if(depth) record(X,Y,depth-1);
        if(depth==7) return;
        I radius=rt2*z.pix*d;
        double p=(psi-radius).l;
        if(p>0) {
            double r=(radius*z.node*(1+shear+bmax*rt2*z.c/p)).h;
            if(X.outside(r) || Y.outside(r)) {
                ++omitted[depth];
                return;
            }
        }
        double h=d/2;
        visit(yi-h,xi-h,h,depth+1); visit(yi-h,xi+h,h,depth+1);
        visit(yi+h,xi-h,h,depth+1); visit(yi+h,xi+h,h,depth+1);
    }
    void pixel(int i,int j,const double *wt) {
        w[0]=load(wt); w[1]=load(wt+2);
        if(!w[0].top() && !w[1].top()) return;
        visit(i,j,.5,0);
        for(int t=0;t<BOXES;t++) if(w[t].top()) for(int l=0;l<LEVELS;l++) {
            I weight=w[t]*std::ldexp(1.,-2*(l+1));
            int a=(t*LEVELS+l)*HATS;
            for(int k=a;k<a+HATS;k++) {
                if(local[k].c.h==0) continue;
                total[k].accumulate(local[k],weight);
                local[k]=Proof();
            }
        }
    }
};
}

extern "C" void grid_projections(const double *params,const L *limits,const double *weights,
                                  double *out,L *counts) {
    assert(std::fegetround()==FE_TONEAREST);
    Lens lens(params);
    Projection test(lens,limits);
    for(int k=0;k<NP;k++) {
        test.pixel(k/SIDE-85,k%SIDE-85,weights+4*k);
        if(k%3420==0) std::fprintf(stderr,"Row %d of 171. Evaluated %lld fine rays.\n",
                                   k/SIDE+1,(long long)test.visited[7]);
    }
    for(int k=0;k<8;k++) {
        counts[k]=test.visited[k];
        counts[k+8]=test.omitted[k];
    }
    for(int k=0;k<BOXES*LEVELS*HATS;k++) test.total[k].store(out+11*k);
}
