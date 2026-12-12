// Pre-event optical research. All grid coordinates below refer to the 30-node frame.
// The 28-node frame uses rows and columns 1 through 28.
#include <algorithm>
#include <array>
#include <cassert>
#include <cfenv>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <limits>
#include <vector>
using std::abs;
using std::max;
using std::min;
using std::sqrt;
using L = int64_t;
static_assert(std::numeric_limits<double>::is_iec559 && std::numeric_limits<double>::digits==53);

namespace {
constexpr int SIDE=171, NP=SIDE*SIDE, NROWS=6680;
constexpr double W=10000000000.;
double up(double x) { return x + (abs(x)*0x1p-50+1e-290); }
double down(double x) { return x - (abs(x)*0x1p-50+1e-290); }
double add(double a,double b) { return up(a+b); }
double mul(double a,double b) { return up(a*b); }
struct I {
    double l,h;
    I(double a=0):l(a),h(a){}
    I(double a,double b):l(a),h(b){}
    double top() const { return max(-l,h); }
    double low() const { return max(0.,max(l,-h)); }
    I grow(double e) const { return {down(l-e), up(h+e)}; }
};
I operator+(I a,I b) { return {down(a.l+b.l),up(a.h+b.h)}; }
I operator-(I a,I b) { return {down(a.l-b.h),up(a.h-b.l)}; }
I operator-(I a) { return {-a.h,-a.l}; }
I operator*(I a,I b) {
    double x=a.l*b.l, y=a.l*b.h, z=a.h*b.l, u=a.h*b.h;
    return {down(min(min(x,y),min(z,u))), up(max(max(x,y),max(z,u)))};
}
I operator/(I a,I b) {
    assert(b.l>0);
    return a*I(down(1/b.h),up(1/b.l));
}
I square(I a) { return {max(0.,down(a.low()*a.low())),mul(a.top(),a.top())}; }
I root(I a) { assert(a.h>=0); return {max(0.,down(sqrt(max(0.,a.l)))),up(sqrt(a.h))}; }
I hull(I a,I b) { return {min(a.l,b.l),max(a.h,b.h)}; }
I load(const double *p) { assert(p[0]<=p[1]); return {p[0],p[1]}; }

// Bound atan and atanh by their half-angle series. The remainder after
// degree 53 is below 1e-14 on |t| <= 0.56.
I angle(I x,bool hyperbolic) {
    auto half=[&](I u) {
        I q=square(u);
        return u/(1+root(hyperbolic ? 1-q : 1+q));
    };
    I t(half(x.l).l,half(x.h).h);
    assert(t.top()<.5599);
    I z=hyperbolic ? square(t) : -square(t);
    I s=I(1)/53;
    for(int k=51;k>=1;k-=2) s=I(1)/k+z*s;
    return (2*t*s).grow(1e-14);
}

// Mean positive part of a + bU + cV for independent uniform U,V on [-1,1].
// If a branch boundary is uncertain, take the hull of all possible branches.
I hinge_point(double a,double b,double c) {
    double M=max(b,c), m=min(b,c), d=abs(a);
    I base=max(0.,a);
    if(M<1e-12) return base.grow(2e-12);
    I delta=I(M)-d;
    if(delta.h < -m) return base;
    if(m<1e-12) {
        I q=delta;
        q.l=max(0.,q.l); q.h=max(0.,q.h);
        return (base+square(q)/(4*I(M))).grow(1e-12);
    }
    auto middle=[&](){ return (square(delta)+square(m)/3)/(4*I(M)); };
    if(delta.l>=m) return base+middle();
    I v=delta+m;
    I s=square(v)*v/(24*I(M)*m);
    if(delta.h>=m) s=hull(s,middle());
    if(delta.l<=-m) s=hull(s,I(0));
    return base+s;
}
I hinge(I a,I b,I c) {
    return {hinge_point(a.l,b.low(),c.low()).l,hinge_point(a.h,b.top(),c.top()).h};
}
struct Tent {
    I mean;
    double peak;
    int nominal, linear;
};
struct Axis {
    I a, u, v, b, g;
    double spatial_b, spatial_g, rem, dev, radius;
    int first, last;
    Axis(I c,I U,I V,I B,I G,double eb,double eg,double r,double max_b,double max_g):
        a(c),u(U),v(V),b(B),g(G),spatial_b(eb),spatial_g(eg),rem(r) {
        dev=add(u.top(),v.top());
        radius=add(dev,add(mul(max_b,add(b.top(),eb)),mul(max_g,add(g.top(),eg))));
        double all=add(radius,r);
        first=int(max(0.,min(30.,floor(down(a.l-all)))));
        last=int(min(29.,max(-1.,ceil(up(a.h+all)))));
    }
    Tent tent(int k) const {
        I d=a-k;
        double peak=min(1.,max(0.,add(up(1-d.low()),add(radius,rem))));
        if(peak==0) return {I(0),0,0,0};
        auto branch=[&](double r){
            return d.low()>=r && add(d.top(),r)<=1 ? (d.l>=0 ? -1 : 1) : 0;
        };
        int s=branch(dev), l=branch(radius);
        I mean;
        if(s) mean=1+s*d;
        else if(d.low()>=add(1,dev)) mean=I(0);
        else mean=hinge(d+1,u,v)-2*hinge(d,u,v)+hinge(d-1,u,v);
        mean.l=max(0.,mean.l);
        mean.h=min(peak,mean.h);
        assert(mean.l<=mean.h);
        return {mean,peak,s,l};
    }
};
struct Proof {
    I c,b,g;
    double eb=0,eg=0,bb=0,bg=0,gg=0;
    void accumulate(const Proof &p,I w) {
        c=c+w*p.c; b=b+w*p.b; g=g+w*p.g;
        double a=w.top();
        eb=add(eb,mul(a,p.eb)); eg=add(eg,mul(a,p.eg));
        bb=add(bb,mul(a,p.bb)); bg=add(bg,mul(a,p.bg)); gg=add(gg,mul(a,p.gg));
    }
    void store(double *p) const {
        double arr[]={c.l,c.h,b.l,b.h,g.l,g.h,eb,eg,bb,bg,gg};
        for(int j=0;j<11;++j) {
            assert(std::isfinite(arr[j]));
            p[j]=arr[j];
        }
    }
};
struct Product {
    const Axis &x,&y;
    I cross;
    double cov,rem;
    Product(const Axis &X,const Axis &Y):x(X),y(Y) {
        cross=(x.u*y.u+x.v*y.v)/3;
        cov=(root((square(x.u)+square(x.v))*(square(y.u)+square(y.v)))/3).h;
        rem=up(x.rem/3);
    }
    Proof term(const Tent &tx,const Tent &ty) const {
        Proof p;
        I m=tx.mean*ty.mean;
        I v=tx.nominal && ty.nominal ? m+(tx.nominal*ty.nominal)*cross : m.grow(cov);
        v.l=max(0.,v.l);
        v.h=min({v.h,tx.mean.h,ty.mean.h,mul(tx.peak,ty.peak)});
        assert(v.l<=v.h);
        p.c=v.grow(mul(rem,add(tx.peak,ty.peak)));
        I ax=tx.linear*ty.mean, ay=ty.linear*tx.mean;
        p.b=ax*x.b+ay*y.b;
        p.g=ax*x.g+ay*y.g;
        double dx=tx.linear ? 0. : ty.mean.h, dy=ty.linear ? 0. : tx.mean.h;
        auto error=[&](double sx,double sy,double bx,double by){
            double spatial=mul(.5,add(mul(sx,ty.peak),mul(sy,tx.peak)));
            return add(spatial,add(mul(dx,bx),mul(dy,by)));
        };
        p.eb=error(x.spatial_b,y.spatial_b,x.b.top(),y.b.top());
        p.eg=error(x.spatial_g,y.spatial_g,x.g.top(),y.g.top());
        p.bb=mul(x.b.top(),y.b.top());
        p.bg=add(mul(x.b.top(),y.g.top()),mul(x.g.top(),y.b.top()));
        p.gg=mul(x.g.top(),y.g.top());
        return p;
    }
};
struct Lens {
    I cy,cx,oy,ox,g2;
    I eps=I(0.,up(1./100000000)), pix=I(3)/50, node=I(115)/6, b0,g0;
    double max_b,max_g,curvature;
    I e=root(square(I(128)/1000)+square(I(253)/1000)), q=(1-e)/(1+e), f=root(1-square(q));
    I C=root((1-I(253)/1000/e)/2), H=root((1+I(253)/1000/e)/2);
    I c=2*q/(1+q), fac=c/f, eps2=eps/square(q);
    Lens(const double *a):cy(load(a)),cx(load(a+2)),oy(load(a+4)),ox(load(a+6)),g2(load(a+8)),
             b0(load(a+10)),g0(load(a+12)),max_b(a[14]),max_g(a[15]),curvature(a[16]) {
        assert(max_b>=0 && max_g>=0 && max_b<=20000 && max_g<=20000);
        assert((3*root(2)*c*(b0.top()+I(max_b)/1000000)*node).h<curvature);
    }
};
struct Renderer {
    const Lens &z;
    const L *amp;
    double factor;
    bool testfit;
    std::vector<int> occupied;
    Proof dual[2][784], local[900], fit;
    I w[2];
    double target;
    uint64_t cells[20]={}, saved[20]={}, skipped[20]={}, coarse=0;
    bool origin=false, corner=false;
    double diag[4]={1e10,-1e10,1e10,-1e10};
    Renderer(const Lens &l,const L *a,double f,bool solve):z(l),amp(a),factor(f),testfit(solve) {
        if(testfit) for(int k=0;k<900;k++) if(amp[k]) occupied.push_back(k);
    }
    void split(double yi,double xi,double d,int depth) {
        double t=d/2;
        cell(yi-t,xi-t,t,depth+1); cell(yi-t,xi+t,t,depth+1);
        cell(yi+t,xi-t,t,depth+1); cell(yi+t,xi+t,t,depth+1);
    }
    void cell(double yi,double xi,double d,int depth) {
        ++cells[depth];
        I h=z.pix*d, y=z.pix*yi-z.oy, x=z.pix*xi-z.ox, dy=y-z.cy,dx=x-z.cx;
        I u=z.C*dx+z.H*dy, v=z.C*dy-z.H*dx;
        I uu=square(u),vv=square(v),psi=root(square(z.q)*uu+vv+z.eps);
        double minpsi=down(psi.l-mul(1.415,h.h));
        double rem=minpsi<=0 ? 3. : (z.curvature*square(h)/square(minpsi)).h;
        if(rem>2) {
            if(depth<13) { split(yi,xi,d,depth); return; }
            // This also covers the point where the zero-core map is undefined.
            // The assigned value there does not affect the integral.
            assert(origin);
            ++coarse;
            ++saved[depth];
            double area=4*d*d;
            Proof t;
            t.c=I(0.,1.);
            if(w[0].top() || w[1].top())
                for(int a=1;a<=28;a++) for(int b=1;b<=28;b++)
                    local[30*a+b].accumulate(t,area);
            for(int k:occupied) fit.accumulate(t,I(amp[k])/W*area);
            return;
        }
        I du=z.fac*angle(z.f*u/psi,false),dv=z.fac*angle(z.f*v/psi,true);
        I ax=z.C*du-z.H*dv, ay=z.H*du+z.C*dv;
        I sx=14.5+z.node*(x-z.g2*dy-z.b0*ax-z.g0*dx);
        I sy=14.5+z.node*(y-z.g2*dx-z.b0*ay+z.g0*dy);
        I D=z.c/psi, rr=uu+vv;
        I d11=D*(vv+z.eps)/(rr+z.eps),d12=-D*u*v/(rr+z.eps);
        I d21=-D*u*v/(rr+z.eps2),d22=D*(uu+z.eps2)/(rr+z.eps2);
        I U=z.C*d11-z.H*d21, V=z.C*d12-z.H*d22;
        I S=z.H*d11+z.C*d21, T=z.H*d12+z.C*d22;
        I dxx=z.C*U-z.H*V, dxy=z.H*U+z.C*V, dyx=z.C*S-z.H*T,dyy=z.H*S+z.C*T;
        I t=z.node*h, unit=z.node/1000000,wunit=t/1000000;
        Axis X(sx,t*(1-z.g0-z.b0*dxx),t*(-z.g2-z.b0*dxy),-unit*ax,-unit*dx,
               mul(wunit.h,add(dxx.top(),dxy.top())),wunit.h,rem,z.max_b,z.max_g);
        Axis Y(sy,t*(-z.g2-z.b0*dyx),t*(1+z.g0-z.b0*dyy),-unit*ay,unit*dy,
               mul(wunit.h,add(dyx.top(),dyy.top())),wunit.h,rem,z.max_b,z.max_g);
        bool needdual=(w[0].top() || w[1].top()) && X.last>=1 && X.first<=28 && Y.last>=1 && Y.first<=28;
        bool needfit=corner;
        for(int k:occupied) if(k/30>=Y.first && k/30<=Y.last && k%30>=X.first && k%30<=X.last) {
            needfit=true; break;
        }
        if(!needdual && !needfit) { ++skipped[depth]; return; }
        double tol=needdual ? target : 100.;
        if(needfit) tol=min(tol,0.00005*factor);
        tol*=max(1.,.11/psi.h);
        Product P(X,Y);
        if((rem>tol || P.cov>4*tol) && depth<13) { split(yi,xi,d,depth); return; }
        ++saved[depth];
        if(corner) {
            diag[0]=min(diag[0],Y.a.grow(add(Y.radius,rem)).l);
            diag[1]=max(diag[1],Y.a.grow(add(Y.radius,rem)).h);
            diag[2]=min(diag[2],X.a.grow(add(X.radius,rem)).l);
            diag[3]=max(diag[3],X.a.grow(add(X.radius,rem)).h);
        }
        double area=4*d*d;
        Tent tx[30];
        for(int k=X.first;k<=X.last;k++) tx[k]=X.tent(k);
        for(int i=Y.first;i<=Y.last;i++) {
            Tent ty=Y.tent(i);
            for(int j=X.first;j<=X.last;j++) {
                if(ty.peak==0 || tx[j].peak==0) continue;
                bool active=needfit && amp[30*i+j];
                bool check=needdual && i>=1 && i<=28 && j>=1 && j<=28;
                if(!active && !check) continue;
                Proof p=P.term(tx[j],ty);
                if(check) local[30*i+j].accumulate(p,area);
                if(active) fit.accumulate(p,I(amp[30*i+j])/W*area);
            }
        }
    }
    void pixel(int i,int j,I a,I b) {
        w[0]=a; w[1]=b;
        origin=i==-1 && j==1; corner=i==-8 && j==28;
        double peak=max(a.top(),b.top());
        target=peak==0 ? 100. : factor*0.00003*sqrt(.1/peak);
        fit=Proof();
        if(peak==0 && !testfit) return;
        cell(i,j,.5,0);
        if(peak==0) return;
        for(int k=0;k<784;k++) {
            Proof &t=local[(k/28+1)*30+(k%28+1)];
            if(t.c.h==0) continue;
            for(int m=0;m<2;m++) if(w[m].top()) dual[m][k].accumulate(t,w[m]);
            t=Proof();
        }
    }
};
}

extern "C" void integrate(const double *settings,const double *weights,const L *amp,const double *kernel,
                          const L *indices,double factor,int testfit,double *result,L *stats,double *diag) {
    assert(std::fegetround()==FE_TONEAREST);
    Lens lens(settings);
    Renderer r(lens,amp,factor,testfit);
    std::vector<Proof> image(NP);
    for(int i=0;i<NP;i++) {
        r.pixel(i/SIDE-85,i%SIDE-85,load(weights+4*i),load(weights+4*i+2));
        if(testfit) image[i]=r.fit;
    }
    for(int m=0;m<2;m++) for(int k=0;k<784;k++) r.dual[m][k].store(result+(m*784+k)*11);
    for(int j=0;j<20;j++) {
        stats[j]=r.cells[j]; stats[20+j]=r.saved[j]; stats[40+j]=r.skipped[j];
    }
    stats[60]=r.coarse;
    for(int t=0;t<4;t++) diag[t]=r.diag[t];
    if(testfit) for(int r=0;r<NROWS;r++) {
        Proof sum;
        for(int p=0;p<71;p++) for(int q=0;q<71;q++) {
            int k=indices[r]+(35-p)*SIDE+(35-q);
            assert(k>=0 && k<NP);
            if(image[k].c.h!=0) sum.accumulate(image[k],load(kernel+2*(71*p+q)));
        }
        sum.store(result+(2*784+r)*11);
    }
}

namespace {
I exponential(I x) {
    if(x.l>=40) return {0,1e-16};
    assert(x.h<41);
    I t=x/64;
    I s=1;
    for(int k=17;k>=1;k--) s=1-t*s/k;
    s=s.grow(1e-18);
    for(int k=0;k<6;k++) s=square(s);
    return {max(0.,s.l),min(1.,s.h)};
}
struct Pair { I a,b,w; };
struct GaussianRule {
    I coeff;
    std::vector<Pair> points;
    void setup(I C,I S,I sigma,int side,const double *xy) {
        I scale=I(3)/50;
        coeff=1/(2*square(sigma));
        for(int i=0;i<side;i++) for(int j=0;j<side;j++) {
            I y=scale*load(xy+4*i),x=scale*load(xy+4*j);
            I w=load(xy+4*i+2)*load(xy+4*j+2);
            points.push_back({C*x-S*y,(S*x+C*y)*100000/46839,w});
        }
    }
    I eval(I a,I b) const {
        I sum=0;
        for(auto &p:points) sum=sum+p.w*exponential((square(a+p.a)+square(b+p.b))*coeff);
        return sum;
    }
};
}
extern "C" void foreground(const double *settings,const double *rules,const L *order,const L *binary,
                         const double *weights,const L *amp,const double *kernel,const L *indices,
                         double *result) {
    assert(std::fegetround()==FE_TONEAREST);
    I C=load(settings),S=load(settings+2),pix=I(3)/50;
    GaussianRule g[2][13];
    for(int mode=0;mode<2;mode++) for(int m=0;m<13;m++) {
        int n=mode*13+m;
        g[mode][m].setup(C,S,load(settings+4+2*m),int(order[n]),rules+4*16*n);
    }
    std::array<std::vector<I>,2> scene;
    for(auto &one:scene) one.resize(NP);
    I projected[2][2][13];
    for(int k=0;k<NP;k++) {
        I Y=pix*(k/SIDE-85)+I(76)/10000,X=pix*(k%SIDE-85)+I(146)/10000;
        I a=C*X-S*Y,b=(S*X+C*Y)*100000/46839;
        I low=square(X.grow((pix/2).h))+square(Y.grow((pix/2).h));
        I w[]={load(weights+4*k),load(weights+4*k+2)};
        bool enabled=w[0].top() || w[1].top();
        for(int m=0;m<13;m++) {
            if(!enabled && !amp[900+m]) continue;
            bool remote=(low*g[0][m].coeff).l>=40;
            for(int mode=0;mode<2;mode++) {
                I value=remote ? I(0.,1e-16) : g[mode][m].eval(a,b).grow(mode ? 2e-11 : 0.);
                value.l=max(0.,value.l); value.h=min(1.,value.h);
                assert(value.l<=value.h);
                if(mode==0) {
                    int loc=(k*13+m)*2;
                    value=hull(value,I(binary[loc]*0x1p-52,binary[loc+1]*0x1p-52));
                }
                if(enabled) for(int t=0;t<2;t++) projected[mode][t][m]=projected[mode][t][m]+value*w[t];
                if(amp[900+m]) scene[mode][k]=scene[mode][k]+value*I(amp[900+m])/W;
            }
        }
    }
    auto store=[&](int mode,int k,I v) {
        assert(std::isfinite(v.l) && std::isfinite(v.h) && v.l<=v.h);
        int index=2*(mode*(NROWS+26)+k);
        result[index]=v.l; result[index+1]=v.h;
    };
    for(int mode=0;mode<2;mode++) {
        for(int t=0;t<2;t++) for(int m=0;m<13;m++) store(mode,t*13+m,projected[mode][t][m]);
        for(int j=0;j<NROWS;j++) {
            I s=0;
            for(int p=0;p<71;p++) for(int q=0;q<71;q++) {
                int k=indices[j]+(35-p)*SIDE+(35-q);
                assert(k>=0 && k<NP);
                s=s+scene[mode][k]*load(kernel+2*(71*p+q));
            }
            store(mode,26+j,s);
        }
    }
}
