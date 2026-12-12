// Project signed detector weights to a finite grid with a proved spatial tolerance.
#include "continuous_area.cpp"
#include "peak.hpp"
namespace {
constexpr int DEPTH=10, SCALE=57;
constexpr L UNIT=L(1)<<SCALE;
struct Grid {
    const Lens &z;
    int q,H,n;
    L *p,*b,*span,*stats;
    L sums[2]={};
    L w;
    Grid(const Lens &l,int rate,int half,L *P,L *B,L *span0,L *s):
        z(l),q(rate),H(half),n(2*H+1),p(P),b(B),span(span0),stats(s) {
        assert(q>=16 && q<=512 && !(q&(q-1)));
        assert(H>q && H<=4608);
    }
    void deposit(int i,int j,L value) {
        i=max(-H,min(i,H));j=max(-H,min(j,H));
        int k=(i+H+1)*(n+1)+j+H+1;
        if(value>0)p[k]+=value;
        else b[k]-=value;
    }
    static L rounded(L weight,int depth) {
        assert(depth>=0 && depth<=25);
        L mask=(L(1)<<(2*depth))-1;
        return weight>0 ? (weight+mask)>>(2*depth) : -((-weight)>>(2*depth));
    }
    void uncertain(double yi,double xi,double d,L value) {
        I y=z.pix*I(yi-d,yi+d)-z.oy, x=z.pix*I(xi-d,xi+d)-z.ox;
        I dy=y-z.cy,dx=x-z.cx;
        I u=z.C*dx+z.H*dy, v=z.C*dy-z.H*dx;
        I psi=root(square(z.q)*square(u)+square(v)+z.eps);
        auto bound=[&](I a,I cap,bool hyperbolic){
            I t(-cap.h,cap.h);
            if(psi.l>0){
                I tmp=a/psi;
                t=I(max(t.l,tmp.l),min(t.h,tmp.h));
            }
            assert(t.l<=t.h);
            return I(angle(t.l,hyperbolic).l,angle(t.h,hyperbolic).h);
        };
        I du=z.fac*bound(z.f*u,z.f/z.q,false),dv=z.fac*bound(z.f*v,z.f,true);
        I ax=z.C*du-z.H*dv;
        I X=(q*z.node)*(x-z.g2*dy-z.b0*ax-z.g0*dx);
        int lo=H+max(-H,min(H,int(std::floor(X.l))));
        int hi=H+max(-H,min(H,int(std::ceil(X.h))));
        assert(lo<=hi);
        span[lo+1]+=value;
        span[n+1+hi+1]+=value;
    }
    void split(double yi,double xi,double d,int depth) {
        if(depth==DEPTH){
            L u=rounded(w,depth);
            if(u>0){stats[0]+=u;uncertain(yi,xi,d,u);}
            stats[1]++;
            stats[2]++;
            return;
        }
        double t=d/2;
        cell(yi-t,xi-t,t,depth+1);cell(yi-t,xi+t,t,depth+1);
        cell(yi+t,xi-t,t,depth+1);cell(yi+t,xi+t,t,depth+1);
    }
    // Skip a coordinate at an outer edge. A negative term there cannot enter the inner sum.
    bool edge(I a,I u,I v,double rem,double &c,double &r,double &s) {
        double spread=add(rem,add(u.top(),v.top()));
        I f=a.grow(spread);
        if(f.l>=H || f.h<=-H) {
            c=f.l>=H ? H : -H;
            r=s=0;
            return true;
        }
        c=a.l;r=u.l;s=v.l;
        return false;
    }
    void cell(double yi,double xi,double d,int depth) {
        ++stats[3];
        I h=z.pix*d, y=z.pix*yi-z.oy, x=z.pix*xi-z.ox, dy=y-z.cy,dx=x-z.cx;
        I u=z.C*dx+z.H*dy, v=z.C*dy-z.H*dx;
        I uu=square(u),vv=square(v),psi=root(square(z.q)*uu+vv+z.eps);
        double minpsi=down(psi.l-mul(1.415,h.h));
        double rem=minpsi<=0 ? 1e300 : (q*z.curvature*square(h)/square(minpsi)).h;
        if(rem>.14 && depth<DEPTH){split(yi,xi,d,depth);return;}
        if(rem>.4){split(yi,xi,d,depth);return;}
        I du=z.fac*angle(z.f*u/psi,false),dv=z.fac*angle(z.f*v/psi,true);
        I ax=z.C*du-z.H*dv, ay=z.H*du+z.C*dv;
        I node=z.node*q;
        I sx=node*(x-z.g2*dy-z.b0*ax-z.g0*dx);
        I sy=node*(y-z.g2*dx-z.b0*ay+z.g0*dy);
        I D=z.c/psi, rr=uu+vv;
        I d11=D*(vv+z.eps)/(rr+z.eps),d12=-D*u*v/(rr+z.eps);
        I d21=-D*u*v/(rr+z.eps2),d22=D*(uu+z.eps2)/(rr+z.eps2);
        I U=z.C*d11-z.H*d21, V=z.C*d12-z.H*d22;
        I S=z.H*d11+z.C*d21, T=z.H*d12+z.C*d22;
        I dxx=z.C*U-z.H*V, dxy=z.H*U+z.C*V, dyx=z.C*S-z.H*T,dyy=z.H*S+z.C*T;
        I t=node*h;
        I xu=t*(1-z.g0-z.b0*dxx),xv=t*(-z.g2-z.b0*dxy);
        I yu=t*(-z.g2-z.b0*dyx),yv=t*(1+z.g0-z.b0*dyy);
        double cx,cy,ux,vx,uy,vy;
        bool ex=edge(sx,xu,xv,rem,cx,ux,vx);
        bool ey=edge(sy,yu,yv,rem,cy,uy,vy);
        if((ex||ey)&&w<0){
            stats[2]+=1LL<<(2*(DEPTH-depth));
            return;
        }
        auto width=[](I x){return up(x.h-x.l);};
        auto radius=[&](I a,I b,I c){
            return add(rem,add(width(a),add(width(b),width(c))));
        };
        double E=max(ex?0.:radius(sx,xu,xv),ey?0.:radius(sy,yu,yv));
        if(E>.4) {split(yi,xi,d,depth);return;}
        int l=0,m=1;
        double J=max(add(abs(ux),abs(vx)),add(abs(uy),abs(vy)));
        while(add(E,up(J/m))>.499999){
            ++l;m*=2;assert(l<=15);
        }
        assert(max({abs(cx),abs(cy),abs(ux),abs(vx),abs(uy),abs(vy)})<1e6);
        L value=rounded(w,depth+l);
        L count=L(m)*m;
        stats[2]+=1LL<<(2*(DEPTH-depth));
        stats[4]+=count;
        stats[5]=max(stats[5],L(depth+l));
        assert(stats[4]<(1LL<<48));
        assert(__int128(sums[value<0])+__int128(count)*abs(value)<__int128(1LL<<60));
        sums[value<0]+=count*abs(value);
        if(!value)return;
        for(int a=0;a<m;a++) {
            double V=(2*a+1-m)/double(m);
            double x0=(cx+vx*V)+.5, y0=(cy+vy*V)+.5;
            for(int c=0;c<m;c++) {
                double U=(2*c+1-m)/double(m);
                int i=int(std::floor(y0+uy*U));
                int j=int(std::floor(x0+ux*U));
                deposit(i,j,value);
            }
        }
    }
    void run(const L *weights){
        for(int i=0;i<NP;i++){
            w=weights[i];
            assert(w>-(1LL<<58) && w<(1LL<<58));
            if(w)cell(i/SIDE-85,i%SIDE-85,.5,0);
            else stats[2]+=1LL<<(2*DEPTH);
        }
        assert(stats[2]==(L(NP)<<(2*DEPTH)));
        for(int a=0;a<2;a++){
            L *t=span+(n+1)*a;
            for(int j=1;j<=n;j++)t[j]+=t[j-1];
            assert(t[n]==stats[0]);
            L *A=a?b:p;
            for(int i=1;i<=n;i++){
                L r=0;
                for(int j=1;j<=n;j++){
                    int k=i*(n+1)+j;
                    r+=A[k];
                    A[k]=r+A[k-(n+1)];
                }
            }
            assert(A[(n+1)*(n+1)-1]==sums[a]);
            stats[6+a]=sums[a];
        }
    }
};
}
extern "C" void project(const double *params,const L *weights,int q,int half,L *p,L *b,L *span,L *stats){
    assert(std::fegetround()==FE_TONEAREST);
    Lens z(params);
    assert(z.max_b==0 && z.max_g==0);
    Grid grid(z,q,half,p,b,span,stats);
    grid.run(weights);
}
extern "C" void fg_projection(const double *settings,const double *rules,const L *order,
                               const L *weights,double *result){
    assert(std::fegetround()==FE_TONEAREST);
    I C=load(settings),S=load(settings+2),pix=I(3)/50;
    GaussianRule g[2][13];
    I out[2][13];
    for(int mode=0;mode<2;mode++) for(int m=0;m<13;m++){
        int j=13*mode+m;
        g[mode][m].setup(C,S,load(settings+4+2*m),int(order[j]),rules+4*16*j);
    }
    for(int k=0;k<NP;k++)if(weights[k]){
        I Y=pix*(k/SIDE-85)+I(76)/10000,X=pix*(k%SIDE-85)+I(146)/10000;
        I a=C*X-S*Y,b=(S*X+C*Y)*100000/46839;
        I low=square(X.grow((pix/2).h))+square(Y.grow((pix/2).h));
        I w=I(down(double(weights[k])),up(double(weights[k])))/double(UNIT);
        for(int m=0;m<13;m++) for(int mode=0;mode<2;mode++){
            bool remote=(low*g[mode][m].coeff).l>=40;
            I t=remote ? I(0.,1e-16) : g[mode][m].eval(a,b).grow(mode?2e-11:0.);
            t.l=max(0.,t.l);t.h=min(1.,t.h);
            assert(t.l<=t.h);
            out[mode][m]=out[mode][m]+t*w;
        }
    }
    for(int mode=0;mode<2;mode++)for(int m=0;m<13;m++)
        result[13*mode+m]=out[mode][m].h;
}
