// Pre-event rectangle bound. Change coordinates by two increasing piecewise linear maps.
#include "rectangle.cpp"
namespace {
constexpr int EDGE=3968, BAND=32, NB=(2*EDGE)/BAND+2;
double warpX(double x){
    if(x< -7)return 128*x-2560;
    if(x<5.5)return 256*x-1664;
    if(x<5.75)return 1024*x-5888;
    if(x<6.75)return 2048*x-11776;
    if(x<8.25)return 1024*x-4864;
    if(x<8.5)return 256*x+1472;
    return 128*x+2560;
}
double warpY(double y){
    if(y< -6)return 128*y-2560;
    if(y< -4)return 256*y-1792;
    if(y< -2.5)return 512*y-768;
    if(y< -1.5)return 1024*y+512;
    if(y<1.5)return 512*y-256;
    if(y<3.5)return 1024*y-1024;
    if(y<4)return 512*y+768;
    if(y<6)return 256*y+1792;
    return 128*y+2560;
}
struct Warp {
    const Lens &z;
    int H=EDGE,n=2*EDGE+1;
    L *p,*b,*span,*stats;
    L sums[2]={},w;
    Warp(const Lens &l,L *P,L *B,L *unc,L *s):z(l),p(P),b(B),span(unc),stats(s){}
    void deposit(int i,int j,L value) {
        i=max(-H,min(i,H));j=max(-H,min(j,H));
        int k=(i+H+1)*(n+1)+j+H+1;
        if(value>0)p[k]+=value;
        else b[k]-=value;
    }
    L rounded(int bits) const {
        assert(0<=bits&&bits<=50);
        L mask=(L(1)<<bits)-1;
        return w>0?(w+mask)>>bits:-((-w)>>bits);
    }
    void interval(I X,I Y,L value){
        if(value<=0)return;
        stats[0]+=value;
        assert(max(X.top(),Y.top())<1000);
        int lo=H+max(-H,min(H,int(std::floor(warpX(X.l)-1e-6))));
        int hi=H+max(-H,min(H,int(std::ceil(warpX(X.h)+1e-6))));
        assert(lo<=hi);
        int bot=(H+max(-H,min(H,int(std::floor(warpY(Y.l)-1e-6)))))/BAND;
        int top=(H+max(-H,min(H,int(std::ceil(warpY(Y.h)+1e-6)))))/BAND;
        assert(0<=bot&&bot<=top&&top<NB-1);
        int stride=NB*(n+1);
        for(int j=0;j<2;j++){
            int col=(j?hi:lo)+1;
            span[(2*j)*stride+(bot+1)*(n+1)+col]+=value;
            span[(2*j+1)*stride+(top+1)*(n+1)+col]+=value;
        }
    }
    void split(double yi,double xi,double d,int depth){
        if(depth==DEPTH){
            interval(I(-20,20),I(-20,20),rounded(2*depth));stats[1]++;stats[2]++;return;
        }
        double t=d/2;
        cell(yi-t,xi-t,t,depth+1);cell(yi-t,xi+t,t,depth+1);
        cell(yi+t,xi-t,t,depth+1);cell(yi+t,xi+t,t,depth+1);
    }
    void cell(double yi,double xi,double d,int depth){
        ++stats[3];
        I h=z.pix*d,y=z.pix*yi-z.oy,x=z.pix*xi-z.ox,dy=y-z.cy,dx=x-z.cx;
        I u=z.C*dx+z.H*dy, v=z.C*dy-z.H*dx;
        I uu=square(u),vv=square(v),psi=root(square(z.q)*uu+vv+z.eps);
        double minpsi=down(psi.l-mul(1.415,h.h));
        double rem=minpsi<=0?1e300:(z.curvature*square(h)/square(minpsi)).h;
        if(rem>.2){split(yi,xi,d,depth);return;}
        if(rem*128>.10 && depth<DEPTH){split(yi,xi,d,depth);return;}
        I du=z.fac*angle(z.f*u/psi,false),dv=z.fac*angle(z.f*v/psi,true);
        I ax=z.C*du-z.H*dv, ay=z.H*du+z.C*dv;
        I node=z.node;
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
        auto width=[](I x){return up(x.h-x.l);};
        auto radius=[&](I a,I b,I c){
            return add(rem,add(width(a),add(width(b),width(c))));
        };
        I X=sx.grow(add(rem,add(xu.top(),xv.top())));
        I Y=sy.grow(add(rem,add(yu.top(),yv.top())));
        bool ex=X.low()>=11,ey=Y.low()>=11;
        if((ex||ey)&&w<0){stats[2]+=1LL<<(2*(DEPTH-depth));return;}
        int qx=ex?0:(X.h< -7.01||X.l>8.51)?128:(X.h<5.49||X.l>8.26)?256:(X.h<5.74||X.l>6.76)?1024:2048;
        int qy=ey?0:Y.low()>6.01?128:Y.low()>4.01?256:(Y.h< -2.51||Y.l>3.51||Y.top()<1.49)?512:1024;
        double E=max(qx*radius(sx,xu,xv),qy*radius(sy,yu,yv));
        if(E>.1 && depth<DEPTH){split(yi,xi,d,depth);return;}
        if(E>.32){interval(X,Y,rounded(2*depth));stats[1]++;stats[2]++;return;}
        double cx=ex?(X.l>0?12:-12):sx.l, cy=ey?(Y.l>0?12:-12):sy.l;
        double ux=ex?0:xu.l,vx=ex?0:xv.l,uy=ey?0:yu.l,vy=ey?0:yv.l;
        assert(max({abs(cx),abs(cy),abs(ux),abs(vx),abs(uy),abs(vy)})<500);
        int lu=0,lv=0,mu=1,mv=1;
        double uu0=max(qx*abs(ux),qy*abs(uy)),vv0=max(qx*abs(vx),qy*abs(vy));
        while(add(E,max(add(qx*abs(ux)/mu,qx*abs(vx)/mv),add(qy*abs(uy)/mu,qy*abs(vy)/mv)))>.499999){
            if(uu0/mu>vv0/mv){mu*=2;lu++;}else{mv*=2;lv++;}
            assert(max(lu,lv)<=15);
        }
        int bits=2*depth+lu+lv;
        L value=rounded(bits),count=L(mu)*mv;
        stats[2]+=1LL<<(2*(DEPTH-depth));
        stats[4]+=count;stats[5]=max(stats[5],L(bits));
        assert(stats[4]<(1LL<<48));
        assert(__int128(sums[value<0])+__int128(count)*abs(value)<__int128(1LL<<60));
        sums[value<0]+=count*abs(value);
        if(!value)return;
        for(int a=0;a<mv;a++){
            double V=(2*a+1-mv)/double(mv);
            double x0=cx+vx*V,y0=cy+vy*V;
            for(int c=0;c<mu;c++){
                double U=(2*c+1-mu)/double(mu);
                int i=int(std::floor(warpY(y0+uy*U)+.5));
                int j=int(std::floor(warpX(x0+ux*U)+.5));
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
        assert(__int128(sums[0])+sums[1]+stats[0] < (__int128(1)<<59));
        for(int a=0;a<4;a++){
            L *t=span+NB*(n+1)*a;
            for(int i=1;i<NB;i++){
                L v=0;
                for(int j=1;j<=n;j++){
                    int k=i*(n+1)+j;
                    v+=t[k];t[k]=v+t[k-(n+1)];
                }
            }
            assert(t[NB*(n+1)-1]==stats[0]);
        }
        for(int a=0;a<2;a++){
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
extern "C" void warped(const double *params,const L *weights,L *p,L *b,L *span,L *stats){
    assert(std::fegetround()==FE_TONEAREST);
    Lens z(params);
    assert(z.max_b==0 && z.max_g==0);
    Warp grid(z,p,b,span,stats);
    grid.run(weights);
}
struct WarpPeak {
    int n,k;
    const Int *p,*b,*span;
    Int best=0,calls=0;
    int area[4]={};
    WarpPeak(int N,int K,const Int *P,const Int *B,const Int *Span):n(N),k(K),p(P),b(B),span(Span){assert(n>2*k && k>=0);}
    Int bound(int i,int l,int j,int h,bool record){
        // Positive rows [i,h]. Negative rows [l+k,j-k].
        calls++;
        int z=n+1;
        auto P=p+(h+1)*z, Q=p+i*z;
        auto B=b, C=b;
        auto X=span+(h/BAND+1)*z, Y=span+(NB+i/BAND)*z;
        auto U=X+2*NB*z, V=Y+2*NB*z;
        if(l+k<=j-k){B=b+(j+1-k)*z;C=b+(l+k)*z;}
        int first=0, ax=0,ay=0;
        Int ready=0,top=0;
        for(int a=0;a+2*k<=n;a++){
            Int x=Q[a]-P[a]+B[a+k]-C[a+k]-U[a]+V[a];
            if(x>ready || a==0){ready=x;first=a;}
            int e=a+2*k;
            Int v=ready+P[e]-Q[e]-B[e-k]+C[e-k]+X[e]-Y[e];
            if(v>top){top=v;ax=first;ay=e-1;}
        }
        if(record && top>best){
            best=top;
            area[0]=i;area[1]=h;area[2]=ax;area[3]=ay;
        }
        return top;
    }
    void visit(int i,int l,int j,int h){
        if(i>h) return;
        l=std::min(l,h); j=std::max(j,i);
        bool leaf=i==l && j==h;
        Int a=bound(i,l,j,h,leaf);
        if(leaf || a<=best)return;
        if(l-i>=h-j){
            int t=(i+l)/2;
            visit(i,t,j,h);visit(t+1,l,j,h);
        }else{
            int t=(j+h)/2;
            visit(i,l,j,t);visit(i,l,t+1,h);
        }
    }
    void run(){
        int s=std::max(1,n/32);
        for(int i=0;i<n;i+=s)for(int j=i;j<n;j+=s)bound(i,i,j,j,true);
        visit(0,n-1,0,n-1);
    }
};
extern "C" void warp_peak(int n,int k,Int *p,Int *b,Int *span,Int *result){
    WarpPeak r(n,k,p,b,span);
    r.run();
    result[0]=r.best;result[1]=r.calls;
    for(int j=0;j<4;j++) result[2+j]=r.area[j];
}

