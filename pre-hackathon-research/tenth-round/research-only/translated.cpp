// Bound all continuously translated unit hats at the physical spacing 6/115 arcsec.
#include "rectangle.cpp"
namespace {
using Wide=__int128;
constexpr int A=256;
struct Profile {
    int count=0, pos[10], val[10];
    void point(int p,int w){
        if(!w)return;
        assert(count<10);
        pos[count]=p;val[count]=w;++count;
    }
    void regular(int t,int r,int q,bool positive){
        int a=int(std::floor(t/double(A))),f=t-a*A;
        assert(0<=f && f<A && r>0 && r<=q/4);
        auto hinge=[&](int shift,int w){
            point(a+shift,(A-f)*w);
            point(a+shift+1,f*w);
        };
        if(positive){
            hinge(-q-r,1);hinge(-q+r,1);hinge(0,-4);hinge(q-r,1);hinge(q+r,1);
        }else{
            hinge(-q,2);hinge(-r,-2);hinge(r,-2);hinge(q,2);
        }
    }
    void uncertain(I a,int q,int H){
        int l=max(-H-q,min(H+q,int(std::floor(a.l))));
        int h=max(-H-q,min(H+q,int(std::ceil(a.h))));
        point(l-q,2*A);point(l,-2*A);point(h,-2*A);point(h+q,2*A);
    }
};
struct Translated {
    const Lens &z;
    int q,H,K,n;
    L *stats;
    L w,outer=0;
    double factor;
    std::vector<Wide> nodes;
    std::vector<L> price;
    Translated(const Lens &l,int rate,int half,double mult,L *s):
      z(l),q(rate),H(half),K(H+3*q+8),n(2*K+1),stats(s),factor(mult),nodes(n*n),price(n*n) {
        assert(q>=32 && q<=256 && !(q&(q-1)));
        assert(H>q && K<=3500 && .1<=factor && factor<=4);
    }
    void add_pair(const Profile &y,const Profile &x,L value){
        for(int a=0;a<y.count;a++){
            int i=y.pos[a]+K;
            assert(i>=0 && i<n);
            Wide v=Wide(value)*y.val[a];
            for(int b=0;b<x.count;b++){
                int j=x.pos[b]+K;
                assert(j>=0 && j<n);
                nodes[i*n+j]+=v*x.val[b];
            }
        }
    }
    void charge(int a,int b,int c,int d,L value){
        a+=K;b+=K+1;c+=K;d+=K+1;
        assert(0<=a && a<b && b<n && 0<=c && c<d && d<n && value>=0);
        price[a*n+c]+=value;price[b*n+c]-=value;
        price[a*n+d]-=value;price[b*n+d]+=value;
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
        I ax=z.C*du-z.H*dv,ay=z.H*du+z.C*dv;
        I X=(q*z.node)*(x-z.g2*dy-z.b0*ax-z.g0*dx);
        I Y=(q*z.node)*(y-z.g2*dx-z.b0*ay+z.g0*dy);
        if(max(X.top(),Y.top())>=H-q)outer+=value;
        Profile px,py;
        px.uncertain(X,q,H);py.uncertain(Y,q,H);
        add_pair(py,px,value);
    }
    void split(double yi,double xi,double d,int depth) {
        if(depth==DEPTH){
            L u=Grid::rounded(w,depth);
            if(u>0){stats[0]+=u;uncertain(yi,xi,d,u);}
            stats[1]++;stats[2]++;
            return;
        }
        double t=d/2;
        cell(yi-t,xi-t,t,depth+1);cell(yi-t,xi+t,t,depth+1);
        cell(yi+t,xi-t,t,depth+1);cell(yi+t,xi+t,t,depth+1);
    }
    void cell(double yi,double xi,double d,int depth) {
        ++stats[3];
        I h=z.pix*d, y=z.pix*yi-z.oy, x=z.pix*xi-z.ox, dy=y-z.cy,dx=x-z.cx;
        I u=z.C*dx+z.H*dy, v=z.C*dy-z.H*dx;
        I uu=square(u),vv=square(v),psi=root(square(z.q)*uu+vv+z.eps);
        double minpsi=down(psi.l-mul(1.415,h.h));
        double rem=minpsi<=0 ? 1e300 : (q*z.curvature*square(h)/square(minpsi)).h;
        double tol=(abs(w)>0.002*UNIT?.035:(abs(w)>0.0001*UNIT?.1:.4))*factor*q/128;
        if(rem>tol && depth<DEPTH){split(yi,xi,d,depth);return;}
        if(rem>q/16.){split(yi,xi,d,depth);return;}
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
        auto width=[](I x){return up(x.h-x.l);};
        auto radius=[&](I a,I b,I c){
            return add(.001955,add(rem,add(width(a),add(width(b),width(c)))));
        };
        double ex=radius(sx,xu,xv),ey=radius(sy,yu,yv);
        if(max(ex,ey)>q/16.){split(yi,xi,d,depth);return;}
        double cx=sx.l,cy=sy.l,ux=xu.l,vx=xv.l,uy=yu.l,vy=yv.l;
        double jx=add(abs(ux),abs(vx)),jy=add(abs(uy),abs(vy));
        if(sx.grow(add(ex,jx)).low()>H+q || sy.grow(add(ey,jy)).low()>H+q){
            stats[2]+=1LL<<(2*(DEPTH-depth));
            if(w>0)outer+=Grid::rounded(w,depth);
            return;
        }
        assert(max({abs(cx),abs(cy),abs(ux),abs(vx),abs(uy),abs(vy)})<1e6);
        double lim=min(q/8.,max(1.,(abs(w)>0.002*UNIT?2.5:(abs(w)>0.0001*UNIT?4.:8.))*factor*q/128));
        int l=0,m=1;
        while(max(jx,jy)/m>lim){++l;m*=2;assert(l<=15);}
        int rx=int(std::ceil(jx/m)),ry=int(std::ceil(jy/m));
        assert(rx>0 && ry>0 && rx<=q/4 && ry<=q/4);
        double cov=(I(jx)*jy/(3.*m*m)).h;
        L value=Grid::rounded(w,depth+l);
        L count=L(m)*m;
        stats[2]+=1LL<<(2*(DEPTH-depth));
        stats[4]+=count;stats[5]=max(stats[5],L(depth+l));
        assert(stats[4]<(1LL<<48));
        if(!value)return;
        I error=(I(ex)+ey+I(cov)/q)/q;
        L cost=L(std::ceil(mul(up(double(abs(value))),error.h)));
        L edge=L(std::ceil(up(double(abs(value)))/(value>0?2*q:4*q)));
        int px=q+rx+int(std::ceil(ex))+1,py=q+ry+int(std::ceil(ey))+1;
        for(int a=0;a<m;a++){
            double V=(2*a+1-m)/double(m);
            double x0=cx+vx*V,y0=cy+vy*V;
            for(int c=0;c<m;c++){
                double U=(2*c+1-m)/double(m);
                int tx=int(std::floor((x0+ux*U)*A+.5)),ty=int(std::floor((y0+uy*U)*A+.5));
                int x0g=int(std::floor(tx/double(A))),y0g=int(std::floor(ty/double(A)));
                int xa=x0g-px,xb=x0g+px,ya=y0g-py,yb=y0g+py;
                if(value>0 && max({-xa,xb,-ya,yb})>=H)outer+=value;
                if(xa>H || xb< -H || ya>H || yb< -H)continue;
                Profile x,y;
                x.regular(tx,rx,q,value>0);y.regular(ty,ry,q,value>0);
                add_pair(y,x,value);
                charge(ya,yb,xa,xb,cost);
                for(int t=value>0?0:-q;t<=q;t+=2*q){
                    charge(y0g+t,y0g+t+1,xa,xb,edge);
                    charge(ya,yb,x0g+t,x0g+t+1,edge);
                }
            }
        }
    }
    void run(const L *weights) {
        for(int k=0;k<NP;k++){
            w=weights[k];
            assert(w>-(1LL<<58) && w<(1LL<<58));
            if(w)cell(k/SIDE-85,k%SIDE-85,.5,0);
            else stats[2]+=1LL<<(2*DEPTH);
        }
        assert(stats[2]==(L(NP)<<(2*DEPTH)));
        for(int i=0;i<n;i++){
            Wide slope=0,total=0;
            L amount=0;
            for(int j=0;j<n;j++){
                int k=i*n+j;
                total+=slope;slope+=nodes[k];nodes[k]=total;
                amount+=price[k];price[k]=amount;
            }
            assert(slope==0 && total==0 && amount==0);
        }
        const Wide den=Wide(4)*A*A*q*q;
        std::vector<Wide> slope(n),total(n);
        std::vector<L> amount(n);
        Wide best=0;
        for(int i=0;i<n;i++)for(int j=0;j<n;j++){
            int k=i*n+j;
            total[j]+=slope[j];slope[j]+=nodes[k];
            amount[j]+=price[k];
            assert(amount[j]>=0);
            Wide val=total[j]+amount[j]*den;
            if(abs(i-K)<=H && abs(j-K)<=H && val>best){
                best=val;stats[6]=i-K;stats[7]=j-K;stats[8]=amount[j];
            }
            if(i==n-1)assert(total[j]==0 && slope[j]==0 && amount[j]==0);
        }
        stats[9]=L((best+den-1)/den);stats[10]=outer;
    }
};
}
extern "C" void translated(const double *params,const L *weights,int q,int half,double factor,L *stats){
    assert(std::fegetround()==FE_TONEAREST);
    Lens z(params);assert(z.max_b==0 && z.max_g==0);
    Translated renderer(z,q,half,factor,stats);
    renderer.run(weights);
}
