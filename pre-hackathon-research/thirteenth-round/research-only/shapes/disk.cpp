// Pre-event research. Bound the signed projection over all circular disks.
#include "rectangle.cpp"
#include <memory>
#include <ctime>
namespace {
constexpr int LEVELS=11,BASE=16384,ORIGIN=0,DIV=1;
constexpr L sq(L x){return x*x;}
struct Mass {L p=0,b=0;void add(Mass x){p+=x.p;b+=x.b;}};
struct Table {
    int q=0,h=0,n=0,i0=0,i1=0;
    std::vector<Mass> a;
    Mass total;
    void init(int k){
        q=1<<k;
        h=q*(k<=2?96:k<=5?24:12);
        n=2*h+2;
        i0=h;i1=-h;
        a.resize(size_t(n)*n);
    }
    void deposit(int i,int j,Mass v){
        assert(abs(i)<=h && abs(j)<=h);
        i0=min(i0,i);i1=max(i1,i);
        a[(i+h)*n+j+h+1].add(v);
        total.add(v);
    }
    const Mass *row(int i) const{return a.data()+(i+h)*n+h;}
    void prefix(){
        for(int i=i0;i<=i1;i++){
            Mass *r=a.data()+(i+h)*n;
            for(int j=1;j<n;j++)r[j].add(r[j-1]);
        }
    }
};
struct Deposit {
    const Lens &z;
    int top;
    L *stats,w;
    Table base[LEVELS], all[LEVELS];
    Deposit(const Lens &l,int level,L *s):z(l),top(level),stats(s){
        assert(4<=top && top<LEVELS);
        for(int k=0;k<=top;k++)base[k].init(k);
    }
    void split(double yi,double xi,double d,int depth){
        if(depth==DEPTH){
            L u=Grid::rounded(w,depth);
            if(u>0)stats[0]+=u;
            if(u<0)stats[8]-=u;
            stats[1]++;stats[2]++;
            return;
        }
        double t=d/2;
        cell(yi-t,xi-t,t,depth+1);cell(yi-t,xi+t,t,depth+1);
        cell(yi+t,xi-t,t,depth+1);cell(yi+t,xi+t,t,depth+1);
    }
    void cell(double yi,double xi,double d,int depth){
        ++stats[3];
        int k=top;
        if(abs(w)<UNIT/10000)k=min(k,6);
        if(abs(w)<UNIT/100000)k=min(k,4);
        if(abs(w)<UNIT/1000000)k=min(k,2);
        I h=z.pix*d,y=z.pix*yi-z.oy,x=z.pix*xi-z.ox,dy=y-z.cy,dx=x-z.cx;
        I u=z.C*dx+z.H*dy, v=z.C*dy-z.H*dx;
        I uu=square(u),vv=square(v),psi=root(square(z.q)*uu+vv+z.eps);
        double minpsi=down(psi.l-mul(1.415,h.h));
        double rem=minpsi<=0?1e300:(z.curvature*square(h)/square(minpsi)).h;
        if(rem>.20 && depth==DEPTH){split(yi,xi,d,depth);return;}
        if(rem*(1<<k)>.08 && depth<DEPTH){split(yi,xi,d,depth);return;}
        I du=z.fac*angle(z.f*u/psi,false),dv=z.fac*angle(z.f*v/psi,true);
        I ax=z.C*du-z.H*dv,ay=z.H*du+z.C*dv;
        I sx=z.node*(x-z.g2*dy-z.b0*ax-z.g0*dx);
        I sy=z.node*(y-z.g2*dx-z.b0*ay+z.g0*dy);
        I D=z.c/psi, rr=uu+vv;
        I d11=D*(vv+z.eps)/(rr+z.eps),d12=-D*u*v/(rr+z.eps);
        I d21=-D*u*v/(rr+z.eps2),d22=D*(uu+z.eps2)/(rr+z.eps2);
        I U=z.C*d11-z.H*d21,V=z.C*d12-z.H*d22;
        I S=z.H*d11+z.C*d21,T=z.H*d12+z.C*d22;
        I dxx=z.C*U-z.H*V,dxy=z.H*U+z.C*V,dyx=z.C*S-z.H*T,dyy=z.H*S+z.C*T;
        I t=z.node*h;
        I xu=t*(1-z.g0-z.b0*dxx),xv=t*(-z.g2-z.b0*dxy);
        I yu=t*(-z.g2-z.b0*dyx),yv=t*(1+z.g0-z.b0*dyy);
        auto width=[](I x){return up(x.h-x.l);};
        auto radius=[&](I a,I b,I c){
            return add(rem,add(width(a),add(width(b),width(c))));
        };
        double E=max(radius(sx,xu,xv),radius(sy,yu,yv));
        double J=max(add(abs(xu.l),abs(xv.l)),add(abs(yu.l),abs(yv.l)));
        double lim=add(max(sx.top(),sy.top()),J);
        if(lim>11.5)k=min(k,5);
        if(lim>23.5)k=min(k,2);
        if(E*(1<<k)>.24 && depth<DEPTH){split(yi,xi,d,depth);return;}
        while(k>0 && (E*(1<<k)>.24 || J*(1<<k)>16))k--;
        if(E>.24){split(yi,xi,d,depth);return;}
        int q=1<<k;
        double cx=sx.l*q,cy=sy.l*q,ux=xu.l*q,vx=xv.l*q,uy=yu.l*q,vy=yv.l*q;
        assert(max({abs(cx),abs(cy),abs(ux),abs(vx),abs(uy),abs(vy)})<1e6);
        int l=0,m=1;
        while(add(E*q,up(J*q/m))>.499999){++l;m*=2;assert(l<=15);}
        L value=Grid::rounded(w,depth+l);
        L count=L(m)*m;
        stats[2]+=1LL<<(2*(DEPTH-depth));
        stats[4]+=count;stats[5]=max(stats[5],L(depth+l));
        assert(stats[4]<(1LL<<48));
        if(!value)return;
        Mass val{max(value,L(0)),max(-value,L(0))};
        auto &a=base[k];
        assert(__int128(a.total.p+a.total.b)+__int128(count)*abs(value)<__int128(1LL<<60));
        for(int i=0;i<m;i++){
            double V=(2*i+1-m)/double(m);
            double x0=(cx+vx*V)+.5,y0=(cy+vy*V)+.5;
            for(int j=0;j<m;j++){
                double U=(2*j+1-m)/double(m);
                a.deposit(int(std::floor(y0+uy*U)),int(std::floor(x0+ux*U)),val);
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
        for(int k=top;k>=0;k--){
            Table &u=base[k],&v=all[k];
            stats[6]+=u.total.p;stats[7]+=u.total.b;
            stats[16+2*k]=u.total.p;stats[17+2*k]=u.total.b;
            if(k==top)v=std::move(u);
            else {
                v=u;
                Table &child=all[k+1];
                for(int i=child.i0;i<=child.i1;i++){
                    auto r=child.row(i);
                    for(int j=-child.h;j<=child.h;j++){
                        Mass a=r[j+1];
                        if(a.p||a.b)v.deposit((i+2*child.h)/2-child.h,(j+2*child.h)/2-child.h,a);
                    }
                }
                assert(v.total.p==u.total.p+child.total.p);
                assert(v.total.b==u.total.b+child.total.b);
                child.prefix();u.prefix();
            }
        }
        all[0].prefix();
        assert(all[0].total.p==stats[6]&&all[0].total.b==stats[7]);
        assert(stats[6]+stats[7]+stats[0]+stats[8]<(1LL<<59));
    }
};
constexpr int BITS=14;
static_assert((-3 >> 1)==-2);
struct Box{int xl,xh,yl,yh,rl,rh;};
struct Solver {
    const Deposit &G;
    L target,limit;
    int floor,mode;
    L *s,pos=0,calls=0,rows=0,leaves=0,best=0,lower=0;
    int reference=0;
    Box worst={};
    Solver(const Deposit &g,L t,L l,int f,int m):G(g),target(t),limit(l),floor(f),mode(m),s(g.stats){}
    static int root_floor(L z){
        assert(0<=z&&z<=(1LL<<46));
        return int(std::sqrt(double(z)));
    }
    template<bool REV>
    L circle(const Table &a,const Box &d,int k){
        int h=a.h,z=BITS-k,m=1<<z;
        int lo=max(a.i0,((d.yl-d.rh+m-1)>>z)-1),hi=min(a.i1,((d.yh+d.rh)>>z)+1);
        if(lo>hi)return 0;
        rows+=hi+1-lo;
        L ans=0;
        for(int y=lo;y<=hi;y++){
            auto r=a.row(y);
            int j=y*m;
            int dy=max(0,max(d.yl-j,j-d.yh)-m);
            L q=sq(d.rh)-sq(dy);
            if(q<0)continue;
            int x=root_floor(q);
            int l=max(-h,((d.xl-x+m-1)>>z)-1),u=min(h,((d.xh+x)>>z)+1);
            if(l>u)continue;
            ans+=REV ? r[u+1].b-r[l].b : r[u+1].p-r[l].p;
            dy=max(j-d.yl,d.yh-j)+m;
            q=sq(d.rl)-sq(dy)-1;
            if(q<0)continue;
            x=root_floor(q);
            l=max(-h,((d.xh-x+m-1)>>z)+1);u=min(h,((d.xl+x)>>z)-1);
            if(l<=u)ans-=REV ? r[u+1].p-r[l].p : r[u+1].b-r[l].b;
        }
        return ans;
    }
    template<bool REV=false>
    L bound(const Box &d,int k){
        L ans=REV?s[8]+s[1]+s[4]+NP:s[0];
        for(int j=0;j<k;j++)ans+=circle<REV>(G.base[j],d,j);
        ans+=circle<REV>(G.all[k],d,k);
        return ans;
    }
    void save(const Box &d,L ub){
        ++leaves;
        if(ub>best){best=ub;worst=d;}
    }
    void status(){
        fprintf(stderr,"calls %lld rows %lld leaves %lld peak %.9f [%g,%g] [%g,%g] [%g,%g] cpu %.2f\n",
            (long long)calls,(long long)rows,(long long)leaves,double(best)/UNIT,
            worst.xl/double(BASE),worst.xh/double(BASE),worst.yl/double(BASE),worst.yh/double(BASE),
            worst.rl/double(BASE),worst.rh/double(BASE),std::clock()/double(CLOCKS_PER_SEC));
    }
    #include "outer.inc"
    void visit(Box d){
        ++calls;
        if(calls%1000000==0)status();
        int wx=d.xh-d.xl,wy=d.yh-d.yl,wr=d.rh-d.rl,ww=max(wx,max(wy,wr));
        int k=0;
        while(k<G.top && ww<(BASE>>k)*4)k++;
        L ub=bound(d,k);
        if(ub<=max(best,target)){save(d,ub);return;}
        if(ww<=floor||calls>limit){save(d,bound(d,G.top));return;}
        Box e=d;
        if(wr==ww)e.rl=d.rh=d.rl+wr/2;
        else if(wx==ww)e.xl=d.xh=d.xl+wx/2;
        else e.yl=d.yh=d.yl+wy/2;
        visit(d);visit(e);
    }
    void run(int n,const L *a){
        fprintf(stderr,"Deposits %lld units unresolved %.10f, CPU %.2f\n",(long long)s[4],s[0]/double(UNIT),std::clock()/double(CLOCKS_PER_SEC));
        for(int k=0;k<=G.top;k++)
            fprintf(stderr,"q=%d positive %.7f negative %.7f\n",1<<k,s[16+2*k]/double(UNIT),s[17+2*k]/double(UNIT));
        for(int i=0;i<n;i++){
            int y=a[3*i],x=a[3*i+1],r=a[3*i+2];
            assert(max(abs(x),max(abs(y),abs(r)))<=16*BASE&&r>=0);
            Box d{x,x,y,y,r,r};
            L ub=bound(d,G.top),lb=-bound<true>(d,G.top);
            s[160+2*i]=lb;s[161+2*i]=ub;
            if(lb>lower)lower=lb;
            fprintf(stderr,"witness #%d %.9f .. %.9f\n",i,lb/double(UNIT),ub/double(UNIT));
        }
        assert(mode==0); distant();
        s[60]=calls;s[61]=rows;
        visit({(ORIGIN-16/DIV)*BASE,(ORIGIN+16/DIV)*BASE,-16*BASE/DIV,16*BASE/DIV,0,256*BASE});
        status();
        s[40]=best;s[41]=lower;s[42]=calls;s[43]=rows;s[44]=leaves;
        s[45]=worst.xl;s[46]=worst.xh;s[47]=worst.yl;s[48]=worst.yh;s[49]=worst.rl;s[50]=worst.rh;
    }
};
}
extern "C" void disks(const double *params,const L *weights,int level,L target,L limit,int floor,int mode,L *stats,int n,const L *a){
    assert(std::fegetround()==FE_TONEAREST);
    Lens z(params);
    assert(z.max_b==0&&z.max_g==0);
    Deposit g(z,level,stats);
    g.run(weights);
    Solver v(g,target,limit,floor,mode);
    v.run(n,a);
}

