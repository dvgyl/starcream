// This verifier uses binary fixed point, different variables for the envelope, and a new shell grid.
#include <cstdint>
#include <cassert>
#include <vector>
#include <algorithm>
using namespace std;
using D=long long;
using Wide=__int128;
const int bits=45;
const D B=1LL<<bits;
static D narrow(Wide a) {assert(a>=0 && a<=INT64_MAX); return D(a);}
static D quo(Wide a,Wide b){assert(b>0);return narrow(a/b);}
static D ceilq(Wide a,Wide b){return quo(a+b-1,b);}
static D mul(D a,D b){return narrow((Wide(a)*b)>>bits);}
static D ceilprod(D a,D b){return narrow((Wide(a)*b+B-1)>>bits);}
static D lowerquot(D a,D b){return quo(Wide(a)*B,b);}
static D upper(D a,D b){return ceilq(Wide(a)*B,b);}
static D pow3low(D x){return mul(mul(x,x),x);}
static D pow3hi(D x){return ceilprod(ceilprod(x,x),x);}
static D pos(D x){return max(0LL,x);}
struct Drop { D p,q,dhMax,dhMin,work,limit; };
static D step(D left,D right,D ref,D seed,Drop *first,int size){
    // Integrate a bound on W, starting with the mean pressure term at the core surface.
    D x=mul(mul(seed,ref),seed), barrier=upper(first->q,3*pow3low(left));
    D umin=left,umax=right,ym=0,sum=0,hmax=0,small=B;
    for(auto t=first;t!=first+size;++t){
        D A=t->dhMax, L=t->p,H=t->q;
        if(umin<=A || umin>=B/2 || umax<umin)return seed;
        D ua=(B-upper(B-2*umin,B-2*A))/2;
        if(ua<B/24)return seed;
        D rl=pow3low(ua),rh=pow3hi(umax);
        D work=mul(x,L), grav=B-2*ua;
        if(ceilprod(x,L)*2>mul(ua,ua))return seed;
        D barrierMass=max(ym,mul(x,pos(barrier-upper(H,3*rl))));
        D extra=pos(grav-2*mul(ua,barrierMass));
        D z=upper(extra,rl+mul(rl,barrierMass)+work);
        D slope=pos(upper(z,ua)-lowerquot(B,3*pow3hi(ua)));
        barrier+=ceilprod(slope,H-L);
        D ymax=ceilprod(ref,pos(barrier-lowerquot(L,3*rh)));
        D inf=lowerquot(pos(B-2*umax-2*ceilprod(umax,ymax)),B+ymax+upper(ceilprod(ref,H),rl));
        D sup=upper(pos(grav-2*mul(ua,ym)),B+ym+lowerquot(work,rh));
        ym+=lowerquot(mul(x,mul(t->work,inf)),ceilprod(rh,umax));
        umax-=mul(inf,t->dhMin);
        D move=ceilprod(A,sup);
        umin=max(ua,umin-move);
        hmax+=A; small=min(small,sup);sum+=move;
        if(t->limit>=0)umin=max(umin,left-sum+mul(small,pos(hmax-t->limit)));
    }
    D c=ceilprod(ref,barrier);
    D j=seed;
    for(D digit=B/2;digit;digit/=2){
        D v=j+digit;
        if(v<B && ceilprod(ceilprod(ceilprod(c,v),v),v)<B-v)j=v;
    }
    return j;
}
struct Integral{
    D inner,outer;
    D operator()(D a,D b)const{return quo(Wide(a)*inner+Wide(b)*outer,B);}
};
static Integral create(int m,D i,D n){
    // Integration by parts on the interval in grid coordinates.
    Wide r=1,l=1,p=1;
    for(int j=0;j<m+1;++j){r*=i+1;l*=i;p*=n;}
    Wide area=(r-l)*(m+2),outer=(r*(i+1)-l*i)*(m+1)-i*area,den=p*(m+1)*(m+2);
    return {quo((area-outer)*B,den),quo(outer*B,den)};
}
struct Band {Integral m1,m4,k;};
extern "C" int check(D a,D b,D ref,D floorEnergy,D boundP,D alpha,Drop* table,int steps,D n,D *proof){
    D mass=43*B/100;
    for(int j=0;j<11;++j){
        D improved=step(a,b,ref,mass,table,steps);
        if(improved<=mass)break;
        mass=improved;
    }
    *proof=mass;
    D rad=lowerquot(mass,b);
    D f=mul(ref,mul(rad,rad)), eos=mul(f,floorEnergy), surface=mul(f,boundP);
    if(eos>3*b)return 1;
    static thread_local vector<Band> mesh;
    if((D)mesh.size()!=n){
        mesh.resize(n);
        for(D i=0;i<n;++i){
            auto u=create(1,i,n),v=create(4,i,n);
            mesh[i]={u,v,{u.inner-v.inner-1,u.outer-v.outer-1}};
        }
    }
    vector<D> G(n+1,a),moment(n+1),interior(n),exterior(n);
    for(int iter=1;iter<=180;++iter){
        D rise=0,total=0;
        for(D i=n-1;i>=0;--i){
            D density=G[i+1];
            D den=B-quo(Wide(2)*i*i*density,n*n);
            if(den<=0)return -iter;
            D p=surface+rise;
            D t=density+p;
            D e=eos+p+mul(alpha,rise);
            D h=lowerquot(mul(t,e),den);
            if(h>500*B)return 0;
            D dp=quo(Wide(i)*h,n*n);
            D j=i+1;
            D dm=mul(alpha,quo(Wide(moment[i])*n*n*n,j*j*j*j));
            D grad=mul(dm+dp,e)+mul(t,dp+mul(alpha,dp));
            D inner=h+lowerquot(grad+quo(Wide(2)*i*i*mul(h,dm),n*n),den);
            D outer=h+lowerquot(quo(Wide(4)*i*mul(h,density),n*n),den);
            auto &s=mesh[i];
            rise+=s.m1(inner,outer);
            total+=(interior[i]=s.m4(inner,outer));
            exterior[i]=s.k(inner,outer);
            if(mul(alpha,total)>3*b-eos)return iter+1;
        }
        D cum=0,ext=0;
        for(int i=0;i<n;++i){cum+=interior[i];moment[i+1]=max(moment[i+1],cum);}
        for(D i=n-1;i>0;--i){
            ext+=exterior[i];
            D k=quo(Wide(moment[i])*(n*n*n-i*i*i),i*i*i);
            G[i]=max(G[i],a+mul(alpha,ext+k)/3);
        }
    }
    return 0;
}
