// Integer lower and upper bounds for the stellar comparison. All quantities are nonnegative.
#include <algorithm>
#include <cstdint>
#include <vector>
#include <cassert>
using namespace std;
using I = int64_t;
using W = __int128;
#ifndef SCALE
#define SCALE 10000000000000LL
#endif
constexpr I Q=SCALE;
static inline I down(I a,I b){return W(a)*b/Q;}
static inline I up(I a,I b){return (W(a)*b+Q-1)/Q;}
static inline I divlo(I a,I b){return W(a)*Q/b;}
static inline I divhi(I a,I b){return (W(a)*Q+b-1)/b;}
static inline I sq(I a){return down(a,a);}
static inline I cube(I a){return down(sq(a),a);}
static inline I ch(I a){return up(up(a,a),a);}
struct Cell{I p,q,h,d,j,budget;};
static I envelope(I a,I b,I X,I v,const Cell* c,int N){
    // W = (y-1)/x + p/(3u^3). p and epsilon have units of 1000 MeV/fm^3.
    I xl=down(X,sq(v)), xh=X;
    I low=a,high=b,y=Q,w=divhi(c[0].q,3*cube(a));
    I hsum=0,prev=0,amin=Q;
    for(int i=0;i<N;i++){
        auto [p,q,h,d,j,budget]=c[i];
        if(low<=h || low>=Q/2 || high<low || w>20000*Q)return -1;
        I u=divlo(low-h,Q-2*h);
        if(u<Q/24)return -1;
        I u3=cube(u), u3h=ch(high);
        I ah=divhi(max(I(0),Q-2*down(u,y)),y+divlo(down(xl,p),u3h));
        I yc=max(y,Q+down(xl,max(I(0),w-divhi(q,3*u3))));
        if(divhi(up(xl,p),sq(u))>Q/2)return -1;
        I deriv=0;
        if(2*down(u,yc)<Q){
            I factor=divhi(Q-2*down(u,yc),down(yc,u3)+down(xl,p));
            deriv=max(I(0),divhi(factor,u)-divlo(Q,3*ch(u)));
        }
        w+=up(q-p,deriv);
        I Y=Q+up(xh,max(I(0),w-divlo(p,3*u3h)));
        I al=divlo(max(I(0),Q-2*up(high,Y)),Y+divhi(up(xh,q),u3));
        I change=up(ah,h);
        low=max(u,low-change);
        if(budget>=0){
            amin=min(amin,ah); hsum+=h; prev+=change;
            low=max(low,a-prev+down(amin,max(I(0),hsum-budget)));
        }
        y+=divlo(down(down(xl,al),j),up(u3h,high));
        high-=down(al,d);
    }
    I coef=up(X,w);
    I l=v,r=Q;
    while(r>l+1){
        I m=(l+r)/2;
        if(m+up(coef,ch(m))<Q)l=m;else r=m;
    }
    return l;
}
// Integrate an affine minorant of the pressure gradient factor in each shell.
struct Shell{I l,delta,L,R; W slope; I w1a,w1b,w4a,w4b; W invc;};
static vector<Shell> mesh(int n){
    vector<Shell> s(n);
    for(I i=0;i<n;i++){
        I k=i+1, N=n;
        I den=30*N*N*N*N*N;
        I A=15*i*i*i*i+20*i*i*i+15*i*i+6*i+1;
        I B=15*i*i*i*i+40*i*i*i+45*i*i+24*i+5;
        // Integrals in x=Ns-i of (i+x)^4 (1-x) and (i+x)^4 x.
        s[i]={i*Q/N,Q/N,(i*i*Q)/(N*N),(k*k*Q)/(N*N),
              W(N)*N*N*Q/(k*k*k*k),
              (3*i+1)*Q/(6*N*N),(3*i+2)*Q/(6*N*N),
              I(W(A)*Q/den),I(W(B)*Q/den), W(N)*N*N*Q/(k*k*k)};
    }
    return s;
}
static int core(I a,I b,I x,I p,I e,I alpha,int n,int maxpass,I &excess){
    I V0=down(x,p), E0=down(x,e);
    if(E0>3*b){excess=E0-3*b;return 1;}
    static thread_local vector<Shell> S;
    if((int)S.size()!=n)S=mesh(n);
    vector<I> D(n+1,a),M(n+1),I4(n),I1(n),K(n);
    for(int pass=1;pass<=maxpass;pass++){
        I V=V0,tot=0;
        for(int i=n-1;i>=0;i--){
            const auto &s=S[i];
            I d=D[i+1],den=Q-2*down(s.L,d);
            if(den<=0){excess=1-den;return -pass;}
            I A=E0+V+down(alpha,V-V0);
            I g=divlo(down(d+V,A),den);
            // If g grows too large the current proof stops without a conclusion.
            if(g>500*Q || d>10*Q || V>10*Q)return 0;
            I dv=down(down(s.delta,s.l),g);
            I dd=down(alpha,I(s.slope*M[i]/Q));
            I gr=g+divlo(4*down(down(d,s.l),down(s.delta,g)),den);
            I gl=g+divlo(2*down(down(s.L,dd),g)+down(A,dd+dv)+down(d+V,down(alpha+Q,dv)),den);
            I1[i]=down(s.w1a,gl)+down(s.w1b,gr);
            I4[i]=down(s.w4a,gl)+down(s.w4b,gr);
            K[i]=down(s.w1a-s.w4a-1,gl)+down(s.w1b-s.w4b-1,gr);
            V+=I1[i]; tot+=I4[i];
            if(E0+down(alpha,tot)>3*b){excess=E0+down(alpha,tot)-3*b;return pass+1;}
        }
        I pre=0;
        for(int i=0;i<n;i++){
            pre+=I4[i]; M[i+1]=max(M[i+1],pre);
        }
        I tail=0;
        for(int i=n-1;i>=1;i--){
            tail+=K[i];
            I massMoment=tail+I((S[i-1].invc-Q)*M[i]/Q);
            // Both kernel terms have nonnegative weights.
            D[i]=max(D[i],a+down(alpha,max(I(0),massMoment))/3);
        }
    }
    return 0;
}
extern "C" int prove(I a,I b,I X,I p,I e,I alpha,const Cell* cells,int N,int n,int passes,int steps,I start,I* result){
    I v=start;
    for(int i=0;i<steps;i++){
        I next=envelope(a,b,X,v,cells,N);
        if(next<=v)break;
        v=next;
    }
    result[0]=v;
    I x=divlo(down(X,sq(v)),up(b,b));
    return core(a,b,x,p,e,alpha,n,passes,result[1]);
}
