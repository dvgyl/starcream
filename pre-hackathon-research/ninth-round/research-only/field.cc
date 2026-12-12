#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdlib>
#include <iostream>
using namespace std;
using I=int64_t;
using W=__int128;
constexpr I Q=1LL<<36,H=1LL<<54,T=1LL<<30;
constexpr I guard=1LL<<21;
static_assert(sizeof(I)==8 && sizeof(W)==16);
void check(bool ok) {
    if(!ok) { cerr<<"Range check failed\n";exit(2); }
}
I read(I a,I b) {
    I v;
    if(!(cin>>v) || v<a || v>b) {cerr<<"Invalid field parameter\n";exit(2);}
    return v;
}
struct Bounds { I lo,hi; };
struct Rule {I vl,vh,n,err;};
I c,s;
W sq(I u){return W(u)*u;}
W rounded_up(W a,W b){return (a+b-1)/b;}
Bounds gaussian(I y,I x,I d,const Rule &r) {
    check(abs(y)<=6*d && abs(x)<=6*d);
    I a=abs(I((W(c)*x-W(s)*y)/d));
    I b=abs(I((W(s)*x+W(c)*y)*100000/(d*46839)));
    check(a<13*Q&&b<27*Q);
    W bottom=sq(max(I(0),a-32))+sq(max(I(0),b-32));
    W top=sq(a+32)+sq(b+32);
    W vmin=2*W(Q)*r.vl,vmax=2*W(Q)*r.vh;
    if(bottom>=40*vmax) return {0,guard+1};
    constexpr I count=22;
    W step=H>>count;
    W dl=bottom*step/vmax,dh=rounded_up(top*step,vmin);
    I lo=I(max(W(0),H-dh));
    I hi=I(rounded_up(sq(H),H+dl));
    for(int k=0;k<count;k++){
        lo=I(sq(lo)/H);
        hi=I((sq(hi)+H-1)/H);
    }
    check(0<=lo&&lo<=hi&&hi<=H);
    return {max(I(0),lo-guard),min(H,hi+guard)};
}
Bounds average(I i,I j,const Rule&r,bool continuous) {
    I y=6000*i+760,x=6000*j+1460;
    W nearest=sq(max(I(0),abs(y)-3000))+sq(max(I(0),abs(x)-3000));
    if(nearest*Q>=80*W(r.vh)*10000000000LL)return {0,1};
    I n=continuous?r.n:5;
    I end=continuous?n+1:n;
    W l=0,h=0;
    auto weight=[&](I k)->I{
        if(!continuous || k==0 || k==n)return 1;
        return k%2?4:2;
    };
    for(I a=0;a<end;a++)for(I b=0;b<end;b++){
        I p=continuous?6000*a-3000*n:6000*(a-2);
        I q=continuous?6000*b-3000*n:6000*(b-2);
        auto g=gaussian(y*n+p,x*n+q,n*100000,r);
        I k=weight(a)*weight(b);
        l+=W(k)*g.lo;h+=W(k)*g.hi;
    }
    W den=(continuous?9*n*n:25)*(H/T);
    I err=continuous?r.err:0;
    I lower=I(l/den),upper=I(rounded_up(h,den));
    check(0<=lower&&lower<=upper&&upper<=T);
    return {max(I(0),lower-err),min(T,upper+err)};
}
int main() {
    ios::sync_with_stdio(false);
    c=read(0,Q);s=read(0,Q);
    array<Rule,13> rules;
    for(auto &r:rules) {
        r.vl=read(1,37*Q);
        r.vh=read(r.vl+1,r.vl+1);
        r.n=read(2,512);
        check(r.n%2==0);
        r.err=read(1,T);
    }
    for(I i=-85;i<=85;i++)for(I j=-85;j<=85;j++)for(auto &r:rules)
        for(bool opt:{false,true}) {
            auto g=average(i,j,r,opt);
            cout.write(reinterpret_cast<const char*>(&g.lo),sizeof(I));
            cout.write(reinterpret_cast<const char*>(&g.hi),sizeof(I));
        }
    check(cout.good());
}
