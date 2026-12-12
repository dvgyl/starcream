// Adapted from the pre-event correlated calculation for unequal parameter widths.
#include <algorithm>
#include <array>
#include <cfenv>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <limits>
#include <string>
#include <vector>
using I = int64_t;
using W = __int128;
using namespace std;
constexpr int side=30, span=171, border=85, npx=6680, ps=71;
constexpr I D=10000000000LL, Q=1LL<<38, T=1LL<<28, U=1LL<<40, F=1LL<<48;
constexpr I cut=1536, allowance=1LL<<15;
static_assert(numeric_limits<double>::is_iec559 && numeric_limits<double>::digits==53);
static_assert(sizeof(W)==16);
[[noreturn]] void fail(const char *s) { cerr<<s<<endl; exit(2); }
void check(bool ok,const char *s){if(!ok) fail(s);}
I read(I a,I b) {I v; if(!(cin>>v) || v<a || v>b) fail("Bad input integer"); return v;}
I down(I a,I b) { return a/b-(a%b<0); }
I div_hi(W x, W d){ W a=x/d+(x%d>0); check(a>=-U && a<=33*U,"mean exceeds cap");return I(a);}
I div_lo(W x, W d){ W a=x/d-(x%d<0); check(a>=-U && a<=33*U,"mean exceeds cap");return I(a);}
void write_big(W x) {
    if(x<0) {cout<<'-'; x=-x;}
    char a[48]; int i=0;
    do{a[i++]=char('0'+x%10);x/=10;}while(x>0);
    while(i>0)cout<<a[--i];
    cout<<' ';
}
struct Range {I l,h;};
struct Pair {I c,r;};
struct Tap {I a,b;};
struct Result {W a,b,c,d;};
struct Box {I y,x;};
struct Model {
    I src[side][side]={}, fg[13]={};
    Box off[npx];
    Tap kernel[ps][ps];
    bool active[side+1][side+1]={};
    double C,S,N,f,q, width[13],co,si;
    Model() {
        check(fegetround()==FE_TONEAREST,"need nearest binary64");
        I total=0;
        for(auto &row:src)for(auto &v:row)total+=v=read(0,32*D);
        for(auto &v:fg)total+=v=read(0,32*D);
        check(total<=32*D,"cap");
        for(int i=0;i<side;i++)for(int j=0;j<side;j++)if(src[i][j])
            for(int a=i;a<=i+1;a++)for(int b=j;b<=j+1;b++)active[a][b]=true;
        for(auto &p:off){p.y=read(-50,50); p.x=read(-50,50);}
        for(auto &row:kernel)for(auto &p:row) {
            p.a=read(-(1LL<<52),1LL<<52); p.b=read(-(1LL<<52),1LL<<52);
            check((p.a>=0&&p.b>=0)||(p.a<=0&&p.b<=0),"limb signs");
        }
        double e=hypot(.128,-.253),phi=atan2(.128,-.253)/2;
        q=(1-e)/(1+e); f=sqrt(1-q*q); C=cos(phi); S=sin(phi); N=2*q/((1+q)*f);
        co=cos(1.46573); si=sin(1.46573);
        for(int m=0;m<13;++m)width[m]=.02*pow(300.,m/12.);
    }
    Range foreground(int i,int j) const {
        W l=0,h=0;
        for(int k=-2;k<=2;k++)for(int t=-2;t<=2;t++){
            double y=.06*(i+k/5.)+.00760, x=.06*(j+t/5.)+.01460;
            double xx=co*x-si*y, yy=(co*y+si*x)/.46839;
            double r=xx*xx+yy*yy;
            for(int m=0;m<13;m++)if(fg[m]){
                double v=exp(-.5*r/(width[m]*width[m]));
                check(0<=v&&v<=1,"bad foreground");
                I v0=I(v*F);
                l+=W(fg[m])*max(I(0),v0-allowance);
                h+=W(fg[m])*min(F,v0+1+allowance);
            }
        }
        return {div_lo(l,25*D*(F/U)),div_hi(h,25*D*(F/U))};
    }
    static I fixed(double z){if(!(z>=-8&&z<=8))fail("bad ray coefficient");return I(z*Q);}
    struct Axis {
        I mid, vb, vg;
        Axis(double a,double b,double g){
            I t=fixed(a),v=fixed(b),w=fixed(g);
            mid=29*Q/2+(500*t+600*v-89*w)*115/3000;
            vb=v; vg=w;
        }
        Range corner(I r,int c) const {
            I b=r/1024,g=r%1024;
            I shift=115*(b*(c&1?vb:-vb)+g*(c&2?vg:-vg))/6000000;
            I centre=mid+shift;
            return {down(centre-cut,Q/T),-down(-centre-cut,Q/T)};
        }
        Range eval(I r) const {
            I b=r/1024,g=r%1024;
            I err=cut+(115*(b*abs(vb)+g*abs(vg))+5999999)/6000000;
            return {down(mid-err,Q/T),-down(-mid-err,Q/T)};
        }
    };
    W value(I y,I x) const {
        I iy=down(y,T), ix=down(x,T), dy=y-iy*T,dx=x-ix*T;
        W z=0;
        for(int a=0;a<=1;a++)for(int b=0;b<=1;b++){
            if(0<=iy+a&&iy+a<side&&0<=ix+b&&ix+b<side)
                z+=W(src[iy+a][ix+b])*(a?dy:T-dy)*(b?dx:T-dx);
        }
        return z;
    }
    bool overlap(Range y,Range x) const {
        if(y.h<=-T||x.h<=-T||y.l>=side*T||x.l>=side*T)return false;
        for(I i=max(I(-1),down(y.l,T));i<=min(I(side-1),down(y.h,T));i++)
            for(I j=max(I(-1),down(x.l,T));j<=min(I(side-1),down(x.h,T));j++)
                if(active[i+1][j+1])return true;
        return false;
    }
    struct Sum {W l=0,h=0; I hits=0;};
    void add(Sum &s,Range y,Range x,W residual=0) const {
        if(residual==0&&!overlap(y,x))return;
        W lo=W(33)*D*T*T,hi=0;
        for(I a=y.l;;a=min(y.h,(down(a,T)+1)*T)){
            for(I b=x.l;;b=min(x.h,(down(b,T)+1)*T)){
                W z=value(a,b);
                lo=min(lo,z);hi=max(hi,z);
                if(b==x.h)break;
            }
            if(a==y.h)break;
        }
        s.l+=lo-residual;s.h+=hi+residual;s.hits++;
    }
    I node(I y,I x) const {
        return (0<=y&&y<side&&0<=x&&x<side)?src[y][x]:0;
    }
    void enclosure(const Axis &Y,const Axis &X,I w,Sum *p) const {
        Range y=Y.eval(w),x=X.eval(w);
        if(!overlap(y,x))return;
        I a=down(y.l,T),b=down(x.l,T);
        if(down(y.h,T)!=a||down(x.h,T)!=b) {
            Sum all;
            add(all,y,x);
            for(int c=0;c<4;c++) {
                p[c].l+=all.l; p[c].h+=all.h; p[c].hits++;
            }
            return;
        }
        I diff=node(a,b)-node(a+1,b)-node(a,b+1)+node(a+1,b+1);
        I ry=(y.h-y.l+1)/2,rx=(x.h-x.l+1)/2;
        W residual=W(abs(diff))*ry*rx;
        for(int c=0;c<4;c++)add(p[c],Y.corner(w,c),X.corner(w,c),residual);
    }
    void ray(double y,double x,const vector<I> &r,vector<Sum> &s) const {
        constexpr double g2=.02095511620674982;
        double dy=y-(-.029),dx=x-.080;
        double u=C*dx+S*dy, v=C*dy-S*dx;
        double den=sqrt(q*q*u*u+v*v+1e-8);
        double ax=N*atan(f*u/den), ay=N*atanh(f*v/den);
        Axis Y(y-g2*dx,-C*ay-S*ax,dy);
        Axis X(x-g2*dy,-C*ax+S*ay,-dx);
        if(!overlap(Y.eval(r.back()),X.eval(r.back())))return;
        for(size_t k=0;k<r.size();k++)enclosure(Y,X,r[k],&s[4*k]);
    }
    void level(int n,const vector<I> &r,const vector<Range> &fgs) const {
        vector<vector<Pair>> im(r.size()*4,vector<Pair>(span*span));
        vector<I> count(im.size());
        vector<Sum> sums(im.size());
        vector<double> xs(size_t(n),0.),ys(size_t(n),0.);
        for(int i=-border;i<=border;i++) {
            for(int k=0;k<n;k++) ys[size_t(k)]=(i+((k+.5)/n-.5))*.06-(-.0320002439118);
            for(int j=-border;j<=border;j++){
                size_t z=size_t((i+border)*span+j+border);
                for(int k=0;k<n;k++) xs[size_t(k)]=(j+((k+.5)/n-.5))*.06-(-.01593327260276);
                fill(sums.begin(),sums.end(),Sum{});
                for(auto y:ys)for(auto x:xs)ray(y,x,r,sums);
                for(size_t k=0;k<im.size();k++){
                    const auto &a=sums[k];
                    count[k]+=a.hits;
                    W d=W(n)*n*D*(T*T/U);
                    I l=fgs[z].l+div_lo(a.l,d),h=fgs[z].h+div_hi(a.h,d);
                    check(-U<=l&&l<=h&&h<=34*U,"impossible brightness");
                    im[k][z]={l+h,h-l};
                }
            }
        }
        for(size_t k=0;k<im.size();k++){
            cout<<"N "<<n<<" "<<r[k/4]<<" "<<(k%4)<<" "<<count[k]<<'\n';
            for(auto p:off) {
                Result w={};
                for(int a=0;a<ps;a++) {
                    int start=int(p.y+border+35-a)*span+int(p.x+border+35);
                    for(int b=0;b<ps;b++){
                        auto [u,v]=kernel[a][b];
                        auto [c,d]=im[k][size_t(start-b)];
                        w.a+=W(u)*c;w.b+=W(v)*c;
                        w.c+=W(abs(u))*d;w.d+=W(abs(v))*d;
                    }
                }
                write_big(w.a);write_big(w.b);write_big(w.c);write_big(w.d);
                cout<<'\n';
            }
            cout.flush();
        }
    }
};
int main(int argc,char** argv) {
    ios::sync_with_stdio(false);
    cin.tie(nullptr);
    check(argc>=4&&argc<=67,"usage: optic first_side last_side radius...");
    auto parse=[](const string &s,I l,I h){
        size_t end=0;I v=stoll(s,&end);
        check(end==s.size()&&l<=v&&v<=h,"argument range");return v;
    };
    I a=parse(argv[1],2,128),b=parse(argv[2],a,128);
    check(!(a&(a-1))&&!(b&(b-1)),"side length");
    vector<I> r;
    for(int k=3;k<argc;k++) {
        I w=parse(argv[k],0,512*1024+512);
        check(w%1024<=512 && (r.empty()||r.back()%1024<=w%1024),"nested widths");
        r.push_back(w);
    }
    check(is_sorted(r.begin(),r.end()),"unsorted radii");
    Model M;
    vector<Range> fg;
    for(int i=-border;i<=border;i++)for(int j=-border;j<=border;j++)fg.push_back(M.foreground(i,j));
    for(int n=int(a);n<=b;n*=2)M.level(n,r,fg);
}
