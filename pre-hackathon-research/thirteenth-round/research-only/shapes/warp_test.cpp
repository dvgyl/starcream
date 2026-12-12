// Pre-event research. Check the scan on finite tables with and without uncertain positions.
#include "warped.cpp"
#include <random>
struct SpanCheck {
    int lo,hi,bot,top;
    Int v;
};
int main(){
    std::mt19937 mt(7046);
    auto random=[&](int n){return int(mt()%unsigned(n));};
    for(int test=0;test<30;test++){
        int n=test==0?65:test<5?35:6+random(13),z=n+1;
        std::vector<Int> p(z*z),b(z*z),s(4*NB*z);
        std::vector<SpanCheck> spans;
        for(int i=1;i<=n;i++)for(int j=1;j<=n;j++){
            p[i*z+j]=test%5?random(9):0;
            b[i*z+j]=random(18);
        }
        for(int i=0;i<12;i++){
            int x=random(n),y=random(n),u=random(n),v=random(n);
            int lo=min(x,y),hi=max(x,y),bot=min(u,v)/BAND,top=max(u,v)/BAND;
            Int value=random(100);
            spans.push_back({lo,hi,bot,top,value});
            for(int j=0;j<2;j++){
                int col=(j?hi:lo)+1;
                s[(2*j*NB+bot+1)*z+col]+=value;
                s[((2*j+1)*NB+top+1)*z+col]+=value;
            }
        }
        auto prefix=[&](Int *a,int m){
            for(int i=1;i<m;i++)for(int j=1;j<z;j++){
                auto k=i*z+j;
                a[k]+=a[k-z]+a[k-1]-a[k-z-1];
            }
        };
        prefix(p.data(),z);prefix(b.data(),z);
        for(int i=0;i<4;i++)prefix(s.data()+i*NB*z,NB);
        auto sum=[&](const std::vector<Int>&a,int i,int j,int l,int h){
            if(i>j||l>h)return Int(0);
            return a[(j+1)*z+h+1]-a[i*z+h+1]-a[(j+1)*z+l]+a[i*z+l];
        };
        Int result[6]={};
        warp_peak(n,2,p.data(),b.data(),s.data(),result);
        auto eval=[&](int i,int j,int l,int h){
            Int v=sum(p,i,j,l,h)-sum(b,i+2,j-2,l+2,h-2);
            for(auto a:spans)
                if(a.lo<=h&&a.hi>=l&&a.bot<=j/BAND&&a.top>=i/BAND)v+=a.v;
            return v;
        };
        Int best=0;
        for(int i=0;i<n;i++)for(int j=i;j<n;j++)
            for(int l=0;l<n;l++)for(int h=l;h<n;h++)best=max(best,eval(i,j,l,h));
        assert(best==result[0]);
        assert(!best||best==eval(result[2],result[3],result[4],result[5]));
    }
    for(int i=-11000;i<11000;i++){
        double x=i/1000.,y=(i+1)/1000.;
        assert(warpX(y)>warpX(x)&&warpY(y)>warpY(x));
    }
    assert(warpX(-11)==-EDGE&&warpX(11)==EDGE&&warpY(-11)==-EDGE&&warpY(11)==EDGE);
    std::puts("Checked the coordinate maps and 30 exhaustive rectangle scans.");
}

