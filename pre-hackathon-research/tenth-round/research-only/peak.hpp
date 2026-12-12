#include <algorithm>
#include <vector>
#include <cassert>
#include <cstdint>
using Int = int64_t;
struct Peak {
    int n,k;
    const Int *p,*b,*lo,*hi;
    Int best=0,calls=0;
    int area[4]={};
    Peak(int N,int K,const Int *P,const Int *B,const Int *Span):n(N),k(K),p(P),b(B),lo(Span),hi(Span+N+1){assert(n>2*k && k>=0);}
    Int bound(int i,int l,int j,int h,bool record){
        // Positive rows [i,h]. Negative rows [l+k,j-k].
        calls++;
        int z=n+1;
        auto P=p+(h+1)*z, Q=p+i*z;
        auto B=b, C=b;
        if(l+k<=j-k){B=b+(j+1-k)*z;C=b+(l+k)*z;}
        int first=0, ax=0,ay=0;
        Int ready=0,top=0;
        for(int a=0;a+2*k<=n;a++){
            Int x=Q[a]-P[a]+B[a+k]-C[a+k]-hi[a];
            if(x>ready || a==0){ready=x;first=a;}
            int e=a+2*k;
            Int v=ready+P[e]-Q[e]-B[e-k]+C[e-k]+lo[e];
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
extern "C" void peak_rect(int n,int k,Int *p,Int *b,Int *span,Int *result){
    Peak r(n,k,p,b,span);
    r.run();
    result[0]=r.best;result[1]=r.calls;
    for(int j=0;j<4;j++) result[2+j]=r.area[j];
}
