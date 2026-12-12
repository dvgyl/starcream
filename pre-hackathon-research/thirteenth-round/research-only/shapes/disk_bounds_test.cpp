// Independent finite checks of the circle and outer chart row formulas.
#include "disk.cpp"
#include <random>
using Large=__int128;
Large quadratic(int a,L v,int x){return Large(a)*x*x-2*Large(v)*x;}
Large minimum_scaled(int a,L v,int x){
    if(a && L(a)*(x-1)<=v && v<=L(a)*(x+1))return -Large(v)*v;
    return max(a,1)*min(quadratic(a,v,x-1),quadratic(a,v,x+1));
}
Large maximum_at(int a,L v,int x){return max(quadratic(a,v,x-1),quadratic(a,v,x+1));}
bool possible_arc(Solver::Arc d,int q,int x,int y){
    L s=L(16)*q;
    auto m=[&](int b,int x){return minimum_scaled(d.al,s*b,x);};
    Large v=min(m(d.bl,x),m(d.bh,x))+min(m(d.cl,y),m(d.ch,y));
    return v<=Large(max(1,d.al))*32*q*q*d.dh;
}
bool certain_arc(Solver::Arc d,int q,int x,int y){
    L s=L(16)*q;
    auto m=[&](int b,int x){return maximum_at(d.ah,s*b,x);};
    Large v=max(m(d.bl,x),m(d.bh,x))+max(m(d.cl,y),m(d.ch,y));
    return v<Large(32)*q*q*d.dl;
}
int main(){
    std::mt19937 mt(2041);
    auto randn=[&](int a,int b){return a+int(mt()%unsigned(1+b-a));};
    double params[17]={};params[16]=26;
    Lens lens(params);
    L stats[200]={};
    Deposit deposit(lens,4,stats);
    Solver sol(deposit,0,1,16,0);
    int checked=0;
    Table a;
    a.h=16;a.n=34;a.a.resize(34*34);
    for(int rep=0;rep<50000;rep++){
        int k=randn(0,8),q=1<<k;
        a.q=q;
        int y=randn(-16,16),x=randn(-16,16);
        int A=randn(0,BASE),B=randn(-BASE,BASE),C=randn(-BASE,BASE);
        if(rep%4==0)A=0;
        if(rep%7==0)B=0;
        if(rep%5==0)C=0;
        if(rep%13==0)B=BASE;
        L val=L(A)*(sq(y)+sq(x))-L(32)*q*(L(B)*x+L(C)*y);
        int D=int(val/(L(32)*q*q));
        if(rep%11==0)D=randn(-1024*BASE,1024*BASE);
        auto j=[&](){return randn(0,BASE/4);};
        Solver::Arc arc{max(0,A-j()),min(BASE,A+j()),max(-BASE,B-j()),min(BASE,B+j()),
            max(-BASE,C-j()),min(BASE,C+j()),D-j(),D+j()};
        if(rep%3==0)arc={A,A,B,B,C,C,D,D};
        bool possible=possible_arc(arc,q,x,y),certain=certain_arc(arc,q,x,y);
        assert(!certain||possible);
        int m=BASE/q,X=x*m+randn(-BASE,BASE),Y=y*m+randn(-BASE,BASE);
        int r=randn(0,2*BASE);
        Box box{X-j(),X+j(),Y-j(),Y+j(),r,r+j()};
        if(rep%3==0)box={X,X,Y,Y,r,r};
        if(rep%17==0)box={x*m,x*m,y*m,y*m,0,0};
        if(rep%19==0)box={x*m-3*m,x*m-3*m,y*m-4*m,y*m-4*m,5*m,5*m};
        L near=sq(max(0,max(box.xl-(x+1)*m,(x-1)*m-box.xh)))+
               sq(max(0,max(box.yl-(y+1)*m,(y-1)*m-box.yh)));
        L far=sq(max(abs(box.xh-x*m),abs(box.xl-x*m))+m)+
              sq(max(abs(box.yh-y*m),abs(box.yl-y*m))+m);
        for(int sign:{1,-1}){
            auto first=a.a.begin()+(y+a.h)*a.n;
            std::fill(first,first+a.n,Mass{});
            a.i0=a.i1=y;
            a.deposit(y,x,Mass{sign>0?1:0,sign<0?1:0});
            a.prefix();
            L v=sol.arc(a,arc);
            assert(v>=(sign>0?int(possible):-int(certain)));
            assert(v<=int(sign>0));
            assert(sol.circle<false>(a,box,k)==(sign>0?int(near<=sq(box.rh)):-int(far<sq(box.rl))));
            ++checked;
        }
    }
    std::printf("Checked %d signed row cases.\n",checked);
}

