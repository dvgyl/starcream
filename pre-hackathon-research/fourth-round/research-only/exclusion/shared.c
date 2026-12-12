// The same two lens parameters apply to all rays and detector offsets in a column.
#include "columns.c"

typedef struct { I center, b, g, half; } Line;
typedef struct { I c,b,g,e; } Term;
typedef struct { Z c,b,g,e; } Expansion;
typedef struct { int b,g; } Width;

// Use the normalized parameters u,v in [-1,1]. A line gives center + b*u + g*v.
// The exact coordinate differs by less than 9 units. The half-width includes this error.
static inline Line line(Q q, Width w) {
    Z origin=(Z)q.a*1000000+(Z)q.b*1200000-(Z)q.g*178000;
    I center=27*(UNIT/2)+reduced_floor(115*origin);
    I b=reduced_floor((Z)q.b*w.b*115);
    I g=reduced_floor((Z)q.g*w.g*115);
    I half=llabs(b)+llabs(g)+9;
    assert(half<UNIT/4);
    return (Line){center,b,g,half};
}
// Each nonnegative tent is 1-Lipschitz. A constant approximation works at a kink.
// A linear approximation costs at most 9 units plus the slope jump times the overshoot.
static inline Term basis(Line l,I p) {
    I d=l.center-p, a=llabs(d), h=l.half;
    if(a>=UNIT) {
        I edge=a-UNIT;
        return (Term){0,0,0,h>edge?h-edge:0};
    }
    I t=UNIT-a;
    I jump=a<h ? 2*(h-a) : (t<h ? h-t : 0);
    if(jump+9>=h) return (Term){t,0,0,h};
    I slope=d<0?1:-1;
    return (Term){t,slope*l.b,slope*l.g,jump+9};
}
static inline void expand(Expansion *s,Line y,Line x) {
    I x0=x.center-x.half,x1=x.center+x.half;
    I y0=y.center-y.half,y1=y.center+y.half;
    if(x1<=-UNIT||x0>=28*UNIT||y1<=-UNIT||y0>=28*UNIT) return;
    const int xe=stop(x1),ye=stop(y1);
    for(int i=start(y0);i<ye;i++){
        Term v=basis(y,i*UNIT);
        if(!v.c && !v.e) continue;
        for(int j=start(x0);j<xe;j++){
            Term u=basis(x,j*UNIT);
            if(!u.c && !u.e) continue;
            Expansion *p=&s[i*SIDE+j];
            p->c+=(Z)v.c*u.c;
            p->b+=(Z)v.c*u.b+(Z)u.c*v.b;
            p->g+=(Z)v.c*u.g+(Z)u.c*v.g;
            p->e+=(Z)v.c*u.e+(Z)u.c*v.e+(Z)y.half*x.half;
        }
    }
}
static inline I down(Z v,int shift,Z tail) {
    return v>=0?(I)(v>>shift):-(I)(((-v)+tail)>>shift);
}
void coherent(int i,int j,int n,int count,const Width *widths,Term *out) {
    assert(i>=-85 && i<=85 && j>=-85 && j<=85);
    assert(n>=2 && n<=128 && !(n&(n-1)) && count>=1 && count<=MAX_BOX);
    Expansion sums[MAX_BOX][SIZE];
    for(int z=0;z<count;z++)
        assert(widths[z].b>=0 && widths[z].b<=500 && widths[z].g>=0 && widths[z].g<=500);
    memset(sums,0,(size_t)count*sizeof(sums[0]));
    Geometry l=geometry();
    for(int p=0;p<n;p++)for(int r=0;r<n;r++){
        Ray ray=sample(l,i+((p+.5)/n-.5),j+((r+.5)/n-.5));
        Q y=fixed(ray.y), x=fixed(ray.x);
        for(int k=0;k<count;k++) {
            Line yy=line(y,widths[k]);
            if(yy.center+yy.half<=-UNIT||yy.center-yy.half>=28*UNIT) continue;
            expand(sums[k],yy,line(x,widths[k]));
        }
    }
    int shift=54+2*__builtin_ctz((unsigned)n);
    const Z tail=((Z)1<<shift)-1;
    for(int k=0;k<count;k++)for(int t=0;t<SIZE;t++){
        Expansion v=sums[k][t];
        // Three units pay for the three floors before the signed projection.
        Term a={down(v.c,shift,tail),down(v.b,shift,tail),down(v.g,shift,tail),
            (I)((v.e+tail)>>shift)+(v.e!=0?3:0)};
        out[k*SIZE+t]=a;
    }
}
