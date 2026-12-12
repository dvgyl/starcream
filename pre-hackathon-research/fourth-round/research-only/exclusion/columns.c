// Independent pre-event lens calculation. The caller supplies only detector offsets and boxes.
#include <assert.h>
#include <stdint.h>
#include <math.h>
#include <float.h>
#include <stdlib.h>
#include <string.h>

typedef int64_t I;
typedef __int128 Z;
typedef struct { I lo, hi; } Span;
typedef struct { Z lo, hi; } Total;
typedef struct { int b0,b1,g0,g1; } Box;
typedef struct { double a,b,g; } Affine;
typedef struct { Affine y,x; } Ray;
typedef struct { double c,d,f,q,n; } Geometry;
enum { SIDE=28, SIZE=784, MAX_BOX=16 };
#define UNIT (INT64_C(6000000)<<30)
#define ONE (INT64_C(1)<<56)
_Static_assert(DBL_MANT_DIG==53 && FLT_RADIX==2 && FLT_EVAL_METHOD==0,"Require binary64");

static Geometry geometry(void) {
    const double e=hypot(.128,-.253), q=(1-e)/(1+e), f=sqrt(1-q*q);
    const double angle=atan2(.128,-.253)*.5;
    return (Geometry){cos(angle),sin(angle),f,q,2*q/((1+q)*f)};
}

static Ray sample(Geometry l, double i, double j) {
    const double y=i*.06-(-.0320002439118), x=j*.06-(-.01593327260276);
    const double dy=y-(-.029), dx=x-.080;
    const double u=l.c*dx+l.d*dy, v=l.c*dy-l.d*dx;
    const double d=sqrt(l.q*l.q*u*u+v*v+1e-8);
    const double ax=l.n*atan(l.f*u/d), ay=l.n*atanh(l.f*v/d);
    const double g2=.02095511620674982;
    return (Ray){{y-g2*dx,-l.c*ay-l.d*ax,dy},{x-g2*dy,-l.c*ax+l.d*ay,-dx}};
}

static inline Z minz(Z a,Z b){return a<b?a:b;}
static inline Z maxz(Z a,Z b){return a>b?a:b;}
static inline I quantize(double v) {
    assert(fabs(v)<8);
    return (I)floor(v*0x1p56);
}
// One integer unit above the floor includes the exact binary64 coefficient.
// Test all four products. This permits either sign on both intervals.
static inline Total corners(I z,int m,int n) {
    Z a=(Z)z*m, b=(Z)z*n;
    return (Total){minz(minz(a,b),minz(a+m,b+n)), maxz(maxz(a,b),maxz(a+m,b+n))};
}
// Conversion to the node grid uses a signed mathematical floor and ceiling.
static inline I reduced_floor(Z z) {
    const Z mask=((Z)1<<26)-1;
    return z>=0 ? (I)(z>>26) : -(I)(((-z)+mask)>>26);
}

typedef struct { I a,b,g; } Q;
static inline Q fixed(Affine t){return (Q){quantize(t.a),quantize(t.b),quantize(t.g)};}
static inline Span axis(Q q,Box box) {
    Total b=corners(q.b,box.b0,box.b1), g=corners(q.g,box.g0,box.g1);
    Z offset=(Z)q.a*1000000;
    I left=reduced_floor((offset+b.lo+g.lo)*115);
    I right=-reduced_floor(-(offset+1000000+b.hi+g.hi)*115);
    I center=27*(UNIT/2);
    return (Span){left+center,right+center};
}
static inline Span tent(Span a,I p) {
    I l=a.lo-p, r=a.hi-p;
    I dl=llabs(l), dr=llabs(r), far=dl>dr?dl:dr;
    I near=(l<=0 && r>=0)?0:(dl<dr?dl:dr);
    return (Span){far<UNIT ? UNIT-far : 0,near<UNIT ? UNIT-near : 0};
}
static inline int start(I x){return x<0?0:(int)(x/UNIT);}
static inline int stop(I x){return x>=26*UNIT?SIDE:(int)(x/UNIT)+2;}
static inline int absent(Span a){return a.hi<=-UNIT || a.lo>=SIDE*UNIT;}
static inline void accumulate(Total *out,Span y,Span x) {
    const int xe=stop(x.hi), ye=stop(y.hi);
    for(int i=start(y.lo); i<ye; i++) {
        Span v=tent(y,i*UNIT);
        for(int j=start(x.lo); j<xe; j++) {
            Span u=tent(x,j*UNIT);
            Total *p=&out[i*SIDE+j];
            p->lo+=(Z)v.lo*u.lo;
            p->hi+=(Z)v.hi*u.hi;
        }
    }
}
void lens(int i,int j,int n,int boxes,const Box *box,Span *out) {
    assert(i>=-85 && i<=85 && j>=-85 && j<=85);
    assert(n>=2 && n<=128 && !(n&(n-1)) && boxes>=1 && boxes<=MAX_BOX);
    Total sums[MAX_BOX][SIZE];
    for(int k=0;k<boxes;k++) {
        Box t=box[k];
        assert(-1300000<=t.b0 && t.b0<=t.b1 && t.b1<=1300000);
        assert(-250000<=t.g0 && t.g0<=t.g1 && t.g1<=250000);
    }
    memset(sums,0,(size_t)boxes*sizeof(sums[0]));
    Geometry l=geometry();
    for(int p=0;p<n;p++)for(int r=0;r<n;r++){
        Ray ray=sample(l,i+((p+.5)/n-.5),j+((r+.5)/n-.5));
        Q v=fixed(ray.y), u=fixed(ray.x);
        for(int k=0;k<boxes;k++) {
            Span y=axis(v,box[k]); if(absent(y)) continue;
            Span x=axis(u,box[k]); if(absent(x)) continue;
            accumulate(sums[k],y,x);
        }
    }
    // Return the average times 6000000^2 * 2^6. All sums are nonnegative.
    int shift=54+2*__builtin_ctz((unsigned)n);
    const Z tail=((Z)1<<shift)-1;
    for(int k=0;k<boxes;k++)for(int t=0;t<SIZE;t++){
        Total v=sums[k][t];
        out[k*SIZE+t]=(Span){(I)(v.lo>>shift),(I)((v.hi+tail)>>shift)};
    }
}
void test_ray(double i,double j,Ray *out){ *out=sample(geometry(),i,j); }
void test_axis(Affine *a,Box *box,Span *out){ *out=axis(fixed(*a),*box); }
