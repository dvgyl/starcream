// Bounds on centred midpoint grids with the real lens equations.
// This file reuses the interval operations and lens constants.
#include "continuous_area.cpp"

namespace {
struct Grids {
    const Lens &z;
    const L *amp;
    std::vector<int> active;
    const I bmax, shear, rt2;
    L visited[8]={}, omitted[8]={};
    std::array<Proof,7> *image;
    Grids(const Lens &lens,const L *a):
        z(lens),amp(a),bmax(z.b0.top()+I(z.max_b)/1000000),
        shear(z.g0.top()+I(z.max_g)/1000000+z.g2.top()),rt2(root(2)) {
        for(int k=0;k<900;k++) if(amp[k]) active.push_back(k);
    }
    void visit(double yi,double xi,double d,int depth) {
        ++visited[depth];
        I y=z.pix*yi-z.oy,x=z.pix*xi-z.ox,dy=y-z.cy,dx=x-z.cx;
        I u=z.C*dx+z.H*dy,v=z.C*dy-z.H*dx;
        I psi=root(square(z.q)*square(u)+square(v)+z.eps);
        // None of the tested dyadic positions coincides with the lens centre.
        assert(psi.l>0);
        I du=z.fac*angle(z.f*u/psi,false),dv=z.fac*angle(z.f*v/psi,true);
        I ax=z.C*du-z.H*dv,ay=z.H*du+z.C*dv;
        I sx=14.5+z.node*(x-z.g2*dy-z.b0*ax-z.g0*dx);
        I sy=14.5+z.node*(y-z.g2*dx-z.b0*ay+z.g0*dy);
        I unit=z.node/1000000;
        Axis X(sx,0,0,-unit*ax,-unit*dx,0,0,0,z.max_b,z.max_g);
        Axis Y(sy,0,0,-unit*ay,unit*dy,0,0,0,z.max_b,z.max_g);
        if(depth && X.first<=X.last && Y.first<=Y.last) {
            Product P(X,Y);
            double area=4*d*d;
            for(int k:active) {
                int i=k/30,j=k%30;
                if(i<Y.first || i>Y.last || j<X.first || j>X.last) continue;
                Tent tx=X.tent(j),ty=Y.tent(i);
                if(tx.peak>0 && ty.peak>0)
                    (*image)[depth-1].accumulate(P.term(tx,ty),I(amp[k])/W*area);
            }
        }
        if(depth==7) return;
        // Bound all descendants by the mean-value theorem. Each row of the
        // deflection derivative has norm at most c/psi in its rotated frame.
        I radius=rt2*z.pix*d;
        double p=(psi-radius).l;
        if(p>0) {
            double r=(radius*z.node*(1+shear+bmax*rt2*z.c/p)).h;
            I xx=X.a.grow(add(X.radius,r)),yy=Y.a.grow(add(Y.radius,r));
            bool any=false;
            for(int k:active) {
                if((xx-(k%30)).low()<1 && (yy-(k/30)).low()<1) { any=true; break; }
            }
            if(!any) {
                ++omitted[depth];
                return;
            }
        }
        double h=d/2;
        visit(yi-h,xi-h,h,depth+1); visit(yi-h,xi+h,h,depth+1);
        visit(yi+h,xi-h,h,depth+1); visit(yi+h,xi+h,h,depth+1);
    }
};
}

extern "C" void sample_grids(const double *params,const L *amp,const double *kernel,const L *indices,
                            double *out,L *counts) {
    assert(std::fegetround()==FE_TONEAREST);
    Lens lens(params);
    Grids grids(lens,amp);
    std::vector<std::array<Proof,7>> image(NP);
    for(int k=0;k<NP;k++) {
        grids.image=&image[k];
        grids.visit(k/SIDE-85,k%SIDE-85,.5,0);
    }
    for(int k=0;k<8;k++) {
        counts[k]=grids.visited[k]; counts[k+8]=grids.omitted[k];
    }
    for(int j=0;j<NROWS;j++) {
        Proof sum[7];
        for(int p=0;p<71;p++) for(int q=0;q<71;q++) {
            int k=indices[j]+(35-p)*SIDE+(35-q);
            assert(k>=0 && k<NP);
            for(int a=0;a<7;a++) {
                const Proof &t=image[k][a];
                if(t.c.h!=0) sum[a].accumulate(t,load(kernel+2*(71*p+q)));
            }
        }
        for(int a=0;a<7;a++) sum[a].store(out+11*(j+NROWS*a));
    }
}
