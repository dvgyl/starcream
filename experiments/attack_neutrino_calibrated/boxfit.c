/* Solve batches of small, positive definite box-constrained least squares problems. */
#include <float.h>
#include <math.h>
#include <stdint.h>

#define MAX_N 12

/* The Python caller supplies the inverse Gram matrix on each free face. */
int solve_boxes(int count, int n, const double *g, const double *inv,
                const double *h_all, const double *lo, const double *hi,
                double *solution, double *value) {
    if (n < 1 || n > MAX_N) return -1;
    const int full = (1 << n)-1;
    for (int row=0; row<count; row++) {
        const double *h = h_all + row*n;
        double *x = solution + row*n;
        int face[MAX_N];
        for (int i=0; i<n; i++) {
            double z=0;
            for (int j=0; j<n; j++) z += inv[(full*n+i)*n+j]*h[j];
            x[i]=fmin(hi[i], fmax(lo[i],z));
            face[i]=(z<lo[i]) ? -1 : ((z>hi[i]) ? 1 : 0);
        }
        int iter=0;
        for (; iter<140; iter++) {
            int mask=0;
            double rhs[MAX_N]={0}, dz[MAX_N]={0};
            for (int i=0; i<n; i++) if (!face[i]) {
                mask |= 1<<i;
                rhs[i]=h[i];
                for (int j=0; j<n; j++) if (face[j]) rhs[i] -= g[i*n+j]*x[j];
            }
            double alpha=1.;
            int block=-1, side=0;
            for (int i=0; i<n; i++) if (!face[i]) {
                double z=0;
                for (int j=0; j<n; j++) if (!face[j]) z += inv[(mask*n+i)*n+j]*rhs[j];
                dz[i]=z-x[i];
                if (z<lo[i]-2e-10 || z>hi[i]+2e-10) {
                    int s=z<lo[i] ? -1 : 1;
                    double a=((s<0 ? lo[i] : hi[i])-x[i])/dz[i];
                    if (a<alpha) {alpha=fmax(0,a);block=i;side=s;}
                }
            }
            for (int i=0; i<n; i++) x[i]=fmin(hi[i],fmax(lo[i],x[i]+alpha*dz[i]));
            if (block>=0) { x[block]=side<0?lo[block]:hi[block]; face[block]=side; continue; }
            double worst=2.e-9;
            int release=-1;
            for (int i=0; i<n; i++) if (face[i]) {
                double grad=-h[i];
                for (int j=0; j<n; j++) grad+=g[i*n+j]*x[j];
                double violation=face[i]*grad;
                if (violation>worst) {worst=violation;release=i;}
            }
            if (release<0) break;
            face[release]=0;
        }
        if (iter==140) return row+1;
        double v=0;
        for (int i=0; i<n; i++) {
            double gx=0;
            for (int j=0; j<n; j++) gx+=g[i*n+j]*x[j];
            v+=x[i]*(gx-2*h[i]);
        }
        value[row]=v;
    }
    return 0;
}

