/* Return w, dw/da, and the integral of 3(1+w) over log(1/a). */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>

static int starcream_history(double a, double *w, double *dwda, double *integral) {
  static double table[18000][6];
  static int count = 0;
  const char *path = getenv("STARCREAM_CLASS_HISTORY");
  if (path == NULL) return 0;
  if (count == 0) {
    FILE *f = fopen(path, "r");
    if (f == NULL) exit(91);
    while (count < 18000) {
      double *p = table[count];
      int n = fscanf(f, "%lf %lf %lf %lf %lf %lf", p, p+1, p+2, p+3, p+4, p+5);
      if (n == EOF) break;
      if (n != 6 || (count && p[0] <= table[count-1][0])) exit(92);
      count++;
    }
    if (count < 2 || count == 18000) exit(93);
    fclose(f);
  }
  const double u = a > 0 ? -log(a) : 700.;
  int lo = 0, hi = count;
  while (hi-lo > 1) {
    int mid = (lo+hi)/2;
    if (table[mid][0] <= u) lo = mid;
    else hi = mid;
  }
  const double *p = table[lo];
  double t = u-p[0];
  *w = ((p[4]*t+p[3])*t+p[2])*t+p[1]-1.;
  *dwda = a > 0 ? -(p[2]+t*(2*p[3]+3*t*p[4]))/a : 0.;
  *integral = 3*(p[5]+t*(p[1]+t*(p[2]/2+t*(p[3]/3+t*p[4]/4))));
  return 1;
}

