/* Many flights at once, for learning.
   env_mex('reset',plants,controllers,seeds)   columns = flights; all start hovering at 10 m
   [o,log] = env_mex('step',gains,n)           gains: 5 x flights (factors), n: milliseconds. o: 30 x flights, see below; log (only when asked): 16 x n x flights
   o: 1-3 position - reference (estimated), 4-6 speed, 7-10 motor strengths found, 11 tilt, 12-14 turning rate, 15 saturated, 16 mean squared distance to the reference (true), 17 alive, 18 time, 19-21 true position, 22 largest tilt in this step, 23-25 reference, 26 motor given up (0 none), 27-30 uncertainty of the strengths */
#include "mex.h"
#include <string.h>
#include <math.h>
#include "plant.h"
#define MAXN 512
typedef struct { plant x; plant_par p; fc_in in; fc_out out; char fc[6144]; int alive; } flight;
static flight *F; static int N;
static void leave(void) { free(F); F = NULL; }
void mexFunction(int nl, mxArray *pl[], int nr, const mxArray *pr[]) {
  char c[8]; int i, j, k; mxGetString(pr[0], c, 8);
  if (!F) { F = calloc(MAXN, sizeof(flight)); mexAtExit(leave); if (fc_bytes() > 6144) mexErrMsgTxt("controller memory too large"); }
  if (!strcmp(c, "reset")) { N = (int)mxGetN(pr[1]); if (N > MAXN || mxGetM(pr[1])*8 != sizeof(plant_par) || mxGetM(pr[2])*4 != sizeof(fc_par)) mexErrMsgTxt("wrong number of parameters");
    for (j = 0; j < N; j++) { flight *f = F+j; float p[3] = { 0, 0, 10 }, q[4]; memcpy(&f->p, mxGetPr(pr[1])+j*mxGetM(pr[1]), sizeof f->p); plant_start(&f->x, &f->p, (unsigned)mxGetPr(pr[3])[j], 10); fc_init((fc_par *)((float *)mxGetData(pr[2])+j*mxGetM(pr[2]))); for (i = 0; i < 4; i++) q[i] = (float)f->x.q[i]; fc_hot(p, q); fc_get(f->fc); memset(&f->in, 0, sizeof f->in); memset(&f->out, 0, sizeof f->out); f->alive = 1; } return; }
  { int n = (int)mxGetScalar(pr[2]); double *o, *L = NULL; const double *g = mxGetPr(pr[1]); mwSize d[3] = { 16, n, N }; pl[0] = mxCreateDoubleMatrix(30, N, mxREAL); o = mxGetPr(pl[0]); if (nl > 1) { pl[1] = mxCreateNumericArray(3, d, mxDOUBLE_CLASS, mxREAL); L = mxGetPr(pl[1]); }
    for (j = 0; j < N; j++, o += 30) { flight *f = F+j; float s[5]; double e = 0, top = 0, z; for (i = 0; i < 5; i++) s[i] = (float)g[j*5+i]; fc_put(f->fc); fc_scale(s);
      for (k = 0; k < n && f->alive; k++) { plant_sense(&f->x, &f->p, &f->in); f->in.command = 0; fc_step(&f->in, &f->out); plant_step(&f->x, &f->p, f->out.motor); for (i = 0; i < 3; i++) { z = f->x.p[i]-f->out.want_pos[i]; e += z*z; } z = 1-2*(f->x.q[1]*f->x.q[1]+f->x.q[2]*f->x.q[2]); z = acos(z > 1 ? 1 : z < -1 ? -1 : z); if (z > top) top = z; if (f->x.p[2] < 0.05 || fabs(f->x.p[0]) > 200 || fabs(f->x.p[1]) > 200 || !(f->x.p[2] < 200)) f->alive = 0;
        if (L) { double *l = L+16*(k+(size_t)n*j); for (i = 0; i < 3; i++) { l[i] = f->x.p[i]; l[3+i] = f->out.want_pos[i]; } for (i = 0; i < 4; i++) { l[6+i] = f->out.eff[i]; l[10+i] = f->out.motor[i]; } l[14] = z; l[15] = f->x.w[2]; } }
      for (i = 0; i < 3; i++) { o[i] = f->out.pos[i]-f->out.want_pos[i]; o[3+i] = f->out.vel[i]; o[11+i] = f->out.rate[i]; o[18+i] = f->x.p[i]; o[22+i] = f->out.want_pos[i]; } for (i = 0; i < 4; i++) { o[6+i] = f->out.eff[i]; o[26+i] = f->out.eff_s[i]; }
      z = 1-2*(f->out.q[1]*f->out.q[1]+f->out.q[2]*f->out.q[2]); o[10] = acos(z > 1 ? 1 : z < -1 ? -1 : z); o[14] = f->out.saturated; o[15] = k ? e/k : 0; o[16] = f->alive; o[17] = f->x.t; o[21] = top; o[25] = f->out.gone; fc_get(f->fc); } }
}
