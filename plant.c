#include "plant.h"
#include <math.h>
#include <string.h>
#define FOR(i, n) for (int i = 0; i < (n); i++)
#define G 9.80665
static double uni(plant *x) { x->rng ^= x->rng<<13; x->rng ^= x->rng>>7; x->rng ^= x->rng<<17; return ((x->rng>>11)+0.5)/9007199254740992.0; }
static double gauss(plant *x) { if (x->have) { x->have = 0; return x->spare; } double r = sqrt(-2*log(uni(x))), a = 6.283185307179586*uni(x); x->spare = r*sin(a); x->have = 1; return r*cos(a); }
static void mat(const double *q, double R[3][3]) { double w = q[0], x = q[1], y = q[2], z = q[3]; R[0][0] = 1-2*(y*y+z*z); R[0][1] = 2*(x*y-w*z); R[0][2] = 2*(x*z+w*y); R[1][0] = 2*(x*y+w*z); R[1][1] = 1-2*(x*x+z*z); R[1][2] = 2*(y*z-w*x); R[2][0] = 2*(x*z-w*y); R[2][1] = 2*(y*z+w*x); R[2][2] = 1-2*(x*x+y*y); }
void plant_init(plant *x, const plant_par *p, unsigned seed) {
  memset(x, 0, sizeof *x); x->rng = 88172645463325252ULL^((unsigned long long)seed*2654435761ULL<<8); FOR(i, 20) uni(x);
  double yaw = 6.2831853*uni(x); x->q[0] = cos(yaw/2); x->q[3] = sin(yaw/2); x->volt = p->vfull; x->a[2] = G;
  FOR(i, 3) { x->bg[i] = p->gyro_bias*gauss(x); x->ba[i] = p->acc_bias*gauss(x); } FOR(i, 4) x->ph[i] = 6.28*uni(x);
}
void plant_start(plant *x, const plant_par *p, unsigned seed, double height) { plant_init(x, p, seed); x->p[2] = height; FOR(i, 4) { x->om[i] = sqrt(p->m*G/4/p->kT); x->T[i] = p->m*G/4; } }
void plant_step(plant *x, const plant_par *p, const float *motor) {
  const double h = 0.00025, sx[4] = { 1, 1, -1, -1 }, sy[4] = { 1, -1, -1, 1 }, sz[4] = { -1, 1, -1, 1 }; double cmd[4]; int d = (int)p->delay, now = x->k%40;
  FOR(i, 4) x->line[now][i] = motor[i]; FOR(i, 4) cmd[i] = x->k >= d ? x->line[(x->k-d)%40][i] : 0; x->k++;
  double s = sqrt(2*0.001/p->gust_time)*p->gust; FOR(i, 3) x->g[i] += -x->g[i]*0.001/p->gust_time+s*gauss(x)*(i == 2 ? 0.5 : 1);
  FOR(sub, 4) {
    double R[3][3], F[3], M[3] = {0}, lift = 0, u[3], vb[3], n, f, vr = x->volt/p->vfull; x->t += h; mat(x->q, R);
    FOR(i, 4) { double c = cmd[i], T = p->tmax*vr*vr*(p->curve*c*c+(1-p->curve)*c)*(x->t > p->fail_at ? p->health[i] : 1), om = sqrt(T/p->kT), dom = (om-x->om[i])/p->tau; x->om[i] += h*dom; x->T[i] = p->kT*x->om[i]*x->om[i]; x->ph[i] += h*x->om[i]; lift += x->T[i]; M[0] += sy[i]*p->ly*x->T[i]; M[1] -= sx[i]*p->lx*x->T[i]; M[2] += sz[i]*(p->kq*x->T[i]+p->Jr*dom); }
    M[2] -= p->spin_drag*fabs(x->w[2])*x->w[2];
    FOR(i, 3) u[i] = x->v[i]-p->wind[i]-x->g[i]; n = sqrt(u[0]*u[0]+u[1]*u[1]+u[2]*u[2]); FOR(i, 3) vb[i] = R[0][i]*u[0]+R[1][i]*u[1]+R[2][i]*u[2];
    { double fb[3]; FOR(i, 3) fb[i] = -0.6125*p->cd[i]*n*vb[i]-(i < 2 ? p->rotor_drag*lift*vb[i] : 0); fb[2] += lift; FOR(i, 3) F[i] = R[i][0]*fb[0]+R[i][1]*fb[1]+R[i][2]*fb[2]; }
    f = x->p[2] < 0 ? -4000*x->p[2]*p->m-60*p->m*x->v[2] : 0; if (f < 0) f = 0; F[2] += f; if (f > 0) { F[0] -= 8*p->m*x->v[0]; F[1] -= 8*p->m*x->v[1]; FOR(i, 2) M[i] += p->J[i]*(-900*(i ? (R[0][2]*R[0][1]*0-R[2][0]) : R[2][1])-50*x->w[i]); M[2] -= 20*p->J[2]*x->w[2]; }   /* legs: springs and friction */
    FOR(i, 3) x->a[i] = F[i]/p->m; FOR(i, 3) { x->v[i] += h*(x->a[i]-(i == 2)*G); x->p[i] += h*x->v[i]; }
    { double *w = x->w, *J = (double *)p->J, H = 0, e[3], *q = x->q, r[4]; FOR(i, 4) H += -sz[i]*p->Jr*x->om[i]; e[0] = (M[0]-(J[2]-J[1])*w[1]*w[2]-w[1]*H)/J[0]; e[1] = (M[1]-(J[0]-J[2])*w[2]*w[0]+w[0]*H)/J[1]; e[2] = (M[2]-(J[1]-J[0])*w[0]*w[1])/J[2]; FOR(i, 3) w[i] += h*e[i];
      r[0] = q[0]-h/2*(q[1]*w[0]+q[2]*w[1]+q[3]*w[2]); r[1] = q[1]+h/2*(q[0]*w[0]+q[2]*w[2]-q[3]*w[1]); r[2] = q[2]+h/2*(q[0]*w[1]-q[1]*w[2]+q[3]*w[0]); r[3] = q[3]+h/2*(q[0]*w[2]+q[1]*w[1]-q[2]*w[0]); n = 1/sqrt(r[0]*r[0]+r[1]*r[1]+r[2]*r[2]+r[3]*r[3]); FOR(i, 4) q[i] = r[i]*n; }
    if (!sub) { double L = 0; FOR(i, 4) L += x->T[i]; x->amp = 0.5+p->amp_per_n*L; x->charge += x->amp*0.001; { double soc = 1-x->charge/p->cap; x->volt = p->vfull*(0.86+0.14*(soc > 0 ? soc : 0)-(soc < 0.1 ? 2*(0.1-soc) : 0))-p->resist*x->amp; } }
  }
}
void plant_sense(plant *x, const plant_par *p, fc_in *in) {
  double R[3][3], f[3] = {0}, k = sqrt(1000.0), v[3] = {0}; mat(x->q, R); double hov = p->m*G/4;
  FOR(i, 3) FOR(j, 3) f[i] += R[j][i]*x->a[j];
  FOR(i, 4) { double a = p->vib/2*x->T[i]/hov; v[0] += a*cos(x->ph[i]); v[1] += a*sin(x->ph[i]); v[2] += 0.7*a*sin(2*x->ph[i]+1); }        /* unbalanced propellers shake the frame */
  FOR(i, 3) { x->bg[i] += p->gyro_w*sqrt(0.001)*gauss(x); in->gyro[i] = (float)(x->w[i]+x->bg[i]+p->gyro_n*k*gauss(x)+0.012*v[i]); in->acc[i] = (float)(f[i]+x->ba[i]+p->acc_n*k*gauss(x)+v[i]); }
  x->bb += p->baro_w*sqrt(0.001)*gauss(x); in->gps_new = x->k%100 == 50 && x->t < p->gps_lost; in->baro_new = x->k%20 == 7; in->mag_new = x->k%20 == 13; in->volt = (float)x->volt;
  if (in->gps_new) FOR(i, 3) { double c = exp(-0.1/20); x->gl[i] = c*x->gl[i]+sqrt(1-c*c)*gauss(x); in->gps_pos[i] = (float)(x->p[i]+p->gps_p*(i == 2 ? 1.5 : 1)*(0.9*x->gl[i]+0.3*gauss(x))); in->gps_vel[i] = (float)(x->v[i]+p->gps_v*(i == 2 ? 1.5 : 1)*gauss(x)); }      /* most of the position error drifts slowly */
  if (in->baro_new) in->baro = (float)(x->p[2]+x->bb+p->baro_s*gauss(x));
  if (in->mag_new) { double b[3] = { sin(p->mag_dec)*cos(p->mag_dip), cos(p->mag_dec)*cos(p->mag_dip), -sin(p->mag_dip) }; FOR(i, 3) in->mag[i] = (float)(R[0][i]*b[0]+R[1][i]*b[1]+R[2][i]*b[2]+p->mag_s*gauss(x)); }
}
