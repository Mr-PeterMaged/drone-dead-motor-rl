#include "fc.h"
#include <math.h>
#include <string.h>
#define DT 0.001f
#define EKF 4                          /* the estimator runs every 4th step */
#define G 9.80665f
#define N 15                           /* errors: position 0-2, speed 3-5, attitude 6-8, gyro bias 9-11, accelerometer bias 12-14 */
#define FOR(i, n) for (int i = 0; i < (n); i++)

typedef struct { float b0, b1, b2, a1, a2, z1, z2; } lowpass;

static fc_par P;
static struct {
  float p[3], v[3], q[4], bg[3], ba[3], C[N][N];          /* estimate and its covariance */
  float sg[3], sa[3], sm[3]; int count, n;                /* sums */
  float last_gps, t;
  lowpass fg[3], fd[3]; float gf[3], old[3], ir[3], iv[3]; /* rate loop, integrals */
  float ref[3], refv[3], home[3], yaw, qd[4], thrust, rate_d[3], lift, acc_ref[3];
  int mode, wp, sat, rejected, low, command, route;
  float eff[4], E[4][4], dead[4], spin_t; int gone; float Tc[4], lag[4], oldg[3], k[5]; lowpass fe[4], ft[4]; int kk; float still;
} S;

static float clampf(float x, float a, float b) { return x < a ? a : x > b ? b : x; }
static float norm3(const float *a) { return sqrtf(a[0]*a[0]+a[1]*a[1]+a[2]*a[2]); }
static void cross(const float *a, const float *b, float *c) { c[0] = a[1]*b[2]-a[2]*b[1]; c[1] = a[2]*b[0]-a[0]*b[2]; c[2] = a[0]*b[1]-a[1]*b[0]; }
static void qmul(const float *a, const float *b, float *c) {
  c[0] = a[0]*b[0]-a[1]*b[1]-a[2]*b[2]-a[3]*b[3]; c[1] = a[0]*b[1]+a[1]*b[0]+a[2]*b[3]-a[3]*b[2];
  c[2] = a[0]*b[2]-a[1]*b[3]+a[2]*b[0]+a[3]*b[1]; c[3] = a[0]*b[3]+a[1]*b[2]-a[2]*b[1]+a[3]*b[0];
}
static void qnorm(float *q) { float n = 1/sqrtf(q[0]*q[0]+q[1]*q[1]+q[2]*q[2]+q[3]*q[3]); FOR(i, 4) q[i] *= n; }
static void qturn(float *q, const float *a) { float d[4] = { 1, a[0]/2, a[1]/2, a[2]/2 }, r[4]; qmul(q, d, r); memcpy(q, r, sizeof r); qnorm(q); }
static void qmat(const float *q, float R[3][3]) {          /* body to world */
  float w = q[0], x = q[1], y = q[2], z = q[3];
  R[0][0] = 1-2*(y*y+z*z); R[0][1] = 2*(x*y-w*z); R[0][2] = 2*(x*z+w*y);
  R[1][0] = 2*(x*y+w*z); R[1][1] = 1-2*(x*x+z*z); R[1][2] = 2*(y*z-w*x);
  R[2][0] = 2*(x*z-w*y); R[2][1] = 2*(y*z+w*x); R[2][2] = 1-2*(x*x+y*y);
}
static void lp_init(lowpass *f, float hz) {                /* second order Butterworth */
  float k = tanf(3.14159265f*hz*DT), d = 1+1.41421356f*k+k*k;
  f->b0 = k*k/d; f->b1 = 2*f->b0; f->b2 = f->b0; f->a1 = 2*(k*k-1)/d; f->a2 = (1-1.41421356f*k+k*k)/d; f->z1 = f->z2 = 0;
}
static float lp_run(lowpass *f, float x) { float y = f->b0*x+f->z1; f->z1 = f->b1*x-f->a1*y+f->z2; f->z2 = f->b2*x-f->a2*y; return y; }

/* ---------------------------------------------------------------- estimator: error-state Kalman filter */
static void predict(const float *gyro, const float *acc, float dt) {
  float w[3], a[3], R[3][3], A[3], F[N][N] = {{0}}, T[N][N], t[3];
  FOR(i, 3) { w[i] = gyro[i]-S.bg[i]; a[i] = acc[i]-S.ba[i]; }
  qmat(S.q, R);
  FOR(i, 3) A[i] = R[i][0]*a[0]+R[i][1]*a[1]+R[i][2]*a[2];
  A[2] -= G;
  FOR(i, 3) { S.p[i] += S.v[i]*dt+0.5f*A[i]*dt*dt; S.v[i] += A[i]*dt; t[i] = w[i]*dt; }
  qturn(S.q, t);
  FOR(i, N) F[i][i] = 1;
  FOR(i, 3) {
    F[i][3+i] = dt; F[6+i][9+i] = -dt;
    F[3+i][6] = -(R[i][1]*a[2]-R[i][2]*a[1])*dt; F[3+i][7] = -(R[i][2]*a[0]-R[i][0]*a[2])*dt; F[3+i][8] = -(R[i][0]*a[1]-R[i][1]*a[0])*dt;
    FOR(j, 3) F[3+i][12+j] = -R[i][j]*dt;
  }
  F[6][7] = w[2]*dt; F[6][8] = -w[1]*dt; F[7][6] = -w[2]*dt; F[7][8] = w[0]*dt; F[8][6] = w[1]*dt; F[8][7] = -w[0]*dt;
  memset(T, 0, sizeof T);
  FOR(i, N) FOR(k, N) if (F[i][k] != 0) FOR(j, N) T[i][j] += F[i][k]*S.C[k][j];
  memset(S.C, 0, sizeof S.C);
  FOR(j, N) FOR(k, N) if (F[j][k] != 0) FOR(i, N) S.C[i][j] += T[i][k]*F[j][k];
  FOR(i, 3) { S.C[3+i][3+i] += P.acc_n*P.acc_n*dt; S.C[6+i][6+i] += P.gyro_n*P.gyro_n*dt; S.C[9+i][9+i] += P.gyro_w*P.gyro_w*dt; S.C[12+i][12+i] += P.acc_w*P.acc_w*dt; }
}
static void correct(const float *H, float r, float var, float gate) {   /* one number at a time, so no matrix has to be inverted */
  float PH[N], s = var, K[N];
  FOR(i, N) { PH[i] = 0; FOR(j, N) PH[i] += S.C[i][j]*H[j]; }
  FOR(i, N) s += H[i]*PH[i];
  if (r*r > gate*gate*s) { S.rejected++; return; }
  FOR(i, N) K[i] = PH[i]/s;
  FOR(i, N) FOR(j, N) S.C[i][j] -= K[i]*PH[j];
  FOR(i, N) for (int j = 0; j < i; j++) S.C[i][j] = S.C[j][i] = 0.5f*(S.C[i][j]+S.C[j][i]);
  FOR(i, 3) { S.p[i] += K[i]*r; S.v[i] += K[3+i]*r; S.bg[i] += K[9+i]*r; S.ba[i] += K[12+i]*r; }
  float d[3] = { K[6]*r, K[7]*r, K[8]*r }; qturn(S.q, d);
}
static float heading_error(const float *mag) {             /* measured minus estimated heading */
  float R[3][3], x, y, e; qmat(S.q, R);
  x = R[0][0]*mag[0]+R[0][1]*mag[1]+R[0][2]*mag[2]; y = R[1][0]*mag[0]+R[1][1]*mag[1]+R[1][2]*mag[2];
  e = (1.57079633f-P.mag_dec)-atan2f(y, x);                /* the field points north, turned by the declination */
  while (e > 3.14159265f) e -= 6.2831853f; while (e < -3.14159265f) e += 6.2831853f; return e;
}
static void align(void) {                                  /* level and heading from the averages while standing still */
  float a[3], m[3], r, p, c[4], d[4]; FOR(i, 3) { a[i] = S.sa[i]/S.n; m[i] = S.sm[i]; S.bg[i] = S.sg[i]/S.n; }
  r = atan2f(a[1], a[2]); p = atan2f(-a[0], sqrtf(a[1]*a[1]+a[2]*a[2]));
  c[0] = cosf(p/2); c[1] = 0; c[2] = sinf(p/2); c[3] = 0; d[0] = cosf(r/2); d[1] = sinf(r/2); d[2] = d[3] = 0; qmul(c, d, S.q);
  r = heading_error(m); c[0] = cosf(r/2); c[1] = c[2] = 0; c[3] = sinf(r/2); qmul(c, S.q, d); memcpy(S.q, d, sizeof d);
  memset(S.C, 0, sizeof S.C);
  FOR(i, 3) { S.C[i][i] = 4; S.C[3+i][3+i] = 0.1f; S.C[6+i][6+i] = i < 2 ? 1e-3f : 1e-2f; S.C[9+i][9+i] = 1e-6f; S.C[12+i][12+i] = 4e-3f; }
}
static void estimate(const fc_in *in) {
  float H[N];
  FOR(i, 3) { S.sg[i] += in->gyro[i]; S.sa[i] += in->acc[i]; }
  if (++S.count == EKF) { float g[3], a[3]; FOR(i, 3) { g[i] = S.sg[i]/EKF; a[i] = S.sa[i]/EKF; S.sg[i] = S.sa[i] = 0; } S.count = 0; predict(g, a, EKF*DT); }
  if (in->gps_new) {
    S.last_gps = S.t;
    FOR(i, 3) { memset(H, 0, sizeof H); H[i] = 1; correct(H, in->gps_pos[i]-S.p[i], P.gps_p*P.gps_p*(i == 2 ? 4 : 1), 6); memset(H, 0, sizeof H); H[3+i] = 1; correct(H, in->gps_vel[i]-S.v[i], P.gps_v*P.gps_v*(i == 2 ? 2.2f : 1), 6); }
  }
  if (in->baro_new) { memset(H, 0, sizeof H); H[2] = 1; correct(H, in->baro-S.p[2], P.baro_s*P.baro_s, 8); }
  if (in->mag_new) { float R[3][3]; qmat(S.q, R); memset(H, 0, sizeof H); FOR(j, 3) H[6+j] = R[2][j]; correct(H, heading_error(in->mag), P.mag_s*P.mag_s, 8); }
}

/* ---------------------------------------------------------------- route and modes */
static void follow(const float *goal, float speed, float climb, float dt) {  /* move the reference point towards the goal with limited speed and acceleration */
  float d[3], h, want[3], a[3], n, late = hypotf(S.ref[0]-S.p[0], S.ref[1]-S.p[1]); FOR(i, 3) d[i] = goal[i]-S.ref[i];
  speed *= clampf((4-late)/2.5f, 0, 1);                    /* strong head wind: the reference waits for the aircraft */
  h = sqrtf(d[0]*d[0]+d[1]*d[1]); float v = fminf(speed, fminf(1.5f*h, sqrtf(P.max_acc*h)));   /* near the goal the speed falls in proportion, otherwise the reference would shake */
  want[0] = h > 1e-3f ? v*d[0]/h : 0; want[1] = h > 1e-3f ? v*d[1]/h : 0; want[2] = clampf(copysignf(fminf(1.5f*fabsf(d[2]), sqrtf(3*fabsf(d[2]))), d[2]), -climb, climb);
  FOR(i, 3) a[i] = (want[i]-S.refv[i])/0.15f; n = sqrtf(a[0]*a[0]+a[1]*a[1]); if (n > P.max_acc) { a[0] *= P.max_acc/n; a[1] *= P.max_acc/n; } a[2] = clampf(a[2], -3, 3);
  FOR(i, 3) { S.acc_ref[i] += (a[i]-S.acc_ref[i])*clampf(dt/0.08f, 0, 1); S.refv[i] += S.acc_ref[i]*dt; S.ref[i] += S.refv[i]*dt; }
}
static void start_at(void) { memcpy(S.ref, S.p, sizeof S.ref); memcpy(S.refv, S.v, sizeof S.refv); memset(S.acc_ref, 0, sizeof S.acc_ref); }
static void modes(const fc_in *in, float dt) {
  int command = S.command; S.command = 0;
  float up[3] = { S.home[0], S.home[1], 0 }, d; int nwp = (int)P.nwp; const float *w = P.wp[S.wp < nwp ? S.wp : nwp > 0 ? nwp-1 : 0];
  if (S.mode > FC_ALIGN && S.mode < FC_DONE) {
    if (command == FC_CMD_LAND && S.mode != FC_BLIND_LAND) { S.mode = FC_LAND; start_at(); memcpy(S.home, S.p, sizeof S.home); }
    if (command == FC_CMD_RETURN && S.mode != FC_BLIND_LAND && S.mode != FC_LAND) { S.mode = FC_RETURN; }
    S.low = in->volt < P.vlow ? S.low+1 : 0; if (S.low > 500 && S.mode < FC_LAND) S.mode = FC_RETURN;      /* battery low for 2 s */
    if (S.t-S.last_gps > 2 && S.mode != FC_BLIND_LAND) { S.mode = FC_BLIND_LAND; S.ref[2] = S.p[2]; S.refv[2] = S.v[2]; }   /* no position any more: stay level, go down slowly */
  }
  switch (S.mode) {
    case FC_TAKEOFF: up[2] = P.wp[0][2]; follow(up, 1, P.max_climb, dt); if (fabsf(S.p[2]-up[2]) < 0.5f) S.mode = nwp > 1 ? FC_MISSION : FC_HOLD; break;
    case FC_MISSION: follow(w, w[3], P.max_climb, dt); d = sqrtf((w[0]-S.ref[0])*(w[0]-S.ref[0])+(w[1]-S.ref[1])*(w[1]-S.ref[1])+(w[2]-S.ref[2])*(w[2]-S.ref[2])); if (d < 0.3f && ++S.wp >= nwp) S.mode = FC_RETURN; break;
    case FC_HOLD: follow(w, 2, P.max_climb, dt); break;
    case FC_RETURN: up[2] = fmaxf(S.ref[2], 5); follow(up, 0.7f*P.max_speed, P.max_climb, dt); if (hypotf(S.ref[0]-up[0], S.ref[1]-up[1]) < 0.3f) S.mode = FC_LAND; break;
    case FC_LAND: case FC_BLIND_LAND: up[2] = S.ref[2]-3; follow(up, 1, S.p[2] > 3 ? 1.5f : 0.5f, dt); if (S.ref[2] < S.p[2]-0.4f) S.ref[2] = S.p[2]-0.4f; S.still = fabsf(S.v[2]) < 0.2f && S.thrust < (S.still > 0.1f ? 1.0f : 0.85f)*P.mass*G ? S.still+dt : fmaxf(0, S.still-dt); if (S.still > 0.4f) S.mode = FC_DONE; break;
    default: break;
  }
}

/* ---------------------------------------------------------------- control */
static void outer(const fc_in *in, float dt) {             /* position -> speed -> wanted thrust vector -> wanted attitude */
  float vd[3], a[3], n, R[3][3], b1[3], b2[3], b3[3], c[3]; int blind = S.mode == FC_BLIND_LAND;
  FOR(i, 3) { float e = S.ref[i]-S.p[i]; vd[i] = S.refv[i]+clampf(S.k[3]*P.pos_p[i == 2]*e, -2, 2); }
  n = hypotf(vd[0], vd[1]); if (n > P.max_speed) { vd[0] *= P.max_speed/n; vd[1] *= P.max_speed/n; }
  FOR(i, 3) { float e = vd[i]-S.v[i]; a[i] = S.k[2]*P.vel_p[i == 2]*e+S.iv[i]+S.acc_ref[i]; if (!S.sat) S.iv[i] = clampf(S.iv[i]+S.k[4]*P.vel_i[i == 2]*e*dt, -5, 5); }
  if (S.still > 0.1f) blind = 1;                            /* on the ground: stop leaning against the wind */
  if (blind) a[0] = a[1] = S.iv[0] = S.iv[1] = 0;
  a[2] = clampf(a[2]+G, 2, 1.8f*G); n = hypotf(a[0], a[1]); { float m = a[2]*tanf(P.max_tilt); if (n > m) { a[0] *= m/n; a[1] *= m/n; } }
  n = norm3(a); FOR(i, 3) b3[i] = a[i]/n;
  c[0] = -sinf(S.yaw); c[1] = cosf(S.yaw); c[2] = 0; cross(c, b3, b1); n = norm3(b1); FOR(i, 3) b1[i] /= n; cross(b3, b1, b2);
  { float t = b1[0]+b2[1]+b3[2], *q = S.qd, s;             /* matrix to quaternion; tilt stays far below 180 degrees */
    if (t > 0) { s = 2*sqrtf(1+t); q[0] = s/4; q[1] = (b2[2]-b3[1])/s; q[2] = (b3[0]-b1[2])/s; q[3] = (b1[1]-b2[0])/s; }
    else if (b3[2] > b1[0] && b3[2] > b2[1]) { s = 2*sqrtf(1-b1[0]-b2[1]+b3[2]); q[0] = (b1[1]-b2[0])/s; q[1] = (b3[0]+b1[2])/s; q[2] = (b3[1]+b2[2])/s; q[3] = s/4; }
    else if (b1[0] > b2[1]) { s = 2*sqrtf(1+b1[0]-b2[1]-b3[2]); q[0] = (b2[2]-b3[1])/s; q[1] = s/4; q[2] = (b2[0]+b1[1])/s; q[3] = (b3[0]+b1[2])/s; }
    else { s = 2*sqrtf(1-b1[0]+b2[1]-b3[2]); q[0] = (b3[0]-b1[2])/s; q[1] = (b2[0]+b1[1])/s; q[2] = s/4; q[3] = (b3[1]+b2[2])/s; } }
  qmat(S.q, R); S.thrust = P.mass*fmaxf(0.1f, a[0]*R[0][2]+a[1]*R[1][2]+a[2]*R[2][2]); (void)in;
}
static void attitude(void) {                               /* attitude error -> wanted turning rates; tilt first, heading slower */
  float c[4] = { S.q[0], -S.q[1], -S.q[2], -S.q[3] }, e[4]; qmul(c, S.qd, e); float s = e[0] < 0 ? -2 : 2;
  FOR(i, 3) S.rate_d[i] = clampf(S.k[1]*P.att_p[i]*s*e[1+i], -P.max_rate, P.max_rate); S.rate_d[2] = clampf(S.rate_d[2], -2, 2);
}
/* ---------------------------------------------------------------- strength of each motor: a Kalman filter on turning acceleration and lift */
static void watch(const fc_in *in) {
  static const float sx[4] = { 1, 1, -1, -1 }, sy[4] = { 1, -1, -1, 1 }; float z[4], T[4], w[3], Jw[3], g[3];
  FOR(i, 3) { w[i] = S.gf[i]; Jw[i] = P.J[i]*w[i]; } cross(w, Jw, g);
  FOR(i, 3) { z[i] = lp_run(&S.fe[i], (in->gyro[i]-S.oldg[i])/DT); S.oldg[i] = in->gyro[i]; z[i] = P.J[i]*z[i]+g[i]; } z[3] = P.mass*lp_run(&S.fe[3], in->acc[2]-S.ba[2]);
  FOR(i, 4) { S.lag[i] += (S.Tc[i]-S.lag[i])*DT/P.tau; T[i] = lp_run(&S.ft[i], S.lag[i]); }               /* wanted thrusts, with the delay of the motors and the same filter */
  if (++S.kk%10 || S.gone) return;
  float old[4], q = P.watch*P.watch*0.01f, r[4] = { 4e-3f*4e-3f, 4e-3f*4e-3f, 3e-3f*3e-3f, 0.35f*0.35f }; FOR(i, 4) { old[i] = S.eff[i]; S.E[i][i] += q; }
  for (int m = 0; m < 4; m++) { if (m == 2) continue; float H[4], PH[4], s = r[m]*25, e = z[m]; FOR(i, 4) H[i] = T[i]*(m == 0 ? sy[i]*P.ly : m == 1 ? -sx[i]*P.lx : 1); FOR(i, 4) { PH[i] = 0; FOR(j, 4) PH[i] += S.E[i][j]*H[j]; } FOR(i, 4) { s += H[i]*PH[i]; e -= H[i]*S.eff[i]; } FOR(i, 4) S.eff[i] += PH[i]/s*e; FOR(i, 4) FOR(j, 4) S.E[i][j] -= PH[i]*PH[j]/s; }
  if (fabsf(w[2]) < 1) { float H[4], PH[4], s = r[2]*25, e = z[2]; FOR(i, 4) H[i] = T[i]*P.kq*(i%2 ? 1 : -1); FOR(i, 4) { PH[i] = 0; FOR(j, 4) PH[i] += S.E[i][j]*H[j]; } FOR(i, 4) { s += H[i]*PH[i]; e -= H[i]*S.eff[i]; } FOR(i, 4) S.eff[i] += PH[i]/s*e; FOR(i, 4) FOR(j, 4) S.E[i][j] -= PH[i]*PH[j]/s; }
  FOR(i, 4) { S.eff[i] = clampf(S.eff[i], 0, fminf(1.05f, old[i]+0.004f)); S.dead[i] = S.eff[i] < P.retire && T[i] > 0.1f*P.tmax && S.E[i][i] < 0.02f ? S.dead[i]+1 : 0;      /* a motor does not recover quickly */
    FOR(j, i) S.E[i][j] = S.E[j][i] = 0.5f*(S.E[i][j]+S.E[j][i]); }
}
static void spin(float top, float *f) {                    /* flight with one motor gone: point the thrust, let the frame turn. Everything is mirrored so that the lost motor is the front left one. */
  static const float sx[4] = { 1, 1, -1, -1 }, sy[4] = { 1, -1, -1, 1 }; static const int across[4] = { 1, 0, 3, 2 };
  int d = S.gone-1, o = (d+2)%4, a = across[d], b = across[o]; float R[3][3], D[3][3], n[3], x[6], r, F, T = S.thrust, u[2] = { 0, 0 }, m, lim;      /* a: same front or back side, b: same left or right side */
  qmat(S.q, R); qmat(S.qd, D); FOR(i, 3) { n[i] = 0; FOR(j, 3) n[i] += R[j][i]*D[j][2]; }
  m = sqrtf(n[0]*n[0]+n[1]*n[1]); { float ang = atan2f(m, n[2]), k = m > 1e-4f ? fminf(ang, 0.7f)/m : 1; n[0] *= k; n[1] *= k; }
  r = S.gf[2]*sx[d]*sy[d]; F = P.helper*P.mass*G*clampf(r/10, 0, 1); m = fmaxf(r, 3);
  { float p0 = P.lx*F/((P.J[0]-P.J[2])*m), q0 = -P.ly*F/((P.J[2]-P.J[1])*m);                                                                       /* steady spin: the helper pushes, the gyroscopic effect answers */
    x[0] = S.k[0]*(S.gf[0]*sy[d]-p0); x[1] = S.k[0]*(S.gf[1]*sx[d]-q0); x[2] = S.k[1]*(n[0]*sx[d]-p0/m); x[3] = S.k[1]*(n[1]*sy[d]-q0/m); x[4] = S.lag[b]-S.lag[a]; x[5] = S.lag[o]-F; }
  int k = 0; while (k < 6 && m > P.spin_r[k+1]) k++; float w = clampf((m-P.spin_r[k])/(P.spin_r[k+1]-P.spin_r[k]), 0, 1); FOR(i, 6) FOR(j, 2) u[j] -= (P.spin_K[k][i][j]*(1-w)+P.spin_K[k+1][i][j]*w)*x[i];
  F = clampf(F+u[1], 0, 0.6f*top); T = clampf(T, (r < 10 ? P.floor_t : 0.35f)*P.mass*G, 2*top); lim = 1.6f*top; u[0] = clampf(u[0], -lim/2, lim/2); m = fabsf(u[0]); if (T-F > 2*top-m) { T = 2*top-m+F; S.sat = 1; } if (T-F < m) T = F+m; f[d] = 0; f[o] = F; f[a] = (T-F-u[0])/2; f[b] = (T-F+u[0])/2;
}
static void share(float T, const float *M, float *f, float top) { /* thrusts for a lift T and torques M when the motors have different strength; the heading torque is given up first, then lift */
  static const float n[4] = { -1, 1, -1, 1 }; float x = M[0]/(4*P.ly), y = M[1]/(4*P.lx), z = clampf(M[2]/(4*P.kq), -0.15f*top, 0.15f*top), b[4], lo, hi; b[0] = x-y; b[1] = -x-y; b[2] = -x+y; b[3] = x+y;
  float best = 1e9f, zb = 0, Tb = T; FOR(k, 41) { float t = T*(1+0.05f*(k%2 ? -(k+1)/2 : k/2)); if (t < 0) continue; lo = -1e9f; hi = 1e9f; FOR(i, 4) { float u = top*clampf(S.eff[i], 0, 1), v = t/4+b[i]; if (n[i] > 0) { lo = fmaxf(lo, 0-v); hi = fminf(hi, u-v); } else { hi = fminf(hi, v); lo = fmaxf(lo, v-u); } }
    float e = lo > hi ? 3*(lo-hi) : 0, zz = lo > hi ? 0.5f*(lo+hi) : clampf(z, lo, hi), c = e+0.3f*fabsf(t-T)/4+0.02f*fabsf(zz-z); if (c < best) { best = c; zb = zz; Tb = t; } }
  FOR(i, 4) f[i] = clampf(Tb/4+b[i]+n[i]*zb, 0, top*fmaxf(0.01f, S.eff[i])); S.sat = best > 0.2f*T/4;
}
static void rates(const fc_in *in, float *motor) {         /* turning rates -> torques -> four thrusts -> motor commands */
  float w[3], M[3], Jw[3], g[3], f[4], top, lo, hi, x, y, z, T = S.thrust; S.sat = 0;
  FOR(i, 3) { S.gf[i] = lp_run(&S.fg[i], in->gyro[i])-S.bg[i]; w[i] = S.gf[i]; Jw[i] = P.J[i]*w[i]; }
  cross(w, Jw, g);
  FOR(i, 3) { float e = S.rate_d[i]-w[i], d = lp_run(&S.fd[i], (w[i]-S.old[i])/DT); S.old[i] = w[i]; M[i] = P.J[i]*(S.k[0]*(P.rate_p[i]*e-P.rate_d[i]*d)+S.ir[i])+g[i]; }
  float volt = clampf(in->volt/P.vfull, 0.6f, 1.05f); top = P.tmax*volt*volt;
  if (P.realloc > 0) { float a = clampf(w[2]*P.tau, -1.2f, 1.2f), c = cosf(a), s = sinf(a), m0 = M[0]; M[0] = c*m0+s*M[1]; M[1] = c*M[1]-s*m0; if (!S.gone) FOR(i, 4) if (S.dead[i] > 5) S.gone = i+1; if (S.gone) { spin(top, f); FOR(i, 3) S.ir[i] = 0; } else share(T, M, f, top); FOR(i, 3) if (!S.gone && !S.sat && (i < 2 || fabsf(w[2]) < 3)) S.ir[i] = clampf(S.ir[i]+S.k[4]*P.rate_i[i]*(S.rate_d[i]-w[i])*DT, -40, 40); FOR(i, 4) { float u = clampf(f[i]/(S.gone ? (S.eff[i] > 0.8f || i+1 == S.gone ? 1 : 0.8f) : fmaxf(0.1f, S.eff[i]))/top, 0, 1), k = P.curve; S.Tc[i] = u*top; motor[i] = clampf((k-1+sqrtf((1-k)*(1-k)+4*k*u))/(2*k), 0.03f, 1); } return; }
  x = M[0]/(4*P.ly); y = M[1]/(4*P.lx); z = M[2]/(4*P.kq);
  z = clampf(z, -0.15f*top, 0.15f*top);                    /* heading gets what is left: it is the weakest and least important */
  f[0] = x-y-z; f[1] = -x-y+z; f[2] = -x+y-z; f[3] = x+y+z;
  lo = hi = f[0]; FOR(i, 4) { lo = fminf(lo, f[i]); hi = fmaxf(hi, f[i]); }
  if (hi-lo > top) { float k = top/(hi-lo); FOR(i, 4) f[i] *= k; lo *= k; hi *= k; S.sat = 1; }
  T /= 4; if (T+hi > top) { T = top-hi; S.sat = 1; } if (T+lo < 0.01f*top) { T = 0.01f*top-lo; S.sat = 1; }   /* keep the torques, give up lift */
  FOR(i, 3) if (!S.sat) S.ir[i] = clampf(S.ir[i]+S.k[4]*P.rate_i[i]*(S.rate_d[i]-w[i])*DT, -40, 40);
  FOR(i, 4) { float u = clampf((T+f[i])/top, 0, 1), k = P.curve; S.Tc[i] = u*top; motor[i] = clampf(k < 0.01f ? u : (k-1+sqrtf((1-k)*(1-k)+4*k*u))/(2*k), 0.03f, 1); }   /* thrust = k u^2 + (1-k) u */
}

void fc_init(const fc_par *p) { P = *p; memset(&S, 0, sizeof S); S.q[0] = 1; S.qd[0] = 1; FOR(i, 5) S.k[i] = 1; FOR(i, 4) { S.eff[i] = 1; S.E[i][i] = 0.01f; lp_init(&S.fe[i], P.seen); lp_init(&S.ft[i], P.seen); } FOR(i, 3) { lp_init(&S.fg[i], P.filter); lp_init(&S.fd[i], P.filter); } }
int fc_bytes(void) { return (int)(sizeof S+sizeof P); }
void fc_step(const fc_in *in, fc_out *out) {
  int k = ++S.route; S.t += DT;
  FOR(i, 4) out->motor[i] = 0;
  if (in->command) S.command = in->command;
  if (in->command == FC_CMD_KILL) S.mode = FC_DONE;
  if (S.mode == FC_IDLE && in->command == FC_CMD_START) { S.mode = FC_ALIGN; S.n = 0; FOR(i, 3) S.sg[i] = S.sa[i] = S.sm[i] = S.p[i] = 0; S.wp = 0; S.count = 0; S.command = 0; }
  if (S.mode == FC_ALIGN) {                                /* 2 s standing still */
    FOR(i, 3) { S.sg[i] += in->gyro[i]; S.sa[i] += in->acc[i]; if (in->mag_new) S.sm[i] += in->mag[i]; if (in->gps_new) S.home[i] += in->gps_pos[i]; } if (in->gps_new) { S.count++; S.last_gps = S.t; }
    if (++S.n >= 2000 && S.count > 5) { float R[3][3]; align(); FOR(i, 3) { S.p[i] = S.home[i]/S.count; S.sg[i] = S.sa[i] = 0; } S.p[2] = in->baro; S.count = 0; memcpy(S.home, S.p, sizeof S.home); start_at(); qmat(S.q, R); S.yaw = atan2f(R[1][0], R[0][0]); S.mode = FC_TAKEOFF; }
  } else if (S.mode > FC_ALIGN && S.mode < FC_DONE) {
    estimate(in);
    if (k%4 == 0) { modes(in, 4*DT); outer(in, 4*DT); } attitude();
    if (S.mode != FC_DONE) { rates(in, out->motor); watch(in); }
  }
  memcpy(out->pos, S.p, sizeof S.p); memcpy(out->vel, S.v, sizeof S.v); memcpy(out->q, S.q, sizeof S.q); memcpy(out->bias, S.bg, sizeof S.bg);
  memcpy(out->want_pos, S.ref, sizeof S.ref); memcpy(out->want_rate, S.rate_d, sizeof S.rate_d); memcpy(out->rate, S.gf, sizeof S.gf);
  out->gone = S.gone; memcpy(out->eff, S.eff, sizeof S.eff); FOR(i, 4) out->eff_s[i] = sqrtf(S.E[i][i]); out->mode = S.mode; out->wp = S.wp; out->saturated = S.sat; out->rejected = S.rejected;
}
void fc_hot(const float *pos, const float *q) { FOR(i, 3) { S.p[i] = S.ref[i] = S.home[i] = pos[i]; S.C[i][i] = 1; S.C[3+i][3+i] = 0.05f; S.C[6+i][6+i] = 1e-3f; S.C[9+i][9+i] = 1e-4f; S.C[12+i][12+i] = 4e-3f; } float R[3][3]; memcpy(S.q, q, sizeof S.q); qmat(S.q, R); S.yaw = atan2f(R[1][0], R[0][0]); S.mode = P.nwp > 1 ? FC_MISSION : FC_HOLD; S.last_gps = 0; FOR(i, 4) S.Tc[i] = S.lag[i] = P.mass*G/4; S.thrust = P.mass*G; }
void fc_scale(const float *s) { FOR(i, 5) S.k[i] = s[i]; }
void fc_get(void *b) { memcpy(b, &S, sizeof S); memcpy((char *)b+sizeof S, &P, sizeof P); }
void fc_put(const void *b) { memcpy(&S, b, sizeof S); memcpy(&P, (const char *)b+sizeof S, sizeof P); }
