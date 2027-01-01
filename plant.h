/* The aircraft and its sensors: rigid body with quaternion, four motors with delay, air drag, ground, wind with gusts, noisy sensors. Double precision, steps of 0.25 ms. */
#ifndef PLANT_H
#define PLANT_H
#include "fc.h"
typedef struct {
  double m, J[3], lx, ly, kT, kq, tau, tmax, curve, cd[3], rotor_drag, Jr, spin_drag;        /* true values, may differ from what the controller believes */
  double wind[3], gust, gust_time, vfull, cap, resist, amp_per_n;                 /* wind m/s, strength and correlation time of gusts, battery: V, As, ohm, A per N */
  double gyro_n, acc_n, gyro_bias, acc_bias, gyro_w, vib, gps_p, gps_v, baro_s, baro_w, mag_s, mag_dec, mag_dip;   /* noise; vib: m/s2 at hover */
  double gps_lost, delay, health[4], fail_at, latency;                            /* time at which the receiver fails; extra delay of the motor commands (steps of 1 ms); motor strengths after fail_at */
} plant_par;
typedef struct { double p[3], v[3], q[4], w[3], om[4], T[4], ph[4], g[3], charge, volt, amp, t, bg[3], ba[3], bb, a[3]; unsigned long long rng; double spare; int have, k; double line[40][4]; double gl[3]; } plant;
void plant_start(plant *x, const plant_par *p, unsigned seed, double height);             /* already hovering */
void plant_init(plant *x, const plant_par *p, unsigned seed);
void plant_step(plant *x, const plant_par *p, const float *motor);                /* 1 ms */
void plant_sense(plant *x, const plant_par *p, fc_in *in);
#endif
