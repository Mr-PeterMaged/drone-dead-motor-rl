/* Flight controller for a quadrotor. Portable C99, single precision, no memory allocation, no operating system calls.
   World: x east, y north, z up. Body: x forward, y left, z up. Call fc_step every millisecond. */
#ifndef FC_H
#define FC_H
#define FC_MAXWP 32
enum { FC_IDLE, FC_ALIGN, FC_TAKEOFF, FC_MISSION, FC_HOLD, FC_LAND, FC_RETURN, FC_BLIND_LAND, FC_DONE };
enum { FC_CMD_NONE, FC_CMD_START, FC_CMD_LAND, FC_CMD_RETURN, FC_CMD_KILL };

typedef struct {                       /* what the sensors say */
  float gyro[3], acc[3];               /* rad/s, m/s2: every step */
  float gps_pos[3], gps_vel[3];        /* m, m/s: valid when gps_new */
  float baro, mag[3], volt;            /* m, direction of the field in the body, battery voltage */
  int gps_new, baro_new, mag_new, command;
} fc_in;

typedef struct {                       /* what the controller does and thinks */
  float motor[4];                      /* 0..1: front left, front right, back right, back left */
  float pos[3], vel[3], q[4], bias[3]; /* estimate */
  float want_pos[3], want_rate[3], rate[3];
  int mode, wp, saturated, rejected;
  int gone;                            /* motor given up (1..4), 0 none */
  float eff[4], eff_s[4];              /* strength found for each motor (1 = healthy) and its uncertainty */
} fc_out;

typedef struct {                       /* numbers of the aircraft and gains; all floats so it can be sent as one block */
  float mass, J[3], lx, ly, kq, tmax, curve, tau, vfull; /* kg, kg m2, arms, torque/thrust, thrust of one motor at full voltage, its curve (0 linear, 1 square), delay, V */
  float rate_p[3], rate_i[3], rate_d[3], att_p[3], vel_p[2], vel_i[2], pos_p[2], filter;  /* [2]: horizontal, vertical; filter in Hz */
  float max_tilt, max_rate, max_speed, max_climb, max_acc, mag_dec, vlow;
  float gyro_n, acc_n, gyro_w, acc_w, gps_p, gps_v, baro_s, mag_s;                        /* noise levels for the estimator */
  float realloc, watch;                                                                   /* 1: share the work according to the strength found for each motor; speed of the strength estimate */
  float retire, helper, seen, floor_t, spin_r[8], spin_K[8][6][2];                                       /* a motor weaker than this is switched off and the aircraft spins; share of the weight on the helper motor; filter of the strength estimate (Hz); least thrust while the spin builds up (share of the weight); gains from spin_gains.m */
  float nwp, wp[FC_MAXWP][4];                                                             /* route: x y z speed */
} fc_par;

void fc_init(const fc_par *p);
void fc_step(const fc_in *in, fc_out *out);
int fc_bytes(void);
void fc_hot(const float *pos, const float *q);                  /* start in the air, hovering */
void fc_scale(const float *s);                                  /* factors for the gains: turning rate, attitude, speed, position, integrals */
void fc_get(void *b); void fc_put(const void *b);               /* copy the whole memory, to run many controllers in turn */
#endif
