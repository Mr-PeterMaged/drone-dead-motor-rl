# A quadrotor that flies on with a dead motor

One motor of a small quadrotor gets weak or stops in flight. The controller notices, finds out which one and how bad it is, changes the way it flies, and continues its route. A reinforcement learning agent adjusts the controller gains on the way. The controller is in C, the learning is written in plain MATLAB.

![Study](results/study.png)

## Result

150 new random flights per row: mass, inertia, motor delay, wind up to 7 m/s, gusts, route and fault all vary. Each cell: flights survived, mean distance to the route.

| | Plain controller | + strength estimate and spin mode | + best constant gains | + gain table that knows the fault | **+ learned agent** |
|---|---|---|---|---|---|
| Healthy | 100 %, 0.58 m | 100 %, 0.54 m | 100 %, 0.45 m | 100 %, 0.45 m | 100 %, 0.45 m |
| One weak motor (30–90 %) | 100 %, 0.74 m | 100 %, 0.57 m | 100 %, 0.47 m | 100 %, 0.49 m | 100 %, 0.47 m |
| **One motor dead (0–25 %)** | **0 %** | 100 %, 0.60 m | 96 %, 0.49 m | 97 %, 0.49 m | **100 %, 0.47 m** |
| Two weak motors | 99 %, 0.71 m | 100 %, 0.56 m | 100 %, 0.47 m | 100 %, 0.46 m | 100 %, 0.46 m |

What I take from this:

- **Classical control saves the aircraft**, not learning. The spin mode turns 0 % into 100 %.
- **The agent is worth having only for the dead motor.** Constant gains make a trade: soft ones survive but fly loosely, tight ones fly well but lose 4 % of the flights. The agent gets both.
- **In the other three cases a good set of constant gains is just as good.** The difference to the agent is within the statistical error. Without that comparison, the agent would have looked 15–20 % better everywhere.

## How it works

1. **Finding the fault.** A Kalman filter compares the turning acceleration and lift with the commands, and estimates the strength of each motor. A weak motor is found within 0.06 s (median), 0.12 s in 95 % of the cases.
2. **Weak motor.** The thrusts are shared out again according to the strengths.
3. **Dead motor.** With three propellers the heading cannot be held. The controller lets the frame spin (about 19 rad/s) and only points the thrust. The gains come from an optimal regulator (LQR) for eight spin speeds. The motor opposite the dead one only helps a little.
4. **The detail that mattered most:** keep at least 1.2 times the weight as thrust until the spin has built up. Before that, 26 % of the flights with a dead motor were lost.
5. **The agent** is a small network (two layers of 32). Every 0.2 s it sees the estimates of the controller and sets five gain factors between 0.33 and 3: turning rate, attitude, speed, position, integrals. It is trained with proximal policy optimisation on about 19,000 flights per run, in 20 minutes on one processor core.

## Run it

MATLAB R2019b with the Control System and Statistics Toolboxes. The compiled file for 64-bit Windows is included. Elsewhere run `mex env_mex.c plant.c fc.c` first.

```matlab
run_tests                              % 11 checks, under 1 min
run_study(150)                         % the table, a few minutes
plot_results
train_agent(3,150,'data/my_agent.mat') % train your own
```

## Limits

- Simulation only. The frame, motors and sensors are modelled, not measured.
- "Strength" stands for everything that weakens a motor: resistance, a damaged propeller, a failing driver. It is one number per motor, not a model of the electrical fault.
- The estimate takes extra weight for weakness, because the controller believes in a fixed mass. That is why the points lie a little low in the figure (typical error 0.06).
- The agent of run 2 was chosen over run 1 on 128 check flights. The table uses other flights.
- Landing with a dead motor is not included. Spinning at 19 rad/s, that would be rough.
- The challenge suggests the Reinforcement Learning Toolbox and Simulink. Here the learning is written out, which made the many parallel flights fast.

## Licence

MIT. The idea comes from the MathWorks Challenge Projects list (project 235). This is an independent implementation. The flight controller is based on my project [drone-flight-controller](https://github.com/Mr-PeterMaged/drone-flight-controller).
