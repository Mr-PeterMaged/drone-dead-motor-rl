function a = aircraft()
%AIRCRAFT  A racing quadrotor of the 250 mm class with 5 inch propellers and a GPS receiver. SI units. Order of the fields = order in plant.h.
a.m = 0.65; a.J = [0.0029 0.0027 0.0050]; a.lx = 0.088; a.ly = 0.088; a.kT = 1.25e-6; a.kq = 0.013; a.tau = 0.030; a.tmax = 7.6; a.curve = 0.6; a.cd = [0.014 0.014 0.03]; a.rotor_drag = 0.035; a.Jr = 4e-6; a.spin_drag = 2.2e-4;      % mass, inertia, arms, thrust per speed^2, torque/thrust, motor delay, largest thrust of one motor, shape of the thrust curve, drag areas, drag of the turning propellers, rotor inertia, drag of a spinning frame
a.wind = [0 0 0]; a.gust = 0; a.gust_time = 1.2; a.vfull = 16.6; a.cap = 1.5*3600; a.resist = 0.035; a.amp_per_n = 1.9;                         % wind, gusts, battery (4 cells, 1.5 Ah), current per newton
a.gyro_n = 1.2e-4; a.acc_n = 1.5e-3; a.gyro_bias = 0.01; a.acc_bias = 0.08; a.gyro_w = 1e-4; a.vib = 4; a.gps_p = 0.7; a.gps_v = 0.08; a.baro_s = 0.12; a.baro_w = 0.01; a.mag_s = 0.01; a.mag_dec = 0.06; a.mag_dip = 1.0;    % sensor noise, vibration (m/s2), compass: declination and dip
a.gps_lost = 1e9; a.delay = 1; a.health = [1 1 1 1]; a.fail_at = 1e9; a.latency = 0;
end
