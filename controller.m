function c = controller(a,wp,g,o)
%CONTROLLER  Settings of the flight controller for aircraft a and a route wp (n x 4: x y z speed). g: gains from design_gains. Order of the fields = order in fc.h.
if nargin<3, g = design_gains(a); end
c.mass = a.m; c.J = a.J; c.lx = a.lx; c.ly = a.ly; c.kq = a.kq; c.tmax = a.tmax; c.curve = a.curve; c.tau = a.tau; c.vfull = a.vfull; c.rate_p = g.rate_p; c.rate_i = g.rate_i; c.rate_d = g.rate_d; c.att_p = g.att_p; c.vel_p = g.vel_p; c.vel_i = g.vel_i; c.pos_p = g.pos_p; c.filter = g.filter;
c.max_tilt = deg2rad(40); c.max_rate = 6; c.max_speed = 14; c.max_climb = 2.5; c.max_acc = 4; c.mag_dec = a.mag_dec; c.vlow = 14.4; c.gyro_n = 2e-3; c.acc_n = 0.05; c.gyro_w = 3e-4; c.acc_w = 2e-3; c.gps_p = 0.9; c.gps_v = 0.12; c.baro_s = 0.3; c.mag_s = 0.05;
c.realloc = 0; c.watch = 0.6; c.retire = 0.27; c.helper = 0.03; c.seen = 20; c.floor_t = 1.2; [K,r] = spin_gains(a); c.spin_r = r; c.spin_K = permute(K,[1 2 3]); n = size(wp,1); w = zeros(4,32); w(:,1:n) = wp'; c.nwp = n; c.wp = w; if nargin>3, for f = fieldnames(o)', c.(f{1}) = o.(f{1}); end, end
end
