function [A,C,F] = make_flights(n,seed,kind)
%MAKE_FLIGHTS  n random flights: aircraft that differ from what the controller believes, wind, route and a motor fault. kind: 0 mixed, 1 healthy, 2 one weak motor (30 to 90 %), 3 one dead or nearly dead motor (0 to 25 %), 4 two weak motors. F: kind, motor, strength and time of each fault.
if nargin<3, kind = 0; end, s = RandStream('mt19937ar','Seed',seed); u = @(a,b) a+(b-a)*rand(s); a0 = aircraft(); c0 = controller(a0,[0 0 10 5]); A = cell(1,n); C = A; F = zeros(n,4);
for i = 1:n
    a = a0; k = kind; if ~k, k = find(rand(s)<[0.1 0.45 0.9 1],1); end, a.m = a0.m*u(0.9,1.25); a.J = a0.J.*[u(0.85,1.15) u(0.85,1.15) u(0.85,1.15)]; a.tau = a0.tau*u(0.8,1.25); a.kT = a0.kT; h = u(0,2*pi); a.wind = u(0,7)*[cos(h) sin(h) 0]; a.gust = u(0,2.5); a.vib = u(2,6); m = randi(s,4); t = u(1,4); e = 1;
    switch k, case 2, e = u(0.3,0.9); a.health(m) = e; case 3, e = max(0,u(-0.15,0.25)); a.health(m) = e; case 4, e = u(0.45,0.9); a.health(m) = e; a.health(mod(m+randi(s,3)-1,4)+1) = u(0.45,0.9); end, a.fail_at = t; if k==1, a.fail_at = 1e9; end
    p = [0 0 10]; w = zeros(5,4); for j = 1:5, h = u(0,2*pi); p = [p(1:2)*0.5+u(10,22)*[cos(h) sin(h)] u(8,13)]; w(j,:) = [p u(3,11)]; end, c = c0; c.nwp = 5; c.wp = zeros(4,32); c.wp(:,1:5) = w'; c.realloc = 1; A{i} = a; C{i} = c; F(i,:) = [k m e t];
end
end
