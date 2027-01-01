function [K,r,top] = spin_gains(a)
%SPIN_GAINS  Gains for flying with three propellers. One motor is dead, the opposite one only helps a little, the frame spins.
%   K: 2 x 6 x 8, for spin speeds r (rad/s). States: turning rates p q, wanted thrust direction in the body nx ny, thrust difference of the strong pair, thrust of the helper (all as distance from the steady spin). Inputs: the two thrusts. Dead motor = front left; the others follow by mirroring.
r = [3 6 9 12 16 20 25 32]; K = zeros(2,6,8); J = a.J; t = a.tau+0.004; Q = diag([0.02 0.02 12 12 0 0]); R = 0.05*eye(2); top = zeros(1,8);
for i = 1:8, w = r(i); A = [0 -(J(3)-J(2))*w/J(1) 0 0 a.ly/J(1) -a.ly/J(1);(J(3)-J(1))*w/J(2) 0 0 0 a.lx/J(2) a.lx/J(2);0 -1 0 w 0 0;1 0 -w 0 0 0;0 0 0 0 -1/t 0;0 0 0 0 0 -1/t]; B = [zeros(4,2);eye(2)/t]; K(:,:,i) = lqr(A,B,Q,R); top(i) = max(real(eig(A-B*K(:,:,i)))); end
end
