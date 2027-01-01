function [y,c] = net(p,X)
%NET  Two layers of 32 tanh units.
a = tanh(p.W1*X+p.b1); b = tanh(p.W2*a+p.b2); y = p.W3*b+p.b3; c = {X,a,b};
end
