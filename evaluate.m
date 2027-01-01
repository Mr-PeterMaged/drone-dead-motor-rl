function [R,L] = evaluate(A,C,policy,keep)
%EVALUATE  Fly all flights for 16 s. policy: [] fixed gains, a column of 5 factors (or one column per flight), or a network from train_agent. R.alive, R.err (m, mean distance to the route), R.score (mean reward per decision).
n = numel(A); start(A,C,1:n); g = ones(5,n); o = []; R.alive = true(1,n); E = zeros(80,n); R.r = E; L = {}; R.G = zeros(5,n,80); X = observe([],n);
for k = 1:80
    if isstruct(policy), g = factors(net(policy,X)); elseif size(policy,2)==n, g = policy; elseif ~isempty(policy), g = repmat(policy(:),1,n); end
    if nargin>3&&keep, [o,l] = env_mex('step',g,200); L{k} = l; else, o = env_mex('step',g,200); end, X = observe(o,n); [R.r(k,:),R.alive] = reward(o,R.alive); E(k,:) = o(16,:); R.G(:,:,k) = g; end
R.alive = o(17,:)>0; R.err = sqrt(mean(min(E,400),1)); R.score = mean(R.r,1); if ~isempty(L), L = cat(2,L{:}); end
end
