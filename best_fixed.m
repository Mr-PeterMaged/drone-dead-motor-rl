function u = best_fixed(per_kind,n,rounds)
%BEST_FIXED  The fair opponent of the agent: the best constant gain factors, found by a cross-entropy search on random flights. per_kind: one set for each kind of fault (columns), as a gain table that is told the truth about the fault; otherwise one set for everything.
if nargin<2, n = 24; end, if nargin<3, rounds = 10; end, rng(5); kinds = 0; if per_kind, kinds = 1:4; end
for q = 1:numel(kinds), m = zeros(5,1); s = 0.5*ones(5,1); for k = 1:rounds, [A,C] = make_flights(n,7000+100*q+k,kinds(q)); Z = m+s.*randn(5,20); Z(:,1) = m; J = zeros(1,20); for i = 1:4, j = (i-1)*5+(1:5); g = kron(factors(Z(:,j)),ones(1,n)); E = evaluate(repmat(A,1,5),repmat(C,1,5),g,false); J(j) = mean(reshape(E.score,n,5)); end, [~,o] = sort(J,'descend'); e = Z(:,o(1:5)); m = 0.3*m+0.7*mean(e,2); s = max(0.08,0.3*s+0.7*std(e,0,2)); end, u(:,q) = factors(m); fprintf('constant factors for kind %d: %s\n',kinds(q),sprintf('%.2f ',u(:,q))); end
end
