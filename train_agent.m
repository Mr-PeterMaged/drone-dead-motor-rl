function [P,H] = train_agent(seed,iters,file)
%TRAIN_AGENT  Proximal policy optimisation, written out: 128 flights per round, one decision every 0.2 s. About 6 s per round.
rng(seed); n = 128; T = 80; nx = 14; P = fresh(nx,5,0.01); V = fresh(nx,1,1); P.s = -0.7*ones(5,1); MP = zero(P); VP = MP; MV = zero(V); VV = MV; gam = 0.97; lam = 0.95; H = NaN(iters,4); it = 0; best = -inf; [At,Ct] = make_flights(128,999000); E = evaluate(At,Ct,[]); fprintf('fixed gains on the check flights: %.4f, alive %.3f\n',mean(E.score),mean(E.alive)); tic
for k = 1:iters
    [A,C] = make_flights(n,seed*100000+k); start(A,C,(1:n)+1000*k); X = zeros(nx,n,T+1); U = zeros(5,n,T); R = zeros(n,T); D = R; lp = R; x = observe([],n); al = true(1,n);
    for t = 1:T, X(:,:,t) = x; m = net(P,x); u = m+exp(P.s).*randn(5,n); U(:,:,t) = u; lp(:,t) = -sum(((u-m).^2)./(2*exp(2*P.s))+P.s,1); D(:,t) = al; o = env_mex('step',factors(u),200); [R(:,t),al] = reward(o,al); x = observe(o,n); end, X(:,:,T+1) = x;
    v = reshape(net(V,reshape(X,nx,[])),n,T+1); a = zeros(n,T); g = zeros(n,1); for t = T:-1:1, nxt = ones(n,1); if t<T, nxt = D(:,t+1); else, nxt = double(al'); end, d = R(:,t)+gam*v(:,t+1).*nxt-v(:,t); g = d+gam*lam*nxt.*g; a(:,t) = g; end
    G = a+v(:,1:T); j = find(D(:)>0); Xf = reshape(X(:,:,1:T),nx,[]); Uf = reshape(U,5,[]); lpf = lp(:)'; af = (a(:)-mean(a(j)))'/std(a(j)); Gf = G(:)'; lr = 1e-3*(1-0.8*k/iters);
    for e = 1:6, q = j(randperm(numel(j))); for b = 1:1024:numel(q)-512, i = q(b:min(end,b+1023)); N = numel(i); [m,c] = net(P,Xf(:,i)); z = Uf(:,i)-m; s2 = exp(2*P.s); l = -sum(z.^2./(2*s2)+P.s,1); w = exp(l-lpf(i)); use = ~((w>1.2&af(i)>0)|(w<0.8&af(i)<0)); dl = -(w.*af(i).*use)/N; dm = dl.*(z./s2); g = back(P,c,dm); g.s = sum(dl.*(z.^2./s2-1),2)-0.002; it = it+1; [P,MP,VP] = adam(P,g,MP,VP,lr,it); [y,c] = net(V,Xf(:,i)); [V,MV,VV] = adam(V,back(V,c,(y-Gf(i))/N),MV,VV,3*lr,it); end, end, P.s = max(P.s,-2);
    H(k,1:2) = [mean(sum(R,2)) mean(al)]; if mod(k,10)==0, E = evaluate(At,Ct,P); H(k,3:4) = [mean(E.score) mean(E.alive)]; if H(k,3)>best, best = H(k,3); B = P; end, fprintf('round %3d: reward %.1f, alive %.2f | check flights %.4f, alive %.3f (%.0f s)\n',k,mean(H(max(1,k-9):k,1)),mean(H(max(1,k-9):k,2)),H(k,3:4),toc); save(file,'B','H'); end
end, P = B;
end
function p = fresh(nx,ny,s), h = 32; p.W1 = orth(randn(h))*eye(h,nx); p.b1 = zeros(h,1); p.W2 = orth(randn(h)); p.b2 = p.b1; p.W3 = randn(ny,h)*s/sqrt(h); p.b3 = zeros(ny,1); end
function g = back(p,c,d), g.W3 = d*c{3}'; g.b3 = sum(d,2); d = (p.W3'*d).*(1-c{3}.^2); g.W2 = d*c{2}'; g.b2 = sum(d,2); d = (p.W2'*d).*(1-c{2}.^2); g.W1 = d*c{1}'; g.b1 = sum(d,2); end
function m = zero(p), for f = fieldnames(p)', m.(f{1}) = 0*p.(f{1}); end, end
function [p,m,v] = adam(p,g,m,v,lr,t), for f = fieldnames(g)', f = f{1}; m.(f) = 0.9*m.(f)+0.1*g.(f); v.(f) = 0.999*v.(f)+0.001*g.(f).^2; p.(f) = p.(f)-lr*(m.(f)/(1-0.9^t))./(sqrt(v.(f)/(1-0.999^t))+1e-8); end, end
