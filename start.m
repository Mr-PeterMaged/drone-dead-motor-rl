function start(A,C,seeds)
%START  Put flights into the simulator: A, C cell arrays of aircraft and controllers.
f = @(s,t) t(cell2mat(cellfun(@(x) double(x(:)),struct2cell(s),'UniformOutput',false))); P = cellfun(@(s) f(s,@double),A,'UniformOutput',false); Q = cellfun(@(s) f(s,@single),C,'UniformOutput',false); env_mex('reset',[P{:}],[Q{:}],seeds);
end
