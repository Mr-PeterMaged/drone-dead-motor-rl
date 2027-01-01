function X = observe(o,n)
%OBSERVE  What the agent sees, all from the controller itself (nothing from the simulator): strengths found and their uncertainty, weakest motor, motor given up, distance to the route, speed, tilt, turning rates.
if isempty(o), o = zeros(30,n); o(7:10,:) = 1; o(27:30,:) = 0.1; end, e = sort(o(7:10,:)); X = [e*2-1;max(o(27:30,:),[],1)*5;o(26,:)>0;min(sqrt(sum(o(1:2,:).^2,1))/3,3);max(-3,min(3,o(3,:)/2));min(sqrt(sum(o(4:5,:).^2,1))/6,3);max(-3,min(3,o(6,:)/3));o(11,:)*1.5;min(sqrt(sum(o(12:13,:).^2,1))/4,3);min(abs(o(14,:))/15,3);o(15,:)];
end
