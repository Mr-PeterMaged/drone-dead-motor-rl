function [r,alive] = reward(o,was)
%REWARD  For 0.2 s of flight: distance to the route (up to 5 m), tilting beyond 60 degrees, a crash.
alive = o(17,:)>0; r = (-min(sqrt(o(16,:)),5)-max(0,o(22,:)-1.05)*0.5).*alive-25*(was&~alive);
end
