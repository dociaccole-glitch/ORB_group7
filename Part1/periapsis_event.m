function [value, isterminal, direction] = periapsis_event(~, X)
% PERIAPSIS_EVENT  Event function for ode45: stops the integration at the
% periapsis of the transfer ellipse, i.e. when the radial velocity r.v
% crosses zero going from negative (radius decreasing) to positive.
value      = dot(X(1:3), X(4:6));   % r.v
isterminal = 1;                     % stop the integration
direction  = +1;                    % only crossings from - to +
end
