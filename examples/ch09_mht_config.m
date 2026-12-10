function c = ch09_mht_config()
%CH09_MHT_CONFIG Two established cyclists observed in a Cartesian plane.
%   State order is [x; y; vx; vy]. The clutter box has one row per axis.

c.dt = 1;
c.F = [eye(2), c.dt * eye(2); zeros(2), eye(2)];
c.H = [eye(2), zeros(2)];
G = [0.5 * c.dt^2 * eye(2); c.dt * eye(2)];
c.Q = 0.12^2 * (G * G.');
c.R = eye(2);
c.initialP = diag([0.6, 0.6, 0.55, 0.55].^2);
c.PD = 0.90;
c.clutterBox = [-9, 9; -10, 14];
c.clutterMean = 1.5;
c.start = [-3, 3; -3.6, -3.6; 0.75, -0.75; 0.9, 0.9];
c.crossingTime = 4;
c.scans = 12;
c.minSeparation = 2;
c.cap = 16;
c.relativeFloor = 0.01;
c.seed = 1979;
end
