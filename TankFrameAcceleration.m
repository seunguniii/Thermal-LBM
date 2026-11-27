function [ax,ay,gEffX,gEffY] = TankFrameAcceleration(X,Y,V,theta,thetaDot,thetaDDot, tankAx,tankAy,g0)

R = [cos(theta), -sin(theta);
     sin(theta),  cos(theta)];

gBody = R.'*[0;-g0];
aBody = R.'*[tankAx;tankAy];

Vx = V(:,:,1);
Vy = V(:,:,2);

% Effective gravity, excluding Coriolis acceleration
gEffX = gBody(1) - aBody(1) + thetaDDot.*Y + thetaDot^2.*X;
gEffY = gBody(2) - aBody(2) - thetaDDot.*X + thetaDot^2.*Y;

% Total tank-frame acceleration
ax = gEffX + 2*thetaDot.*Vy;
ay = gEffY - 2*thetaDot.*Vx;

end