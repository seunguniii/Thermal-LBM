function [Rho,V] = Macroscopic(F,active,ax,ay,eFx,eFy)

[row,col,~] = size(F);

% Density
Rho = sum(F,3);
Rho(~active) = 0;

% Force density
Fx = Rho.*ax;
Fy = Rho.*ay;

% Avoid division by zero in inactive cells
rhoSafe = Rho;
rhoSafe(~active) = 1;

% Velocity with Guo half-force correction
V = zeros(row,col,2);

V(:,:,1) = (sum(F.*eFx,3) + 0.5*Fx)./rhoSafe;
V(:,:,2) = (sum(F.*eFy,3) + 0.5*Fy)./rhoSafe;

% Zero velocity outside the liquid
V(repmat(~active,1,1,2)) = 0;

end