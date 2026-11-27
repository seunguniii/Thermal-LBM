function F = StreamOpenTank(eF,solid,Fpost,bc,state,V)

% For every active cell (liquid or interface) and every direction j:
%   source is solid               -> halfway bounce-back
%   source is gas                 -> atmospheric-pressure reconstruction
%   source is liquid or interface -> ordinary streaming
%
% eF(:,1) is x; eF(:,2) is y. Matrix rows increase downward.

LIQUID    = uint8(1);
INTERFACE = uint8(2);
GAS       = uint8(3);
SOLID     = uint8(4);

[~,~,q] = size(Fpost);

oppF = [1 4 5 2 3 8 9 6 7];

active = (state == LIQUID) | (state == INTERFACE);

if any(active(1,:)) || any(active(end,:)) || ...
   any(active(:,1)) || any(active(:,end))
    error("Active fluid reached the outer computational boundary.");
end

solidAll = solid | (state == SOLID);
gasAll   = (state == GAS);

% Velocity of the destination cell, used in the reconstruction
ux = V(:,:,1);
uy = V(:,:,2);

if isfield(bc,'uMax')
    sp = sqrt(ux.^2 + uy.^2);
    s  = min(1,bc.uMax./max(sp,eps));
    ux = ux.*s;
    uy = uy.*s;
end

u2  = ux.^2 + uy.^2;
cs2 = bc.cs2;

F = zeros(size(Fpost),'like',Fpost);

for j = 1:q

    jo = oppF(j);

    % Pull from the source cell: out(i,k) = in(i+ey, k-ex)
    sh = [-eF(j,2), eF(j,1)];

    Fsrc     = circshift(Fpost(:,:,j),sh);
    solidSrc = circshift(solidAll,sh);
    gasSrc   = circshift(gasAll,sh);

    % Halfway bounce-back population
    Fbb = Fpost(:,:,jo);

    % Free-surface population: feq(j) + feq(jo) - Fpost(jo)
    cx = bc.cL*eF(j,1);
    cy = bc.cL*eF(j,2);
    cu = cx*ux + cy*uy;

    Frec = 2*bc.wF(j)*bc.rhoGas ...
         .*(1 + 0.5*cu.^2/cs2^2 - 0.5*u2/cs2) - Fbb;

    if isfield(bc,'clampNegative') && bc.clampNegative
        Frec = max(Frec,0);
    end

    Fj = Fsrc;
    Fj(solidSrc) = Fbb(solidSrc);
    Fj(gasSrc)   = Frec(gasSrc);
    Fj(~active)  = 0;

    F(:,:,j) = Fj;

end

end
