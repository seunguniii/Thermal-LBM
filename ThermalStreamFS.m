function G = ThermalStreamFS(eT,Gpost,state,thermalBC,wT,V,csT2)

LIQUID    = uint8(1);
INTERFACE = uint8(2);
GAS       = uint8(3);
SOLID     = uint8(4);

[row,col,q] = size(Gpost);
oppT = [1 4 5 2 3];
active = (state == LIQUID) | (state == INTERFACE);
colIdx = repmat(1:col,row,1);
G = zeros(size(Gpost));

% Rest population
G(:,:,1) = Gpost(:,:,1).*active;

% Post-collision temperature
Tpost = sum(Gpost,3);

Vx = V(:,:,1);
Vy = V(:,:,2);

for j = 2:q
    jo = oppT(j);
    sh = [-eT(j,2), eT(j,1)];

    % Pull streaming
    Gsrc = circshift(Gpost(:,:,j),sh);

    stSrc = circshift(state,sh);
    cSrc = circshift(colIdx,sh);

    % Local opposite population
    Gbb = Gpost(:,:,jo);
    isSolid = (stSrc == SOLID);
    isGas   = (stSrc == GAS);

    Gj = Gsrc;

    % Stationary solid walls
    Gj(isSolid) = Gbb(isSolid);

    % Free surface
    if thermalBC.hGas == 0

        % Moving adiabatic interface correction
        eV = eT(j,1).*Vx + eT(j,2).*Vy;
        Gmove = Gbb + 2*wT(j).*Tpost.*eV./csT2;

        Gj(isGas) = Gmove(isGas);

    else
        % Existing convective thermal boundary
        h = thermalBC.hGas;

        Tw = (2*thermalBC.alphaT*Tpost + ...
              h*thermalBC.Tamb)./ ...
              (2*thermalBC.alphaT + h);

        Gj(isGas) = -Gbb(isGas) + ...
            2*wT(j)*Tw(isGas);
    end

    % Differential-temperature side walls
    if thermalBC.side == "differential"
        hot  = isSolid & (cSrc == 1);
        cold = isSolid & (cSrc == col);

        Gj(hot) = -Gbb(hot) + ...
            2*wT(j)*thermalBC.Tleft;

        Gj(cold) = -Gbb(cold) + ...
            2*wT(j)*thermalBC.Tright;
    end

    Gj(~active) = 0;
    G(:,:,j) = Gj;

end
end
