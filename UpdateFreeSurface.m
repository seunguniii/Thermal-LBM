
function [F,state,mass,fillFrac,Rho,V,Tfs,thermalChanged] = UpdateFreeSurface( ...
    Fstream,Fpost,state,mass,fillFrac,eF,ax,ay,eFx,eFy,wF,cs2,kappa,rho0,Tin)

% D2Q9 free-surface mass and interface update.
%
% eF(:,1) is x; eF(:,2) is y.
% MATLAB row increases downward.

LIQUID    = uint8(1);
INTERFACE = uint8(2);
GAS       = uint8(3);
SOLID     = uint8(4);

[row,col,~] = size(Fstream);
Tfs = Tin;
thermalChanged = false(row,col);
oppF = [1 4 5 2 3 8 9 6 7];

% Preserve the cell classifications before conversion.
oldActive = (state == LIQUID | state == INTERFACE);
oldInterface = find(state == INTERFACE);

%% Mass exchange across liquid/interface links
activeIdx = find(oldActive);

for n = 1:numel(activeIdx)
    [i,k] = ind2sub([row,col],activeIdx(n));
    dm = 0;

    for q = 2:9
        ni = i - eF(q,2);
        nk = k + eF(q,1);

        if ni < 1 || ni > row || nk < 1 || nk > col
            continue;
        end

        sN = state(ni,nk);

        if sN ~= LIQUID && sN ~= INTERFACE
            continue;          % gas and solid: no exchange
        end

        % Weight: average fill only for interface-interface links.
        if state(i,k) == INTERFACE && sN == INTERFACE
            w = 0.5*(fillFrac(i,k) + fillFrac(ni,nk));
        else
            w = 1;
        end

        dm = dm + w*(Fstream(i,k,oppF(q)) - Fpost(i,k,q));
    end

    mass(i,k) = mass(i,k) + dm;
end


%% Convert full and empty interface cells
newInterface = false(row,col);

% Shuffled order removes the left-to-right bias of find().
order = oldInterface(randperm(numel(oldInterface)));

for n = 1:numel(order)
    idx = order(n);
    if state(idx) ~= INTERFACE
        continue;
    end

    [i,k] = ind2sub([row,col],idx);
    m = mass(idx);

    % Collect neighbors by type (interior cells only).
    nbGas = []; nbLiq = []; nbInt = [];
    for q = 2:9
        ni = i - eF(q,2);
        nk = k + eF(q,1);
        if ni < 2 || ni > row-1 || nk < 2 || nk > col-1
            continue;
        end
        id = sub2ind([row,col],ni,nk);
        if state(id) == GAS
            nbGas(end+1) = id;
        elseif state(id) == LIQUID
            nbLiq(end+1) = id;
        elseif state(id) == INTERFACE
            nbInt(end+1) = id;
        end
    end

    % An interface cell with no liquid neighbor is disconnected.
    isolated = isempty(nbLiq);

    if m >= rho0*(1+kappa) && ~isolated
        % Excess liquid mass carries the source cell's temperature.
        excess = m - rho0;
        Tdonor = Tfs(idx);
    
        % Source cell becomes completely liquid.
        state(idx) = LIQUID;
        mass(idx) = rho0;
    
        if ~isempty(nbGas)
            % Create new interface cells.
            share = excess/numel(nbGas);
    
            state(nbGas) = INTERFACE;
            mass(nbGas) = share;
    
            newInterface(nbGas) = true;
    
            % Newly created liquid inherits donor temperature.
            Tfs(nbGas) = Tdonor;
            thermalChanged(nbGas) = true;
    
        elseif ~isempty(nbInt)
            % Distribute excess into existing interface cells.
            share = excess/numel(nbInt);
    
            for p = 1:numel(nbInt)
                id = nbInt(p);
    
                % Existing liquid thermal content.
                mOld = max(mass(id),0);
                TOld = Tfs(id);
    
                % Add incoming liquid mass.
                mNewRaw = mass(id) + share;
                mNew = max(mNewRaw,0);
    
                % Effective positive mass addition.
                mAdded = max(mNew-mOld,0);
    
                % Mix thermal content by mass.
                if mNew > eps
                    Tfs(id) = ...
                        (mOld*TOld + mAdded*Tdonor)/mNew;
                end
    
                mass(id) = mNewRaw;
                thermalChanged(id) = true;
            end
    
        else
            % Preserve the original fallback behavior.
            mass = Distribute(mass,nbInt,excess);
        end

    elseif m <= -kappa*rho0 || isolated
        % Becomes gas. Neighbors absorb the deficit or leftover mass.
        state(idx) = GAS;
        mass(idx) = 0;

        state(nbLiq) = INTERFACE;
        mass = Distribute(mass,[nbLiq nbInt],m);

    end
end


%% Update fluid distributions

F = Fstream;

% Remove distributions from gas and solid cells.
inactive = (state == GAS | state == SOLID);
F(repmat(inactive,1,1,9)) = 0;


%% Initialize newly created interface cells

% Calculate macroscopic variables from the previous active fluid cells.
rhoOld = sum(Fstream,3);

rhoSafe = rhoOld;
rhoSafe(~oldActive) = 1;

Vold = zeros(row,col,2);

Vold(:,:,1) = (sum(Fstream.*eFx,3) + 0.5*rhoOld.*ax)./rhoSafe;
Vold(:,:,2) = (sum(Fstream.*eFy,3) + 0.5*rhoOld.*ay)./rhoSafe;

Vold(repmat(~oldActive,1,1,2)) = 0;

cx = reshape(eFx,1,[]);
cy = reshape(eFy,1,[]);
wi = reshape(wF,1,[]);

newCells = find(newInterface);

for n = 1:numel(newCells)
    idx = newCells(n);

    [i,k] = ind2sub([row,col],idx);

    neighborRho = [];
    neighborVx = [];
    neighborVy = [];

    for q = 2:9
        ni = i - eF(q,2);
        nk = k + eF(q,1);

        if ni < 1 || ni > row || nk < 1 || nk > col
            continue;
        end

        if oldActive(ni,nk) && ...
           (state(ni,nk) == LIQUID || state(ni,nk) == INTERFACE)

            neighborRho(end+1) = rhoOld(ni,nk);
            neighborVx(end+1) = Vold(ni,nk,1);
            neighborVy(end+1) = Vold(ni,nk,2);
        end
    end

    if isempty(neighborRho)
        rhoN = rho0;
        ux = 0;
        uy = 0;

    else
        rhoN = mean(neighborRho);
        ux = mean(neighborVx);
        uy = mean(neighborVy);
    end

    u2 = ux^2 + uy^2;
    eu = ux.*cx + uy.*cy;

    feq = wi.*rhoN.*( ...
        1 + eu./cs2 ...
        + 0.5.*eu.^2./cs2^2 ...
        - 0.5.*u2./cs2);

    F(i,k,:) = reshape(feq,1,1,9);
end


%% Update volume fractions

fillFrac(:) = 0;

isLiquid = (state == LIQUID);
isInterface = (state == INTERFACE);

fillFrac(isLiquid) = 1;
fillFrac(isInterface) = mass(isInterface)./rho0;

% Keep the displayed volume fraction in its physical range.
fillFrac = min(1,max(0,fillFrac));

% Gas and solid cells contain no liquid mass.
mass(state == GAS | state == SOLID) = 0;


%% Recalculate macroscopic variables

active = (state == LIQUID | state == INTERFACE);

% Extend acceleration to newly created active cells
% using neighboring cells from the previous active domain.
axUse = ax;
ayUse = ay;

newActive = find(active & ~oldActive);

for n = 1:numel(newActive)
    idx = newActive(n);
    [i,k] = ind2sub([row,col],idx);

    nb = [];

    for q = 2:9
        ni = i - eF(q,2);
        nk = k + eF(q,1);

        if ni < 1 || ni > row || nk < 1 || nk > col
            continue;
        end

        if oldActive(ni,nk)
            nb(end+1) = sub2ind([row,col],ni,nk);
        end

    end

    if ~isempty(nb)
        axUse(idx) = mean(ax(nb));
        ayUse(idx) = mean(ay(nb));
    end

end

Rho = sum(F,3);
Rho(~active) = 0;

rhoSafe = Rho;
rhoSafe(~active) = 1;

V = zeros(row,col,2);

V(:,:,1) = (sum(F.*eFx,3) + 0.5*Rho.*axUse)./rhoSafe;

V(:,:,2) = (sum(F.*eFy,3) + 0.5*Rho.*ayUse)./rhoSafe;

V(repmat(~active,1,1,2)) = 0;

end%function

function mass = Distribute(mass,targets,amount)
if ~isempty(targets)
    mass(targets) = mass(targets) + amount/numel(targets);
end
end
