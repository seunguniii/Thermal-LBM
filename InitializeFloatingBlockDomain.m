
function [state,fillFrac,mass] = InitializeFloatingBlockDomain( ...
    row,col,xLeft,xRight,yBottom,yTop,initRho,dx,solid)

LIQUID    = uint8(1);
INTERFACE = uint8(2);
GAS       = uint8(3);
SOLID     = uint8(4);

% Validate the initial block geometry.
xMax = (col-2)*dx;
yMax = (row-2)*dx;

if xLeft < 0 || xRight > xMax || xLeft >= xRight
    error("Invalid horizontal liquid-block dimensions.");
end

if yBottom < 0 || yTop > yMax || yBottom >= yTop
    error("Invalid vertical liquid-block dimensions.");
end

% Initialize the entire domain as gas.
state = repmat(GAS,row,col);
fillFrac = zeros(row,col);

% Calculate cell volume fractions from geometric overlap.
% Physical coordinates:
%   x increases to the right.
%   y increases upward.
%
% Matrix row indexing increases downward.

for i = 2:row-1

    cellBottom = (row-1-i)*dx;
    cellTop = cellBottom+dx;

    overlapY = max(0, ...
        min(cellTop,yTop)-max(cellBottom,yBottom));

    for j = 2:col-1

        cellLeft = (j-2)*dx;
        cellRight = cellLeft+dx;

        overlapX = max(0, ...
            min(cellRight,xRight)-max(cellLeft,xLeft));

        fillFrac(i,j) = ...
            (overlapX*overlapY)/(dx^2);

    end
end

% Classify liquid and interface cells.
state(fillFrac >= 1-1e-12) = LIQUID;

isInterface = fillFrac > 1e-12 & fillFrac < 1-1e-12;
state(isInterface) = INTERFACE;

% Apply solid boundaries and obstacles.
state(solid) = SOLID;
fillFrac(solid) = 0;

% Initialize liquid mass.
mass = initRho.*fillFrac;
mass(solid) = 0;

end
