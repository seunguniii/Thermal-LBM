%%%--- LBM FREE-SURFACE SOLVER ---%%%
%
% D2Q9 (fluid)              D2Q5 (thermal)
%
%   7  3  6                      3
%   4  1  2                   4  1  2
%   8  5  9                      5
clear; clc; close all;


%% =========================================================
%  1. PARAMETERS
%  =========================================================

% Lattice 
dx = 1;
dt = 1;

cL   = dx/dt; % lattice speed
c    = cL/sqrt(3); % speed of sound
c2   = c*c;
csT2 = 1/3; % thermal lattice sound speed squared

% tank, liquid
row = 240;
col = 200;

domain_type = "open tank";

% initial liquid depth, 0.5 for interface layer
fill_level = round(0.25*row*dx) + 0.5;

% Fluid
initRho = 1;
rhoGas  = initRho;

omegaF = 1.3;
g0     = 3e-4; % gravity in lattice units
kappa = 0.01; % interface conversion tolerance

% Thermal
enableThermal = true;
Pr    = 1;
Thot  = 1;
Tcold = 0;
beta  = 0.1; % beta*DeltaT < ~0.1

Tref   = (Thot + Tcold)/2;
DeltaT = Thot - Tcold;

% Initial temperature profile
start.type  = "tanh";
start.y0    = 0.5*fill_level; % thermocline height (tanh only)
start.delta = 15; % thermocline half-width (tanh only)

% Thermal boundaries
%   side  : adiabatic / differential (left wall hot, right wall cold)
%   hGas  : heat transfer coefficient of the free surface (0 : insulated)
thermalBC.side  = "adiabatic";
thermalBC.hGas  = 0;
thermalBC.Tamb  = Tcold;
thermalBC.Tleft  = Thot; % used only if side == differential
thermalBC.Tright = Tcold;

% Tank motion
motion.enabled = true;

motion.amplitudeX     = -0.5; % lattice length units
motion.amplitudeY     = 0.5; % lattice length units
motion.amplitudeTheta = 0.1; % radians

motion.frequencyX     = 0.002; % cycles per time unit
motion.frequencyY     = 0.002;
motion.frequencyTheta = 0.001;

motion.theta0 = 0.0;

% drive the tank at the first sloshing mode, override frequencyX
% needs a set amplitude
motion.driveAtSlosh = false;

% Run control
runName      = "test";
baselineName = "baseline";
resultFile   = char("results_" + runName + ".mat");

nSteps     = 40000; % ~ 11 sloshing periods
printEvery = 100;
plotEvery  = 10;
saveEvery  = 1000;

fluid_plot_type = "density";   % speed | density | ux | uy | vorticity

% Cell types
LIQUID    = uint8(1);
INTERFACE = uint8(2);
GAS       = uint8(3);
SOLID     = uint8(4);


%% =========================================================
%  2. DERIVED QUANTITIES
%  =========================================================

viscosity = c2*(1/omegaF - 0.5)*dt;

alphaT = viscosity/Pr;
omegaT = 1/(alphaT/csT2 + 0.5);

thermalBC.alphaT = alphaT;

% Buoyancy frequency, linear sloshing frequency (reference values)
Nbuoy = sqrt(g0*beta*DeltaT/fill_level);

kSlosh = pi/((col-2)*dx);
wSlosh = sqrt(g0*kSlosh*tanh(kSlosh*fill_level));
fSlosh = wSlosh/(2*pi);

% Drive tank at the first sloshing mode when requested
if motion.driveAtSlosh
    motion.frequencyX = fSlosh;
end

if omegaT > 1.9
    warning('omegaT = %.3f is close to 2. Increase alphaT by reducing Pr or omegaF.',omegaT);
end

if beta*DeltaT > 0.1
    warning('beta*DeltaT = %.3f exceeds the Boussinesq limit of about 0.1.', beta*DeltaT);
end


%% =========================================================
%  3. LATTICE CONSTANTS
%  =========================================================

% D2Q9 directions; column 1: x / column 2: y
eF = [ 0,  0; 1,  0; 0,  1;
      -1,  0; 0, -1; 1,  1;
      -1,  1; -1, -1; 1, -1];

eFx = reshape(cL*eF(:,1),1,1,9);
eFy = reshape(cL*eF(:,2),1,1,9);

wF = [4/9;
      1/9; 1/9; 1/9; 1/9;
      1/36; 1/36; 1/36; 1/36];

% D2Q5 directions
eT = [ 0,  0; 1,  0; 0,  1;
      -1,  0; 0, -1];

wT = [1/3; 1/6; 1/6; 1/6; 1/6];

% Free-surface boundary data [Stream()]
fluidBC.type   = domain_type;
fluidBC.rhoGas = rhoGas;
fluidBC.cL     = cL;
fluidBC.cs2    = c2;
fluidBC.wF     = wF;

% Optional stabilizers [StreamOpenTank()]
% fluidBC.uMax          = 0.2;    % limit the velocity in the reconstruction
% fluidBC.clampNegative = true;   % clamp reconstructed populations at zero


%% =========================================================
%  4. DOMAIN AND LIQUID INITIALIZATION
%  =========================================================

boundary = BuildBoundary(row,col,domain_type);
solid    = boundary;

% Cell-center height (column vector), 2D
% inside bottom y = 0, first interior row y = 0.5
yc   = ((row - (1:row)') - 0.5)*dx;
yMat = repmat(yc,1,col);

% Full-width pool resting on the floor
[state,fillFrac,mass] = InitializeFloatingBlockDomain(row,col, 0,(col-2)*dx, ...
                                                      0,fill_level, initRho,dx,solid);
active = (state == LIQUID) | (state == INTERFACE);


%% =========================================================
%  5. TEMPERATURE PROFILE
%  =========================================================

switch start.type
    case "linear"
        Tfun = @(y) Tcold + DeltaT*min(max(y/fill_level,0),1);

    case "tanh"
        Tfun = @(y) Tcold + 0.5*DeltaT*(1 + tanh((y - start.y0)/start.delta));
    
    case "inverse tanh"
        Tfun = @(y) Tcold + 0.5*DeltaT*(1 + tanh((-y + start.y0)/start.delta));

    case "uniform"
        Tfun = @(y) Tref*ones(size(y));

    otherwise
        error("Unknown stratification type.");
end %switch start.type

T = Tref*ones(row,col);
T(active) = Tfun(yMat(active));
xMat = repmat(((1:col)-1.5)*dx,row,1);
T(active) = Tfun(yMat(active) - 2*cos(2*pi*xMat(active)/((col-2)*dx)));


%% =========================================================
%  6. HYDROSTATIC FLUID INITIALIZATION
%  =========================================================

% 1D density profile in equilibrium w/ body force: 
%     Fy = -rho*g0 + rho0*beta*(T-Tref)*g0
% W/ depth s below the surface:
%     d(rho)/ds = a*(rho - rho0*b),  a = g0/cs^2,  b = beta*(T-Tref)
% Surface density == gas density.

sFine = linspace(0,fill_level,4001)';
bFine = beta*(Tfun(fill_level - sFine) - Tref);
aHyd  = g0/c2;

rhoFine = exp(aHyd*sFine).*(rhoGas - aHyd*initRho*cumtrapz(sFine,bFine.*exp(-aHyd*sFine)));

rhoCol = interp1(sFine,rhoFine,fill_level - yc,'linear',rhoGas);
rhoMat = repmat(rhoCol,1,col);

Rho = zeros(row,col);
Rho(active) = rhoMat(active);

V = zeros(row,col,2);

F = FEquilibrium(c,eFx,eFy,wF,V,Rho);
F(repmat(~active,1,1,9)) = 0;

% Liquid mass consistent w/ density field
mass = Rho.*fillFrac;
mass(~active) = 0;

M0 = sum(mass,'all');


%% =========================================================
%  7. THERMAL DISTRIBUTIONS
%  =========================================================

G = ThermalEquilibrium(T,V,eT,wT,csT2);
G(repmat(~active,1,1,5)) = 0;


%% =========================================================
%  8. TANK FRAME
%  =========================================================

% Right: +x, Up: +y
% Rotation center @ center of the tank
% TODO tank kinematics
[X,Y] = meshgrid(((1:col)-(col+1)/2)*dx, ((row+1)/2-(1:row))*dx);


%% =========================================================
%  9. DIAGNOSTIC REFERENCE VALUES
%  =========================================================

hLiquid0  = sum(fillFrac,'all')*dx/(col-2);
dTstrat0  = StratificationStrength(T,active,yMat,hLiquid0);

% Boussinesq potential energy (valid while liquid volume is constant)
PE0     = -initRho*g0*beta*sum(T(active).*yMat(active));
PEmixed = -initRho*g0*beta*mean(T(active))*sum(yMat(active));

heat0 = sum(T(active));

Tprof0 = MeanProfile(T,active);

% Rows w/ fewer liquid cells than this are ignored in thickness
minRowCells = 0.5*(col-2);
thick0 = ThermoclineThickness(T,active,DeltaT,dx,minRowCells);

% Histories
tHist = [];  SHist = [];  MIHist = [];  thickHist = [];
uHist = [];  heatHist = [];

params = struct('row',row,'col',col,'fill_level',fill_level, ...
    'omegaF',omegaF,'g0',g0,'beta',beta,'Pr',Pr,'alphaT',alphaT, ...
    'omegaT',omegaT,'strat',start,'motion',motion,'nSteps',nSteps);

fprintf('\n========== SETUP ==========\n');
fprintf('Grid                : %d x %d\n',row,col);
fprintf('Liquid depth        : %.2f\n',fill_level);
fprintf('Liquid mass         : %.8f\n',M0);
fprintf('Liquid / Interface / Gas / Solid cells: %d / %d / %d / %d\n', ...
    nnz(state == LIQUID),nnz(state == INTERFACE), ...
    nnz(state == GAS),nnz(state == SOLID));
fprintf('Viscosity           : %.5f (omegaF = %.3f)\n',viscosity,omegaF);
fprintf('Thermal diffusivity : %.5f (omegaT = %.3f, Pr = %.2f)\n', ...
    alphaT,omegaT,Pr);
fprintf('Diffusion time H^2/alpha : %.0f steps\n',fill_level^2/alphaT);
fprintf('Buoyancy frequency N : %.3e (period %.0f steps)\n', ...
    Nbuoy,2*pi/max(Nbuoy,eps));
fprintf('Sloshing mode 1     : f = %.3e (period %.0f steps)\n', ...
    fSlosh,1/fSlosh);
fprintf('Hydrostatic density : %.5f to %.5f\n', ...
    min(Rho(active)),max(Rho(active)));
fprintf('Thermocline thickness : %.2f\n',thick0);
fprintf('Run name            : %s\n',runName);
fprintf('===========================\n\n');


%% =========================================================
%  10. PLOT INITIALIZATION
%  =========================================================

% Plot coordinates of cell centrer
% matrix rows increase toward -y so plotted data is flipped
xPlot = ((1:col)-1.5)*dx;
yPlot = ((1:row)-1.5)*dx;

xMax = (col-2)*dx;
yMax = (row-2)*dx;

figure('Name','Thermal stratification','Position',[80 80 1350 520]);

tl = tiledlayout(1,3,'TileSpacing','compact','Padding','compact');

% Fluid field
flowPlot = FluidField(fluid_plot_type,V,Rho,active,dx);
flowPlot(~active) = NaN;

axFlow = nexttile;
hFlow  = imagesc(axFlow,xPlot,yPlot,flipud(flowPlot));

axis(axFlow,'equal');
xlim(axFlow,[0 xMax]);
ylim(axFlow,[0 yMax]);
set(axFlow,'YDir','normal','Color','k');
set(hFlow,'AlphaData',flipud(isfinite(flowPlot)));

xlabel(axFlow,'x');
ylabel(axFlow,'y');
title(axFlow,fluid_plot_type);
colorbar(axFlow);
if fluid_plot_type == "vorticity"
    colormap(axFlow,DivergingMap());
else
    colormap(axFlow,jet);
end

% Temperature
Tplot = T;
Tplot(~active) = NaN;

axTemp = nexttile;
hTemp  = imagesc(axTemp,xPlot,yPlot,flipud(Tplot));

axis(axTemp,'equal');
xlim(axTemp,[0 xMax]);
ylim(axTemp,[0 yMax]);
set(axTemp,'YDir','normal','Color','k');
set(hTemp,'AlphaData',flipud(isfinite(Tplot)));

xlabel(axTemp,'x');
ylabel(axTemp,'y');
title(axTemp,'Temperature');
colorbar(axTemp);
colormap(axTemp,hot);
clim(axTemp,[Tcold Thot]);

% Horizontal-mean temperature profile
axProf = nexttile;
hold(axProf,'on');

plot(axProf,Tprof0,yc,'--','Color',[0.5 0.5 0.5],'LineWidth',1);
hProf = plot(axProf,Tprof0,yc,'r-','LineWidth',1.5);

xlim(axProf,[Tcold-0.05*DeltaT, Thot+0.05*DeltaT]);
ylim(axProf,[0 yMax]);
grid(axProf,'on');
box(axProf,'on');

xlabel(axProf,'Mean T');
ylabel(axProf,'y');
title(axProf,'Horizontal-mean profile');
legend(axProf,{'initial','current'},'Location','southeast');


%% =========================================================
%  11. SOLVER
%  =========================================================

t = 0;

while t < nSteps
    % Active cells
    active = (state == LIQUID) | (state == INTERFACE);


    % tank motion
    tank = TankKinematics(motion,t*dt);
    
    [ax,ay,gEffX,gEffY] = TankFrameAcceleration( ...
        X,Y,V, ...
        tank.theta,tank.thetaDot,tank.thetaDDot, ...
        tank.ax,tank.ay,g0);
    
    ax(~active) = 0;
    ay(~active) = 0;
    gEffX(~active) = 0;
    gEffY(~active) = 0;
    
    
    % total body force (+boussinesq buoyancy)
    rhoF = sum(F,3);
    
    rhoSafe = rhoF;
    rhoSafe(~active) = 1;
    
    Fx = rhoF.*ax - initRho*beta*(T-Tref).*gEffX;
    Fy = rhoF.*ay - initRho*beta*(T-Tref).*gEffY;
    
    Fx(~active) = 0;
    Fy(~active) = 0;
    
    
    % macro value
    axMacro = Fx./rhoSafe;
    ayMacro = Fy./rhoSafe;
    
    axMacro(~active) = 0;
    ayMacro(~active) = 0;
    
    [Rho,V] = Macroscopic( ...
        F,active,axMacro,ayMacro,eFx,eFy);


    % fluid collision and streaming
    Feq = FEquilibrium(c,eFx,eFy,wF,V,Rho);

    Fpost = CollisionGuo( ...
        omegaF,F,Feq,V,Fx,Fy,eFx,eFy,wF,c2,active);

    Fstream = StreamOpenTank(eF,solid,Fpost,fluidBC,state,V);


    % thermal collision and streaming
    if enableThermal

        activeOld = active;

        Geq   = ThermalEquilibrium(T,V,eT,wT,csT2);
        Gpost = Collision(omegaT,G,Geq);
        Gpost(repmat(~activeOld,1,1,5)) = 0;

        G = ThermalStreamFS(eT,Gpost,state,thermalBC,wT,V,csT2);
    end


    % free-surface update
    Tstream = sum(G,3);

    [F,state,mass,fillFrac,Rho,V,Tfs,thermalChanged] = ...
        UpdateFreeSurface( ...
        Fstream,Fpost,state,mass,fillFrac, ...
        eF,axMacro,ayMacro,eFx,eFy,wF,c2,kappa,rhoGas,Tstream);

    active = (state == LIQUID) | (state == INTERFACE);


    % thermal state of cells created or removed
    if enableThermal
        born = active & ~activeOld;
        T = sum(G,3);

        % new cells take the mean temperature of their old active neighbours
        w    = double(activeOld);
        Wsum = conv2(w,ones(3),'same');
        
        % reconstruct thermal equilibrium for cells whose liquid mass or interface state changed 
        Gnew = ThermalEquilibrium(Tfs,V,eT,wT,csT2);
    
        % replace distributions only in thermally modified cells
        changedMask = repmat(thermalChanged,1,1,5);
    
        G(changedMask) = Gnew(changedMask);
    
        % remove thermal distributions from gas and solid cells
        inactive = ~active;
        G(repmat(inactive,1,1,5)) = 0;
    
        % reconstruct temperature
        T = sum(G,3);
        T(~active) = Tref;
    
        Gnew = ThermalEquilibrium(T,V,eT,wT,csT2);
        bornMask = repmat(born,1,1,5);
        G(bornMask) = Gnew(bornMask);

        % removed cells carry no thermal distributions
        G(repmat(~active,1,1,5)) = 0;

        T = sum(G,3);
        T(~active) = Tref;

    end %if enableThermal after free surafce update


    % numerical checks 
    if any(~isfinite(F(:)))
        error("Non-finite fluid distribution at t = %d.",t);
    end

    if any(~isfinite(Rho(active)))
        error("Non-finite fluid density at t = %d.",t);
    end

    if any(Rho(active) <= 0)
        bad = active & (Rho <= 0);
        [iBad,jBad] = find(bad,1);

        fprintf('\nNon-positive density at t = %d\n',t);
        fprintf('Cell (%d,%d) | x = %.2f | y = %.2f | state = %d\n', ...
            iBad,jBad,(jBad-1.5)*dx,(row-iBad-0.5)*dx,state(iBad,jBad));
        fprintf('Density = %.6e | mass = %.6e | fill = %.6e\n', ...
            Rho(iBad,jBad),mass(iBad,jBad),fillFrac(iBad,jBad));

        error("Non-positive fluid density.");
    end

    if enableThermal
        Tmin = min(T(active));
        Tmax = max(T(active));

        if Tmin < Tcold - 0.1*DeltaT || Tmax > Thot + 0.1*DeltaT
            error("Temperature left [Tcold,Thot] at t = %d: %.4f to %.4f.", ...
                t,Tmin,Tmax);
        end
    end


    % diagnostics
    if mod(t,printEvery) == 0
        maxSpeed  = max(sqrt(sum(V.^2,3)),[],'all');
        massError = abs(sum(mass,'all') - M0)/max(M0,eps);

        hLiquid = sum(fillFrac,'all')*dx/(col-2);

        dTstrat = StratificationStrength(T,active,yMat,hLiquid);
        S = dTstrat/dTstrat0;

        PE  = -initRho*g0*beta*sum(T(active).*yMat(active));
        den = PEmixed - PE0;

        if abs(den) > 1e-14
            MI = (PE - PE0)/den;
        else
            MI = NaN;
        end

        heatDrift = (sum(T(active)) - heat0)/max(abs(heat0),eps);

        thick = ThermoclineThickness(T,active,DeltaT,dx,minRowCells);

        tHist(end+1)     = t;
        SHist(end+1)     = S;
        MIHist(end+1)    = MI;
        thickHist(end+1) = thick;
        uHist(end+1)     = maxSpeed;
        heatHist(end+1)  = heatDrift;

        fprintf(['t = %d | mass error = %.2e | max speed = %.3e | L/I/G = %d/%d/%d\n'], ...
                 t,massError,maxSpeed, ...
                 nnz(state == LIQUID),nnz(state == INTERFACE), ...
                 nnz(state == GAS));

        fprintf(['     T = [%.4f, %.4f] | S = %.4f | mixing index = %.4f | ' ...
                 'thickness = %.2f | heat drift = %.2e\n'], ...
                 min(T(active)),max(T(active)),S,MI,thick,heatDrift);

        if mod(t,saveEvery) == 0
            save(resultFile,'tHist','SHist','MIHist','thickHist', ...
                'uHist','heatHist','params');
        end

        fprintf('\n');
    end %if t == print (print diagnositcs)


    % plotting
    if mod(t,plotEvery) == 0

        flowPlot = FluidField(fluid_plot_type,V,Rho,active,dx);
        flowPlot(~active) = NaN;

        set(hFlow,'CData',flipud(flowPlot));
        set(hFlow,'AlphaData',flipud(isfinite(flowPlot)));

        % symmetric colour range so that zero vorticity stays white
        if fluid_plot_type == "vorticity"
            mAbs = max(abs(flowPlot),[],'all','omitnan');
            if isfinite(mAbs) && mAbs > 0
                clim(axFlow,[-mAbs mAbs]);
            end
        end
        title(axFlow,sprintf('%s | t = %d',fluid_plot_type,t));

        Tplot = T;
        Tplot(~active) = NaN;

        set(hTemp,'CData',flipud(Tplot));
        set(hTemp,'AlphaData',flipud(isfinite(Tplot)));
        title(axTemp,sprintf('Temperature | t = %d',t));

        set(hProf,'XData',MeanProfile(T,active),'YData',yc);

        drawnow limitrate;
    end %plot

    t = t + 1;
end %while


%% =========================================================
%  12. POST-PROCESSING
%  =========================================================

save(resultFile,'tHist','SHist','MIHist','thickHist', ...
    'uHist','heatHist','params');

% baseline run for comparison (optional)
base = [];

if strlength(baselineName) > 0
    baseFile = char("results_" + baselineName + ".mat");

    if isfile(baseFile)
        base = load(baseFile);
    else
        warning('Baseline file %s not found.',baseFile);
    end
end

figure('Name','Stratification history','Position',[80 80 1350 700]);

tiledlayout(2,3,'TileSpacing','compact','Padding','compact');

PlotHistory(nexttile,tHist,SHist,base,'SHist',runName,baselineName, ...
    'S','Stratification strength (1 = intact)',false);

PlotHistory(nexttile,tHist,thickHist,base,'thickHist',runName,baselineName, ...
    'Thickness','Thermocline thickness',false);

PlotHistory(nexttile,tHist,MIHist,base,'MIHist',runName,baselineName, ...
    'Mixing index','Mixing index (0 = intact, 1 = fully mixed)',false);

PlotHistory(nexttile,tHist,uHist,base,'uHist',runName,baselineName, ...
    'max |u|','Maximum speed',true);

PlotHistory(nexttile,tHist,heatHist,base,'heatHist',runName,baselineName, ...
    'Relative drift','Heat content drift',false);

% Comparison with the baseline
axRatio = nexttile;

if isempty(base)
    axis(axRatio,'off');
    text(axRatio,0.5,0.5,'No baseline loaded','HorizontalAlignment','center');

else
    tc = tHist(tHist <= min(tHist(end),base.tHist(end)));
    n  = numel(tc);

    Sb    = interp1(base.tHist,base.SHist,tc);
    lossV = 1 - SHist(1:n);
    lossB = 1 - Sb;
    valid = lossB > 0.02;

    plot(axRatio,tc(valid),lossV(valid)./lossB(valid),'LineWidth',1.5);
    yline(axRatio,1,'k--');
    grid(axRatio,'on');
    xlabel(axRatio,'t');
    ylabel(axRatio,'Ratio');
    title(axRatio,'Loss of S: run / baseline');

    thickB = interp1(base.tHist,base.thickHist,tc(end));
    MIb    = interp1(base.tHist,base.MIHist,tc(end));

    growthV = thickHist(n) - thickHist(1);
    growthB = thickB - base.thickHist(1);

    fprintf('\n===== COMPARISON WITH "%s" AT t = %d =====\n', ...
        baselineName,tc(end));
    fprintf('Loss of S        : %.4f vs %.4f (ratio %.2f)\n', ...
        lossV(end),lossB(end),SafeRatio(lossV(end),lossB(end),0.02));
    fprintf('Thickness growth : %.2f vs %.2f (ratio %.2f)\n', ...
        growthV,growthB,SafeRatio(growthV,growthB,0.1));
    fprintf('Mixing index     : %.4f vs %.4f (ratio %.2f)\n', ...
        MIHist(n),MIb,SafeRatio(MIHist(n),MIb,0.01));
    fprintf('=========================================\n');
end


%% =========================================================
%  LOCAL FUNCTIONS
%  =========================================================

function tank = TankKinematics(motion,time)
% Tank position, rotation and accelerations at a given time.

tank.theta = motion.theta0;
tank.thetaDot = 0;
tank.thetaDDot = 0;
tank.ax = 0;
tank.ay = 0;

if ~motion.enabled
    return;
end

wX = 2*pi*motion.frequencyX;
wY = 2*pi*motion.frequencyY;
wT = 2*pi*motion.frequencyTheta;

tank.ax = -motion.amplitudeX*wX^2*sin(wX*time);
tank.ay = -motion.amplitudeY*wY^2*sin(wY*time);

tank.theta = motion.theta0 + motion.amplitudeTheta*sin(wT*time);
tank.thetaDot = motion.amplitudeTheta*wT*cos(wT*time);
tank.thetaDDot = -motion.amplitudeTheta*wT^2*sin(wT*time);

end%tank kinematics


function fld = FluidField(kind,V,Rho,active,dx)
% field shown in the fluid plot.

switch kind
    case "speed"
        fld = sqrt(V(:,:,1).^2 + V(:,:,2).^2);

    case "density"
        fld = Rho;

    case "ux"
        fld = V(:,:,1);

    case "uy"
        fld = V(:,:,2);

    case "vorticity"
        fld = Vorticity(V,active,dx);

    otherwise
        error("Unknown fluid plot type.");
end
end%fluid field


function w = Vorticity(V,active,dx)
% Out-of-plane vorticity dv/dx - du/dy by central differences.
% x increases with the column index. y increases UPWARD, which is toward smaller row indices.
% Positive vorticity is counter-clockwise.
% NaN where a neighbour is not liquid

u = V(:,:,1);
v = V(:,:,2);

dvdx = (circshift(v,[0,-1]) - circshift(v,[0,1]))/(2*dx);
dudy = (circshift(u,[1,0])  - circshift(u,[-1,0]))/(2*dx);

w = dvdx - dudy;

ok = active ...
   & circshift(active,[0,1]) & circshift(active,[0,-1]) ...
   & circshift(active,[1,0]) & circshift(active,[-1,0]);

w(~ok) = NaN;

end%vorticity


function cmap = DivergingMap()
% blue - white - red colour map for signed fields.

n = 128;

cmap = [linspace(0,1,n)', linspace(0,1,n)', ones(n,1); ...
        ones(n,1),        linspace(1,0,n)', linspace(1,0,n)'];

end


function p = MeanProfile(T,active)
% Horizontal-mean temperature of each row. NaN where the row has no liquid.

n = sum(active,2);
p = sum(T.*active,2)./max(n,1);
p(n == 0) = NaN;

end


function dT = StratificationStrength(T,active,yMat,hLiquid)
% Mean temperature of the upper 20 % of the liquid minus the lower 20 %.

top = active & (yMat > 0.8*hLiquid);
bot = active & (yMat < 0.2*hLiquid);

dT = mean(T(top)) - mean(T(bot));

end


function th = ThermoclineThickness(T,active,DeltaT,dx,minCells)
% Temperature difference divided by the steepest gradient of the horizontal-mean profile.
% Equals 2*delta for the tanh profile.
% Rows with fewer than minCells liquid cells are ignored.

n = sum(active,2);
p = sum(T.*active,2)./max(n,1);
p(n < minCells) = NaN;

gmax = max(abs(diff(p))/dx,[],'omitnan');

if isempty(gmax) || ~isfinite(gmax) || gmax < 1e-12
    th = NaN;
else
    th = DeltaT/gmax;
end

end


function r = SafeRatio(a,b,thr)
% a/b, or NaN when the denominator is too small to be meaningful.

if abs(b) > thr
    r = a/b;
else
    r = NaN;
end

end


function PlotHistory(ax,t,y,base,field,runName,baselineName,ylab,ttl,logy)
% Plot one history, with the baseline run as a dashed grey line.

hold(ax,'on');

if ~isempty(base)
    plot(ax,base.tHist,base.(field),'--','Color',[0.5 0.5 0.5], ...
        'LineWidth',1.5);
end

plot(ax,t,y,'LineWidth',1.5);

if logy
    set(ax,'YScale','log');
end

grid(ax,'on');
xlabel(ax,'t');
ylabel(ax,ylab);
title(ax,ttl);

if ~isempty(base)
    legend(ax,{char(baselineName),char(runName)},'Location','best');
end

end