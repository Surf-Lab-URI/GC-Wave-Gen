clear
clc
% close all

LONG = '/media/surflab/LC_Working24/LC/FabMarcNovDec2014/data/Longitudinal/PIVdt10ms_IRlas1_8hz/';
expDirs=dir(LONG); % Find all the experiment directories. 
expDirs=expDirs(3:end-1); %Exclude . and .. dirs as well as the results dir.

ii = 4;

exp_name=expDirs(ii).name;

%% Set up results files
load_path = [LONG exp_name]
files=dir([load_path '/PIVRaw/PIV/*.mat']);
PIVSample = load([files(1).folder, '/', files(1).name]);
runResultsDir = [load_path '/Results_Surflab/'];
runResultsfname = [runResultsDir exp_name '_results.mat'];

overwriteRunResults = false;

if ~isfolder(runResultsDir)
    mkdir(runResultsDir)
end

% Create results file for all experiments. If it already exists, save the old
% version as a new file with the creation data in the name. Overwrite the
% original with the new output file.
resultsfname = [LONG, 'Results_Surflab/results.mat'];
if ~isfile(resultsfname)
    save(resultsfname,'-v7.3')
else
    dirResultsFName = dir(resultsfname);
    ResultsfnameDate = datetime(dirResultsFName.date);
    ResultsfnameDate.Format = 'yyyy-MM-dd_HHmmss';

    copyfile(resultsfname,[LONG, 'Results_Surflab/results_' char(ResultsfnameDate) '.mat'])
end
matCamp = matfile(resultsfname,'Writable',true);

% Check if run results file exists. If it doesn't, create it. If it does,
% open it but save a copy first just in case something bad happens.
if ~isfile(runResultsfname) || overwriteRunResults
    save(runResultsfname,'-v7.3');
else
    dirRunResultsFName = dir(runResultsfname);
    runResultsfnameDate = datetime(dirRunResultsFName.date);
    runResultsfnameDate.Format = 'yyyy-MM-dd_HHmmss';

    copyfile(runResultsfname,[runResultsDir exp_name '_results_' char(runResultsfnameDate) '.mat'])
end

matRun = matfile(runResultsfname,'Writable', true);

Surfs = matRun.Surfs;

%% Get surface velocity

IRDir = dir([LONG exp_name '/IRMat/']);
IRDir = IRDir(3:end-1);
IRPath = IRDir(1);
load([IRPath.folder,'/',IRPath.name],'IR');
IRSample = IR;
IRfps = 1/(0.1389/6);

% Results arrays
usurfpxComp    = nan(length(IRDir)-1,1);  % Selected technique's result (px/frame)
usurfpx0   = nan(length(IRDir)-1,1);  % TMVTech 0 result for every frame (px/frame)
usurfpx1   = nan(length(IRDir)-1,1);  % TMVTech 1 result for every frame (px/frame)
TMVTech    = nan(length(IRDir)-1,1);  % Which technique the gate selected (0 or 1)
corrmax0   = nan(length(IRDir)-1,1);  % Peak correlation for TMVTech 0 (weighted avg)
corrmax1   = nan(length(IRDir)-1,1);  % Peak correlation for TMVTech 1
Ndots_used = nan(length(IRDir)-1,1);  % Number of dots that passed threshold

% Parameters
Ndots = 8;
dot_spacing_px = 47.29;
x_dot1 = 44;
T_threshold = 20.75;
corr_threshold = 0.5;  % Minimum peak correlation to accept a dot's measurement

cols = {nan;        %1
        [8,7];      %2
        [6,5,4];    %3
        [3,2];      %4
        [1,1,2];    %5 Start of second row
        [3,4,5];    %6
        [6,7];      %7
        [8]         %8
        };
rows = {nan;        %1
        [1,1];      %2
        [1,1,1];    %3
        [1,1];      %4
        [1,2,2];    %5 Start of second row
        [2,2,2];    %6
        [2,2];      %7
        [2]         %8
        };
rowidxs = [95 200;  % row 1
           30 110]; % row 2

% Change parfor to for when debugging with figures
parfor i = 1:1500%:900%410%1:1200
    iA = i;
    iB = iA+1;
    IRPathA = IRDir(iA);
    IRPathB = IRDir(iB);
    
    IRA = load([IRPathA.folder,'/',IRPathA.name],'IR');
    IRA = IRA.IR;
    IRB = load([IRPathB.folder,'/',IRPathB.name],'IR');
    IRB = IRB.IR;
    
    % figure(4)
    % hold off
    % imagesc(IRA.img,[19.5,20.75])
    % 
    % figure(5)
    % hold off
    % imagesc(IRB.img,[19.5,20.75])
    % pause
    
    % =====================================================================
    % TMVTech 0: dot-based cross-correlation on clipped temperature images
    % =====================================================================
    Tmax = 23;
    Tmin = 19.5;
    IRimAClip = IRA.img;
    % IRimAClip(IRimAClip > Tmax) = Tmax;
    IRimBClip = IRB.img;
    % IRimBClip(IRimBClip > Tmax) = Tmax;
    % IRimAClip(IRimAClip < Tmin) = Tmin;
    % IRimBClip(IRimBClip < Tmin) = Tmin;
    
    h = size(IRimAClip,1);
    
    weighted_sum_mmax = 0;
    sum_weights = 0;
    n_dots_ok = 0;



    imod = mod(i,24)
    if imod > 1 && imod < 9
        
        for k = 1:length(cols{imod})
            n = cols{imod}(k);
            col_start = round(x_dot1 + (n-1)*dot_spacing_px);
            col_end   = round(x_dot1 + n*dot_spacing_px);
            rowidx = rowidxs(rows{imod}(k),:);
            IRimAStrip = IRimAClip(rowidx(1):rowidx(2), col_start:col_end);
            IRimBStrip = IRimBClip(rowidx(1):rowidx(2), col_start:col_end);
            
            if max(IRimAStrip,[],'all') > T_threshold && max(IRimBStrip,[],'all') > T_threshold
                Nm = round(h/12) + 1;             % include m=0
                corr = zeros(1, Nm);
                m_vals = 0:(Nm-1);
                for k = 1:Nm
                    m = m_vals(k);
                    if m == 0
                        A = IRimAStrip;
                        B = IRimBStrip;
                    else
                        A = IRimAStrip(1:(end-m),:);
                        B = IRimBStrip((m+1):end,:);
                    end
                    A = A - mean(A(:));
                    B = B - mean(B(:));
                    corr(k) = sum(A.*B, "all") / (norm(A(:)) * norm(B(:)));
                end
                [cmax, kmax] = max(corr);
                
                if cmax > corr_threshold
                    kmax_sub = subpixel_peak(corr, kmax);
                    mmax_sub = kmax_sub - 1;      % convert index -> shift
                    weighted_sum_mmax = weighted_sum_mmax + cmax * mmax_sub;
                    sum_weights = sum_weights + cmax;
                    n_dots_ok = n_dots_ok + 1;
                    
                    % figure(1) 
                    % hold off
                    % imagesc(IRimAStrip,[Tmin,Tmax])
                    % daspect([1,1,1])
                    % 
                    % figure(2)
                    % hold off
                    % imagesc(IRimBStrip,[Tmin,Tmax])
                    % daspect([1,1,1])
                    % 
                    % figure(3)
                    % plot(m_vals, corr)
                    % 
                    % mmax_sub
                    % pause
                end
            end
        end
    end
    
    if sum_weights > 0
        dots_present = true;

        mmax0 = weighted_sum_mmax / sum_weights;
        cmax0 = sum_weights / n_dots_ok;

        % Plot displaced image pair for debugging
        % figure(4)
        % hold off
        % imagesc(IRA.img(1:(end-round(mmax0)),:),[19.5,21])
        % 
        % figure(5)
        % hold off
        % imagesc(IRB.img((1+round(mmax0)):end,:),[19.5,21])
        % pause
    else
        dots_present = false;
        mmax0 = nan;
        cmax0 = nan;
    end


    % =====================================================================
    % TMVTech 1: filtered full-image cross-correlation (always compute)
    % =====================================================================
    IRimAFilt = -ExternalForceImage2D(IRA.img(1:end,:), 0, 1, 0, 6);
    IRimBFilt = -ExternalForceImage2D(IRB.img(1:end,:), 0, 1, 0, 6);
    
    h1 = size(IRimAFilt,1);
    Nm = round(h1/12) + 1;
    corr = zeros(1, Nm);
    m_vals = 0:(Nm-1);
    for k = 1:Nm
        m = m_vals(k);
        if m == 0
            A = IRimAFilt;
            B = IRimBFilt;
        else
            A = IRimAFilt(1:(end-m),:);
            B = IRimBFilt((m+1):end,:);
        end
        A = A - mean(A(:));
        B = B - mean(B(:));
        corr(k) = sum(A.*B, "all") / (norm(A(:)) * norm(B(:)));
    end
    [cmax1, kmax] = max(corr);
    kmax_sub = subpixel_peak(corr, kmax);
    mmax1 = kmax_sub - 1;                     % convert index -> shift
    
    % figure(1)
    % hold off
    % imagesc(IRimAFilt)
    % daspect([1,1,1])
    % 
    % figure(2)
    % hold off
    % imagesc(IRimBFilt)
    % daspect([1,1,1])
    % 
    % figure(3)
    % plot(m_vals, corr)
    
    % =====================================================================
    % Store both results plus the gate decision
    % =====================================================================
    usurfpx0(i)   = mmax0;
    usurfpx1(i)   = mmax1;
    corrmax0(i)   = cmax0;
    corrmax1(i)   = cmax1;
    Ndots_used(i) = n_dots_ok;
    
    if dots_present
        TMVTech(i) = 0;
        usurfpxComp(i) = mmax0;
    else
        TMVTech(i) = 1;
        usurfpxComp(i) = mmax1;
    end
end

% Convert from px/frame to physical velocity units
usurfComp  = usurfpxComp  * IRfps * IRSample.DX;
usurf0 = usurfpx0 * IRfps * IRSample.DX;
usurf1 = usurfpx1 * IRfps * IRSample.DX;


function m_sub = subpixel_peak(corr, k_int)
% Parabolic fit through three points around the peak for sub-pixel accuracy.
% Returns the sub-pixel-refined *index* into corr (still 1-based); the
% caller is responsible for converting index -> shift if needed.
    if k_int <= 1 || k_int >= length(corr)
        m_sub = k_int;
        return
    end
    y1 = corr(k_int - 1);
    y2 = corr(k_int);
    y3 = corr(k_int + 1);
    denom = (y1 - 2*y2 + y3);
    if denom == 0
        m_sub = k_int;
    else
        delta = 0.5 * (y1 - y3) / denom;
        m_sub = k_int + delta;
    end
end

%% Finding Laminar Velocity Profile
t = (1:length(usurfComp))/IRfps;
usurffilt = interp1(t(isfinite(usurf0)),usurf0(isfinite(usurf0)),t,'linear');
usurffilt = movmean(usurffilt,40,'omitmissing');
[lms, plms] = islocalmax(usurffilt,'MinProminence',0.04);
ilms = find(lms);
ImaxSurfVel = ilms(1);
maxSurfVel = usurffilt(ImaxSurfVel);
% [maxSurfVel, ImaxSurfVel] = max(movmean(usurf0,40,'omitmissing'));
maxSurfVel
disp("t at maxsurfvel (s): " + t(ImaxSurfVel))
[linStartSurfVel, IlinStartSurfVel] = min(abs(usurffilt(1:ImaxSurfVel) - maxSurfVel*0.1));
[linEndSurfVel, IlinEndSurfVel] = min(abs(usurffilt(1:ImaxSurfVel) - maxSurfVel*0.9));

surfVelFitMask = false(size(usurf0));
surfVelFitMask(IlinStartSurfVel:IlinEndSurfVel) = true;
% surfVelFitMask = surfVelFitMask & isfinite(usurf0);
t_lf = t(surfVelFitMask);

surfVelFit = polyfit(t_lf,usurffilt(surfVelFitMask),1);
A = surfVelFit(1);
uSurfVelFit = polyval(surfVelFit,t_lf);


D_msv98 = NaN(length(t_lf),1); % shear layer depth given by Melville,Shear,Veron 1998 for a linearly increasing surface velocity
t_0 = -surfVelFit(2)/A;
nu_w = 1.004e-6; % kinematic viscosity of water (m^2/s)
surfsPIVmean = round(mean(Surfs.surfsPIV(1:20,:),'all'));
numzs_PIV = size(PIVSample.imgPiv,1);
numzs_msv98 = numzs_PIV-surfsPIVmean+1;
z_msv98 = -(numzs_msv98-1)*Surfs.dx:Surfs.dx:0;
U_msv98 = nan(length(t_lf),length(z_msv98));
U_msv98PIV = nan(length(t_lf),numzs_PIV);
for n = 1:length(t_lf)
    t_rel = t_lf(n)-t_0;
    et_num = -z_msv98./(2*(nu_w*t_rel)^0.5);
    U_msv98(n,:) = A*t_rel*((1+2*et_num.^2).*erfc(et_num)-2/(pi^0.5).*et_num.*exp(-et_num.^2));
    U_msv98PIV(n,surfsPIVmean:end) = flip(U_msv98(n,:));

    syms z
    et = -z/(2*(nu_w*t_rel)^0.5);
    D_msv98(n) = vpasolve(0.1 == ((1+2*et^2)*erfc(et)-2/(pi^0.5)*et*exp(-et^2)),z);
end


%% Plotting Results
co = colororder('gem');
numTiles = 1;

figure(5)
hold off
tlay = tiledlayout(numTiles,1);
tileNum = 1;
ax1_1 = axes(tlay)
ax1_1.Layout.Tile = tileNum;
ax1_1.XAxisLocation = 'bottom';

p1_a = plot(ax1_1,t,usurf0,'>','Color',co(1,:),'MarkerFaceColor',co(1,:),'MarkerSize',5,'DisplayName','Fresh Dots');
hold on
p1_b = plot(ax1_1,t,usurffilt,'Color',co(1,:),'LineWidth',3,'DisplayName','Fresh Dots, filtered');
s = sprintf("Linear Fit ($dU_{surf}/dt = %.2f\\ \\mathrm{cm/s^2}$)",100*surfVelFit(1));
p1_c = plot(ax1_1,t_lf,uSurfVelFit,'--','Color',co(1,:),'LineWidth',3,'DisplayName',s);
p1_d = plot(ax1_1,t,usurf1,'.','Color',co(2,:),'MarkerSize',15,'DisplayName','Full-image Edge XC');
p1_e = plot(ax1_1,t,movmean(usurf1,40),'Color',co(2,:),'LineWidth',3,'DisplayName','Full-image Edge XC, filtered');
set(gca,'FontSize',32,'TickLabelInterpreter','latex','XLim',[0,t(1500)],'YLim',[0,0.25])
xlabel('time (s)','Interpreter','latex')
ylabel('$U_{surf}$ (m/s)', 'Interpreter','latex')

s = strrep(exp_name,'_','\_');
title([s,' TMV'],'Interpreter','latex')
hold off

ax1_2 = axes(tlay);
hold on
ax1_2.YColor = co(4,:);
ax1_2.Color = 'none';
ax1_2.Box = 'off';
ax1_2.Layout.Tile = tileNum;
ax1_2.YAxisLocation = 'right';
p1_f = plot(ax1_2,t_lf,D_msv98*100,'--','LineWidth',3,'Color',co(4,:),'DisplayName','Shear Layer Depth: Melville, Shear, Veron (1998)');
set(ax1_2,'FontSize',32,'TickLabelInterpreter','latex','XLim',[0,t(1500)],'YLim',[-1,0])
ylabel(ax1_2,'Shear Layer Depth (cm)','Interpreter','latex')
linkaxes([ax1_1,ax1_2],'x')

legend([p1_a, p1_b, p1_c, p1_d, p1_e, p1_f],'Interpreter','latex','Location','southeast')

figure(6)
plot(usurf0, usurf1, '.')
hold on
plot(xlim, xlim, 'k--')  % 1:1 line
xlabel('TMVTech 0 velocity (m/s)')
ylabel('TMVTech 1 velocity (m/s)')
axis equal

%% Prepare Results
USurf = struct();
USurf.usurfComp = usurfComp;
USurf.usurf0 = usurf0;
USurf.usurffilt = usurffilt;
USurf.usurf1 = usurf1;
USurf.IRfps = IRfps;
USurf.IRDir = IRDir;
USurf.IRDX = IRSample.DX;
USurf.t = t;
USurf.t_lf = t_lf;
USurf.t_msv98 = t_lf;
USurf.t_0 = t_0;
USurf.surfVelFit = surfVelFit;
USurf.surfVelFitMask = surfVelFitMask;
USurf.maxSurfVel = maxSurfVel;
USurf.uSurfVelFit = uSurfVelFit;
USurf.IlinStartSurfVel = IlinStartSurfVel;
USurf.IlinEndSurfVel = IlinEndSurfVel;
USurf.ImaxSurfVel = ImaxSurfVel;
USurf.corr_threshold = corr_threshold;
USurf.U_msv98 = U_msv98;
USurf.z_msv98 = z_msv98;
USurf.A = A;
USurf.nu_w = nu_w; %kinematic viscosity
USurf.corrmax0 = corrmax0;
USurf.corrmax1 = corrmax1;
USurf.usurfpx0 = usurfpx0;
USurf.usurfpx1 = usurfpx1;
USurf.TMVTech = TMVTech;
USurf.Ndots_used = Ndots_used;
USurf.cols = cols;
USurf.rows = rows;
USurf.rowidxs = rowidxs;
USurf.x_dot1 = x_dot1;


% We have U_msv98 at all t_lf, but now we want to save U_msv98 into the
% Surfs struct at all Surfs.t within the range of t_lf(1) to t_lf(end). We
% would like to also save a list of IR_idx which are the indices of the
% timesteps in the IR timeseries that correspond to each surface image.

Surfs.IR_idx = nan(length(Surfs.t),1);
Surfs.U_msv98 = nan(length(Surfs.t),length(z_msv98));
Surfs.z_msv98 = z_msv98;
% Surfs.x_eta = (0:(size(Surfs.eta,2)-1))*Surfs.dx;
% Surfs.eta = -Surfs.eta;
for j = 1:length(Surfs.t)
    Surft = Surfs.t(j);
    [~,idx] = min(abs(USurf.t-Surft));
    Surfs.IR_idx(j) = idx;
    if Surft >= t_lf(1) && Surft<= t_lf(end)
        [~,idx_lf] = min(abs(t_lf-Surft));
        Surfs.U_msv98(j,:) = U_msv98(idx_lf,:);
    end
end

PIV = struct();
PIV.t = Surfs.t(1:2:end);
PIV.IR_idx = nan(length(PIV.t),1);
PIV.U_msv98 = nan(length(PIV.t),length(z_msv98));
PIV.U_msv98PIV = nan(length(PIV.t),numzs_PIV);
PIV.z_msv98 = z_msv98;
PIV.pairNum = 0:(length(PIV.t)-1);
PIV.dx = Surfs.dx;

for j = 1:length(PIV.t)
    PIVt = PIV.t(j);
    [~,idx] = min(abs(USurf.t-PIVt));
    PIV.IR_idx(j) = idx;

    if PIVt >= t_lf(1) && PIVt<= t_lf(end)
        [~,idx_lf] = min(abs(t_lf-PIVt));
        PIV.U_msv98(j,:) = U_msv98(idx_lf,:);
        PIV.U_msv98PIV(j,:) = U_msv98PIV(idx_lf,:);
    end
end
%% Save to run results file
matRun.USurf = USurf;
matRun.Surfs = Surfs;
matRun.PIV = PIV;
%% Save surface velocities to campaign results file
matCampVars = who(matCamp);
exps = cell(length(expDirs),1);
exps{ii} = struct();
if ~ismember('exps',matCampVars)
    matCamp.exps = cell(length(expDirs),1);
elseif ~iscell(matCamp.exps)
    matCamp.exps = cell(length(expDirs),1);
else
    exps = matCamp.exps;
end

exps{ii}.USurf = USurf;
exps{ii}.Surfs = Surfs;
exps{ii}.PIV = PIV;
matCamp.exps = exps;