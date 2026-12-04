clear
clc
close all

LONG = '/media/surflab/LC_Working24/LC/FabMarcNovDec2014/data/Longitudinal/PIVdt10ms_IRlas1_8hz/';

resultsfname = [LONG, 'Results_Surflab/results.mat'];
load(resultsfname,"exps")

%% Calculate surface stats and plot surface variance for one experiment
ii = 1;
% 5 is pretty good
% 9 has a location where the temp and surface jump together
exp_name = exps{ii}.exp_name
Exp = exps{ii};
Surfs = Exp.Surfs;
USurf = Exp.USurf;
eta = Surfs.eta-mean(Surfs.eta(1:20,:),1);
surfs = Surfs.surfs; 
x_eta = (0:(size(eta,2)-1))*Surfs.dx;
dx = Surfs.dx;
dt_pair = Surfs.dt_pair;
t_eta = Surfs.t;
nP = exps{ii}.number_of_pair;
mean(eta,'all')
mean(eta(1:20),"all")
mean(surfs*dx,'all')
mean(surfs(1:20,:)*dx,'all')
eta_var = sum((eta-mean(eta,2)).^2,2)/(size(eta,2)-1);
eta_x = diff(eta/Surfs.dx,1,2);
eta_x_var = sum((eta_x-mean(eta_x,2)).^2,2)/(size(eta_x,2)-1);

eta_x_var(eta_var > 100e-6) = nan;
eta_x_var = smoothn(eta_x_var, 1e-9,'robust');
eta_var(eta_var > 100e-6) = nan;
eta_var = smoothn(eta_var, 1e-1,'robust');

trange = [10,40];

figure(1)
plot(t_eta, eta_var)
set(gca, 'YLim',[0,2.5e-7],'XLim',trange)

%% FIND PHASE SPEED: using cross-correlation method

phaseSpeed = nan(Exp.number_of_pair,1);
P_threshold = 0.0004;

for i = 1:Exp.number_of_pair
    fa = (i-1)*2 + 1;
    fb = (i-1)*2 + 2;
    etaa = eta(fa,:);
    etab = eta(fb,:);
    [~,P] = islocalmin(etaa);
    if max(P) > P_threshold
        [r,lags] = xcorr(etaa,etab);
        [~,iMaxR] = max(r);
        lag = lags(iMaxR);
        PS = -lag*Surfs.dx/Surfs.dt_pair;
        phaseSpeed(i) = PS;
        % figure(4)
        % hold off
        % plot(((lag+1):(length(etab) + lag))*Surfs.dx, -etab)
        % hold on
        % daspect([1,1,1])
        % plot((1:length(etab))*Surfs.dx,-etaa)
        % ylim([-5e-3,5e-3])
        % pause
    end

end

%% Synopsis Plots
showPairNum = true;
% Exponential fit to find growth rate
tfit_i = 14;
tfit_f = 17.5;

ir = [0,0];
[~,i] = min(abs(Surfs.t-tfit_i));
ir(1) = i;
[~,i] = min(abs(Surfs.t-tfit_f)); 
ir(2) = i;

eta_var_fit = fit(Surfs.t(ir(1):ir(2)),eta_var(ir(1):ir(2)),'exp1');

% Set up color pallet
co = colororder('gem');
co(6,:) = [0.15 0.15 0.8];
co(5,:) = [0.1 0.4 0.3];

% Set up figure and tiled layout
figure(4)
hold off
numTiles = 2;
tlay = tiledlayout(numTiles,1);

% First Tile: eta_var and eta_x_var
tileNum = 1;
ax1_1 = axes(tlay);
ax1_1.Layout.Tile = tileNum;
ax1_1.XAxisLocation = 'bottom';

% eta_var
p1_1 = plot(ax1_1,Surfs.t,eta_var,'LineWidth',3, 'Color', co(1,:));
hold on
ax1_1.YColor = co(1,:);
ylabel('$\mathrm{Var}[\eta]\ \mathrm{(m^2)}$','Interpreter','latex')
set(ax1_1,'FontSize',18)
set(ax1_1,'TickLabelInterpreter','latex')
set(ax1_1, 'YLim',[0,2.5e-7],'XLim',trange)
ax1_1.Box = 'off';
ax1_title = ['ExpLCL\_',exp_name(8),'\_',exp_name(end-1:end)];
title(ax1_title,'Interpreter','latex')

% First Plot: fit line
s = sprintf('Points %.2f s to %.2f s',tfit_i,tfit_f);
p1_3 = plot(ax1_1,Surfs.t(ir(1):ir(2)),eta_var(ir(1):ir(2)),'.k', 'MarkerSize',15,'DisplayName',s);
fit_line_t = (Surfs.t(ir(1)):0.01:Surfs.t(ir(2)))';
fit_line = eta_var_fit.a.*exp(fit_line_t.*eta_var_fit.b);
s = sprintf('Fit %.2f s to %.2f s, Growth Rate %.2f 1/s',tfit_i,tfit_f,eta_var_fit.b);
p1_4 = plot(ax1_1,fit_line_t, fit_line, '-r', 'LineWidth',3,'DisplayName',s);
hold off

% eta_x_var
ax1_2 = axes(tlay);
hold on
ax1_2.YColor = co(2,:);
ax1_2.Color = 'none';
ax1_2.Box = 'off';
ax1_2.Layout.Tile = tileNum;
ax1_2.YAxisLocation = 'right';
p1_2 = plot(ax1_2,Surfs.t,eta_x_var,'LineWidth',3,'Color',co(2,:));
set(ax1_2,'FontSize',18)
if showPairNum
    tickint = 10;
    xticks(ax1_2,Surfs.t(1:tickint:end))
    xticklabels(ax1_2,Surfs.pairNum(1:tickint:end))
    tempyl = ylim;
    xlabel(ax1_2,'PairNum','Position',[trange(2) - (trange(2)-trange(1))*0.015,tempyl(2)*1.07],'Interpreter','latex')
end
ylabel(ax1_2,'$\mathrm{Var}[\eta_x]$','Interpreter','latex')
ax1_2.XAxisLocation = 'top';
ax1_2.XAxis.FontSize = 6;
ax1_2.XAxis.Color = [0.5,0.5,0.5];
set(ax1_2,'TickLabelInterpreter','latex')
set(ax1_2, 'YLim',[0,0.05],'XLim',trange)
legend(ax1_1,[p1_3,p1_4],'Interpreter','latex','Location','northwest')

hold off

% Tile 2: Surface Velocity
tileNum = tileNum + 1;

% Detect initial surface acceleration
usurf = USurf.usurffilt;
[TF,~] = islocalmin(abs(usurf - 0.16),MinProminence=1e-2);
iTF = find(TF);
ImaxSurfVel = round((iTF(1)+iTF(2))/2);
maxSurfVel = usurf(ImaxSurfVel);
% figure
% plot(usurf)
% hold on
% plot(iTF,usurf(iTF),'*')
disp("t at maxsurfvel (s): " + USurf.t(ImaxSurfVel))
[linStartSurfVel, IlinStartSurfVel] = min(abs(usurf(1:ImaxSurfVel) - maxSurfVel*0.1));

usurfFitMask = false(size(usurf));
usurfFitMask(IlinStartSurfVel:ImaxSurfVel) = true;
usurfFitMask = usurfFitMask & isfinite(usurf);
t_lf = USurf.t(usurfFitMask);
surfVelFit = polyfit(t_lf,usurf(usurfFitMask),1);
A = surfVelFit(1);
ySurfVelFit = polyval(surfVelFit,t_lf);
D_msv98 = NaN(length(t_lf),1); % shear layer depth given by Melville,Shear,Veron 1998 for a linearly increasing surface velocity
t_0 = -surfVelFit(2)/A;
nu_w = 1e-6; %m^/s
for n = 1:length(t_lf)
    t_rel = t_lf(n)-t_0;
    syms z
    et = -z/(2*(nu_w*t_rel)^0.5);
    D_msv98(n) = vpasolve(0.1 == ((1+2*et^2)*erfc(et)-2/(pi^0.5)*et*exp(-et^2)),z);
end

% Surface velocity plotting
ax2_1 = axes(tlay);
hold on
ax2_1.Layout.Tile = tileNum;
ax2_1.Box = 'off';
p2_2 = plot(ax2_1,USurf.t,usurf*100,'-','LineWidth',3,'Color',co(4,:),'DisplayName','Automated $U_{surf}$');
s = sprintf("Linear Fit ($dU_{surf}/dt = %.2f\\ \\mathrm{cm/s^2}$)",100*surfVelFit(1));
p2_3 = plot(ax2_1,t_lf,ySurfVelFit*100,'--','LineWidth',3,'Color',co(4,:),'DisplayName',s);

% Phase speed plotting
p2_7 = plot(ax2_1,Exp.PIV.t, phaseSpeed*100,':','LineWidth',3,'Color',co(4,:),'DisplayName','Cross-correlation $c_p$')
ylim([0,35])
set(ax2_1,'FontSize',18)
set(ax2_1,'TickLabelInterpreter','latex')
set(ax2_1,'XLim',trange)
ylabel(ax2_1,'$c_p,\ U_{surf}$ (cm/s)','Interpreter','latex')
ax2_1.YColor = co(4,:);
xlabel(ax2_1,'Time (s)','Interpreter','latex')
legend([p2_3],'Interpreter','latex','Location','northwest')

% pair number labels
if showPairNum
    ax2_2 = axes(tlay);
    ax2_2.Layout.Tile = tileNum;
    ax2_2.Color = 'none';
    ax2_2.YAxis.Visible = 'off';
    hold on
    xticks(ax2_2,Surfs.t(1:tickint:end))
    xticklabels(ax2_2,Surfs.pairNum(1:tickint:end))
    set(ax2_2,'XLim',trange)
    ax2_2.XAxisLocation = 'top';
    ax2_2.XAxis.FontSize = 6;
    ax2_2.XAxis.Color = [0.5,0.5,0.5];
    set(ax2_2,'TickLabelInterpreter','latex')
    hold off
end

if showPairNum
    linkaxes([ax1_1,ax1_2, ax2_1, ax2_2],'x')
else
    linkaxes([ax1_1,ax1_2, ax2_1],'x')
end

%% Plot Wavenumber Spectrum
nX = size(eta,2);
dk0 = 2*pi/(nX*Surfs.dx); % native bin size: 2*pi over the length of the observation window

% Wavenumber bin size (m^-1). [] uses the native bin size dk0.
%   dk_bin < dk0: eta is zero-padded before the FFT. This samples the spectrum
%                 on a finer grid but does NOT add resolution, which stays dk0;
%                 neighbouring bins are then correlated.
%   dk_bin > dk0: FFT bins are averaged in groups (band averaging), which
%                 smooths the spectrum at the cost of resolution. A whole
%                 multiple such as 3*dk0 averages native bins directly;
%                 otherwise eta is first zero-padded to a grid that divides dk_bin.
% The FFT length is an integer, so the bin size actually used can differ from
% dk_bin by a few parts in 10^4. It is printed below.
dk_bin = [];

% Taper eta with a Hann window before the FFT (true/false).
%   The FFT treats eta as one period of a repeating signal, so mismatched ends
%   act as a step that leaks power to all wavenumbers, falling off as 1/k^2.
%   (In ExpLCL_1_03 at 22-30 s that is a few % of the power below 500 m^-1 but
%   nearly all of it above ~2000 m^-1.) Native bins see the step
%   eta(1)-eta(end); the zero-padded points between them see eta(1)+eta(end)
%   instead, so without the taper zero-padding changes the leakage from row to
%   row. The taper takes both ends to zero, which removes the step and makes
%   zero-padding harmless, at the cost of widening the resolution to about
%   1.5*dk0 (little loss when dk_bin > dk0). false gives the untapered spectrum.
taper = true;

% Moving mean of the spectra in time: window length in seconds, [] for none.
%   Each plotted spectrum is the mean of the spectra of all frames within
%   +-t_avg/2 of it, which reduces the frame-to-frame noise at the cost of time
%   resolution. The spectra are averaged, not eta: averaging eta in time would
%   cancel propagating waves. Frames are unevenly spaced (frames a and b of a
%   pair are 0.01 s apart, pairs are ~0.139 s apart), so the window is set by
%   the frame times rather than a number of frames. Frames a and b of one pair
%   show nearly the same surface, so the noise only drops once the window spans
%   several pairs. Near the start and end of the record the window is cut
%   short, so fewer frames are averaged there.
t_avg = 0.3;

if isempty(dk_bin)
    nAvg = 1;   % FFT bins averaged into each plotted bin
    nFFT = nX;  % FFT length; nFFT > nX means zero-padding
else
    assert(dk_bin > 0, 'dk_bin must be positive, or [] for the native bin size')
    nAvg = max(1, ceil(dk_bin/dk0 - 1e-6));
    nFFT = round(nAvg*2*pi/(dk_bin*Surfs.dx)); % always >= nX, so no data is cut off
end
dk_fft = 2*pi/(nFFT*Surfs.dx); % FFT bin size
dk = nAvg*dk_fft;              % plotted bin size
fprintf('Wavenumber bins: dk = %.4g m^-1 (native %.4g m^-1; FFT length %d, %d FFT bin(s) per plotted bin); taper %s\n', ...
    dk, dk0, nFFT, nAvg, mat2str(taper))

if taper
    w = 0.5 - 0.5*cos(2*pi*(0:nX-1)/(nX-1)); % Hann window, exactly zero at both ends
else
    w = ones(1,nX);
end
% Remove the window-weighted mean, so the tapered record has zero mean and no
% leftover mean leaks into the lowest bins, then taper. With no taper this is
% the plain mean.
eta_w = (eta - sum(eta.*w,2)/sum(w)).*w;
kspec_mag = abs(fft(eta_w,nFFT,2));

%Calculate contribution to total variance by each wavenumber, normalized by wavenumber bandwidth
%Sum of kspec_vareta_n*(k step size) = kspec_vareta_n*(2*pi/nFFT/Surfs.dx) over all nFFT
%bins is equal to the total variance. Divide by the number of data points (nX-1),
%not nFFT: that is what keeps the sum equal to the variance when eta is zero-padded.
%Dividing by mean(w.^2) restores the power the taper removes. With the taper the
%sum is then a variance weighted towards the middle of the record, which equals
%Var[eta] only where eta is statistically uniform along x. Where much of the
%variance is a tilt across the window it comes out lower: in ExpLCL_1_03 the
%median is 0.97 of Var[eta] for 22-30 s (tilt ~1% of the variance) but 0.40-0.50
%before and after (tilt a median 30% of the variance over the whole run).
kspec_vareta_n = kspec_mag.^2/(nX-1)*Surfs.dx/(2*pi)/mean(w.^2);

% Keep 0 <= k <= Nyquist (the rest of the FFT holds the negative wavenumbers),
% then average groups of nAvg FFT bins. Averaging a density keeps sum*dk the same.
nBins = floor((floor(nFFT/2)+1)/nAvg);
kspec_vareta_k = reshape(kspec_vareta_n(:,1:nBins*nAvg),size(eta,1),nAvg,nBins);
kspec_vareta_k = reshape(mean(kspec_vareta_k,2),size(eta,1),nBins);
k_bin = mean(reshape((0:nBins*nAvg-1)*dk_fft,nAvg,nBins),1); % bin centres

% Moving mean in time over the window [t - t_avg/2, t + t_avg/2], ends included
if isempty(t_avg)
    kspec_vareta_kt = kspec_vareta_k;
else
    assert(t_avg > 0, 't_avg must be positive, or [] for no time averaging')
    kspec_vareta_kt = movmean(kspec_vareta_k,[t_avg/2,t_avg/2],1,'SamplePoints',Surfs.t);
    nFramesAvg = movsum(ones(size(Surfs.t)),[t_avg/2,t_avg/2],'SamplePoints',Surfs.t);
    fprintf('Time averaging: moving mean over %.3g s, %d frames per window (as few as %d at the ends of the record)\n', ...
        t_avg, round(median(nFramesAvg)), min(nFramesAvg))
end

figure(13)
hold off
imagesc(kspec_vareta_kt,'XData',k_bin,'YData',Surfs.t,[1e-11,1e-8])
hold on
set(gca,'FontSize',24,'TickLabelInterpreter','latex','ColorScale', 'log')
xlim([0,500])
ylim([22,30])
xlabel('k ($\mathrm{m^{-1}}$)','Interpreter','latex')
ylabel('time (s)','Interpreter','latex')
colormap gray
c = colorbar;
c.Label.Interpreter = 'latex';
c.Label.String = "Wavenumber contribution to Var[$\eta$] ($\mathrm{m^3}$)";
c.Label.FontSize = 24;
c.TickLabelInterpreter = 'latex';
s = ['ExpLCL\_',exp_name(8),'\_',exp_name(end-1:end)];
title(s,'Interpreter','latex')
%% Plot IR cam temperature and surface elevation together V2
IRDir = dir([LONG exp_name '/IRMat/']);
IRDir = IRDir(3:end-1);
itemp = 1;
itempmaxm = 1;
clear tempss tempssmaxm eta_PIV_xs eta_PIV_xmaxms
for tImg = 10:(1/7.2):40%13.8:(1/7.2):21
    [~,surfIdx] = min(abs(t_eta-tImg));
    if mod(surfIdx,2) == 0
        surfIdx = surfIdx-1;
    end
    surfIdx;
    t_eta(surfIdx)
    
    pairNum = Surfs.pairNum(surfIdx);
    
    IRNum = pairNum*6;
    
    if str2double(IRDir(IRNum+1).name(end-7:end-4))~=IRNum
        disp("Warning: IR images missing. Number of file name doesn't match position in directory. Results may be wrong")
    end
    
    IRPath = IRDir(IRNum+1);
    
    load([IRPath.folder,'/',IRPath.name],'IR');
    
    figure(4)
    imagesc(IR.img,[19.5,20.5])
    hold on
    set(gca,'FontSize',24,'TickLabelInterpreter','latex')
    c = colorbar;
    c.Label.String = 'T ($^\circ$ C)';
    c.TickLabelInterpreter = "latex";
    c.Label.Interpreter = 'latex';
    plot([290,290],[202,511],'-r','LineWidth',2)
    axis off
    axis equal
    
    ir = IR.img(202:511,290)';
    x_ir = IR.DX*(0:length(ir)-1)-0.002;
    
    eta_PIV = CropSurfToPIVDims(eta(surfIdx,:),false);
    x_eta_PIV = (0:length(eta_PIV)-1)*Surfs.dx;
    

    
    eta_PIV_x = diff(eta_PIV)/Surfs.dx;
    temps = nan(1,length(eta_PIV_x));
    for i = 1:length(temps)
        [~,idx_ir] = min(abs(x_eta_PIV(i)-x_ir));
        temps(i) = ir(idx_ir);
    end
    eta_PIV_xs(itemp:(itemp+length(eta_PIV_x)-1)) = eta_PIV_x;
    tempss(itemp:(itemp+length(eta_PIV_x)-1)) = temps;
    itemp = itemp + length(eta_PIV_x);

    [eta_PIV_x_maxMask,prom] = islocalmax(abs(eta_PIV_x));
    eta_PIV_x_maxMask = prom > 0.05;
    eta_PIV_xmaxm = eta_PIV_x(eta_PIV_x_maxMask);
    tempsmaxm = temps(eta_PIV_x_maxMask)-mean(temps);
    eta_PIV_xmaxms(itempmaxm:(itempmaxm+length(eta_PIV_xmaxm)-1)) = eta_PIV_xmaxm;
    tempssmaxm(itempmaxm:(itempmaxm+length(eta_PIV_xmaxm)-1)) = tempsmaxm;
    itempmaxm = itempmaxm + length(eta_PIV_x);

    figure(2)
    ax1 = subplot(2,1,1);
    hold off
    p1 = plot(x_eta_PIV(1:2:length(eta_PIV)),eta_PIV(1:2:length(eta_PIV)),'LineWidth',3,'DisplayName','$\eta$')
    hold on
    p2 = plot(x_eta_PIV(eta_PIV_x_maxMask), eta_PIV(eta_PIV_x_maxMask),'.r','MarkerSize',10,'DisplayName','$|\eta_x|$ Local Maxima');
    set(gca,'FontSize',24,'TickLabelInterpreter','latex')
    xlabel('x (m)','Interpreter','latex')
    ylabel('$\eta$ (m)','Interpreter','latex')
    daspect([1,1,1])
    ylim([-0.005,0.005])
    % legend('Interpreter','latex')
    ax2 = subplot(2,1,2);
    hold off
    plot(x_ir,ir,'LineWidth',2,'DisplayName','Temperature')
    hold on
    set(gca,'FontSize',24,'TickLabelInterpreter','latex')
    xlabel('x (m)','Interpreter','latex')
    ylabel('T ($^\circ$ C)','Interpreter','latex')
    xlim([x_ir(1),x_ir(end)])
    ylim([19.5,21])
    linkaxes([ax1,ax2],'x')

    figure(3)
    plot(tempsmaxm,abs(eta_PIV_xmaxm),'.r','MarkerSize',5)
    hold on
    set(gca,'FontSize',24,'TickLabelInterpreter','latex')
    xlabel('T ($^\circ$ C)','Interpreter','latex')
    ylabel('$\eta_x$', 'Interpreter','latex')
    corrcoef(tempssmaxm, abs(eta_PIV_xmaxms))
    
    pause
end

%% Plot hovemollerish thing V2: don't load everything all at once
% Assemble composite image for hovmoller plot
tic

nF = nP*2;

ymean = 1790;
yLimits = [-1,1]*30 + ymean;
dy = yLimits(2)-yLimits(1);

dydt = dy/dt_pair;

spp = Surfs.spp;

DeltaT = nP*spp;

CompImg = NaN(ceil(DeltaT*dydt),3308);
for idx = 1:nF
    imgPath = Surfs.paths(idx);
    imgPath
    
    load(imgPath,"imgPivsurf");

    [~,surfImg,~] = SurfImgToPIVDims(imgPivsurf);
     
    if mod(idx,2) == 1
        CompImg(round((idx-1)/2*spp*dydt)+1:round((idx-1)/2*spp*dydt)+dy+1,1:size(surfImg,2)) = surfImg(yLimits(1):yLimits(2),:)/mean(surfImg,'all');
    else
        CompImg(round(((idx-2)/2*spp+dt_pair)*dydt)+1:round(((idx-2)/2*spp+dt_pair)*dydt)+dy+1,1:size(surfImg,2)) = surfImg(yLimits(1):yLimits(2),:)/mean(surfImg,'all');
    end
end
toc
%% Plot interactive Hovmollerish thing

ti = 0;
dtPlot = 0.5;
tl = [ti, ti+dtPlot];
P_threshold = 7;
lambda_max = 4e-2; % asymmetry detection wavelength maximum.
slopePThreshold = 0.1;
slopeMin = [0.3,0.5,0.7];
solitonsThreshold = [0.01, 0.03]; % difference between distances to adjacent trough, minimum distance to an adjacent trough.
x_pix = 1:size(surfs,2);

while true
    
    figure(2)
    x = (1:size(CompImg,2))*dx;
    y = 1:size(CompImg,1);
    t = (y-1)/dydt;
    
    it = [0,0];
    [~, it(1)] = min(abs(t-tl(1)));
    [~, it(2)] = min(abs(t-tl(2)));
    
    
    hold off
    imagesc(CompImg(it(1):it(2),:),'XData',x,'YData',t(it(1):it(2)),[0.75 1.6])
    hold on
    
    il = [0,0];
    il(1) = floor(tl(1)/spp)*2 + min(floor(mod(tl(1),spp)/dt_pair),1)+1;
    il(2) = floor(tl(2)/spp)*2 + min(floor(mod(tl(2),spp)/dt_pair),1)+1;
    
    s = sprintf('%s Pairs %d to %d', exp_name, Surfs.pairNum(il(1)), Surfs.pairNum(il(2)));
    title(s,'Interpreter','latex')
    xlabel('x (m)','Interpreter','latex')
    ylabel('t (s)','Interpreter','latex')
    
    % s = sprintf('%.4f (PN%.2f)',0:spp:t(end),1:t(end)/spp)
    set(gca,'DataAspectRatio',[1*dx 1/dydt 1])
    set(gca, 'ytick', (round(t(it(1))/spp)*spp):spp:(round(t(it(2))/spp)*spp),'TickLabelInterpreter','latex','YTickLabel',compose("%.4f (PN %d)",((round(t(it(1))/spp)*spp):spp:(round(t(it(2))/spp)*spp))',(round(t(it(1))/spp):1:round(t(it(2))/spp))'));
    set(gca, 'xtick', 0:0.02:x(end));
    set(gca,'FontSize',24)
    colormap gray
    
    minPts = NaN(300,2);
    cmp = 1;
    for i = il(1):il(2)
        [TF, P] = islocalmin(-surfs(i,:));

        slopeMask = islocalmax(abs(diff(surfs(i,:))));
        steepPtsMask(1,:) = slopeMask & abs(diff(surfs(i,:))) >= slopeMin(1);
        steepPtsMask(2,:) = slopeMask & abs(diff(surfs(i,:))) >= slopeMin(2);
        steepPtsMask(3,:) = slopeMask & abs(diff(surfs(i,:))) >= slopeMin(3);
        
        minsMask = P > P_threshold;
        imins = find(minsMask);
        xmins = x_pix(minsMask);
        ymins = surfs(i,minsMask);


        if ~isempty(ymins)
            slope = -diff(surfs(i,:));
            [slopeMins,slopeMinsP] = islocalmin(slope);
            [slopeMaxs,slopeMaxsP] = islocalmax(slope);

            if mod(i,2) == 1
                offset = round((i-1)/2*spp*dydt)+1-yLimits(1);
                offset2 = round((i-1)/2*spp*dydt)+1;
            else
                offset = round(((i-2)/2*spp+dt_pair)*dydt)+1-yLimits(1);
                offset2 = round(((i-2)/2*spp+dt_pair)*dydt)+1;
            end

            for j = 1:length(ymins)
                foundSlopeMin = false;
                foundSlopeMax = false;
                k = imins(j);
                troughSlopeMin = 0;
                troughSlopeMax = 0;
                while ~foundSlopeMin && k > 0 && imins(j)-k < lambda_max/2/dx
                    if slopeMinsP(k) > slopePThreshold
                        foundSlopeMin = true;
                        troughSlopeMin = slope(k);
                        plot(x_pix(k)*dx,(surfs(i,k)+offset)/dydt,'.k','MarkerSize',20)
                    end
                    k = k-1;
                end

                k = imins(j);
                while ~foundSlopeMax && k < length(slope) && k-imins(j) < lambda_max/2/dx
                    if slopeMaxsP(k) > slopePThreshold
                        foundSlopeMax = true;
                        troughSlopeMax = slope(k);
                        plot(x_pix(k)*dx,(surfs(i,k)+offset)/dydt,'.k','MarkerSize',20)
                    end
                    k = k+1;
                end

                slopeDiff = abs(troughSlopeMax + troughSlopeMin);
                slopeDiffText = sprintf('SlopeDiff %.2f',slopeDiff);
                text(xmins(j)*dx,(ymins(j)+offset)/dydt,slopeDiffText)
                    
            end
        end
        
        solitonsMask = [false, abs(diff(diff(x_pix(minsMask)))) > solitonsThreshold(1)/dx, false];
        solitonsMask = solitonsMask | [false, diff(x_pix(minsMask))>solitonsThreshold(2)/dx] | [diff(x_pix(minsMask))>solitonsThreshold(2)/dx, false];
        if length(xmins) > 1
            solitonsMask(1) = solitonsMask(1) | xmins(1)>solitonsThreshold(2)/dx;
            solitonsMask(end) = solitonsMask(end) | (x_pix(end)-xmins(end) > solitonsThreshold(2)/dx);

            solitonXmins = xmins(solitonsMask);
            solitonYmins = ymins(solitonsMask);
        elseif ~isempty(xmins)
            solitonsMask = true;
            solitonXmins = xmins(solitonsMask);
            solitonYmins = ymins(solitonsMask);
        end
    
        if mod(i,2) == 1
            offset = round((i-1)/2*spp*dydt)+1-yLimits(1);
            offset2 = round((i-1)/2*spp*dydt)+1;
        else
            offset = round(((i-2)/2*spp+dt_pair)*dydt)+1-yLimits(1);
            offset2 = round(((i-2)/2*spp+dt_pair)*dydt)+1;
        end

        plot(x_pix(:)*dx,(surfs(i,:)+offset)/dydt,'r')
        
        if ~isempty(xmins)
            plot(x_pix(minsMask)*dx,(surfs(i,minsMask)+offset)/dydt,'.r','MarkerSize',10)
            plot(x_pix(steepPtsMask(1,:))*dx,(surfs(i,steepPtsMask(1,:))+offset)/dydt,'.g','MarkerSize',10)
            plot(x_pix(steepPtsMask(2,:))*dx,(surfs(i,steepPtsMask(2,:))+offset)/dydt,'.m','MarkerSize',20)
            plot(x_pix(steepPtsMask(3,:))*dx,(surfs(i,steepPtsMask(3,:))+offset)/dydt,'.y','MarkerSize',20)
            plot(solitonXmins*dx,(solitonYmins+offset)/dydt,'.b','MarkerSize',10)
        end
    
        minPts(cmp:cmp+length(x_pix(minsMask))-1,:) = [x_pix(minsMask)',offset2*ones(1,length(x_pix(minsMask)))'];
        cmp = cmp + length(x_pix(minsMask));
        hold on
        % pause
    end
    minPts(any(isnan(minPts), 2), :) = [];
    
    ip = input('a for back, d for forward','s');
    nip = str2double(ip);
    scrollFrac = 0.5;
    if ip == 'a'
        tl(1) = max(0,tl(1)-dtPlot*scrollFrac);
        tl(2) = tl(1) + dtPlot;
    elseif ip == 'd'
        tl(2) = min(t(end),tl(2)+dtPlot*scrollFrac);
        tl(1) = tl(2) - dtPlot;
    elseif ~isnan(nip) && nip >= 0 && nip < t(end)-dtPlot
        tl(1) = nip;
        tl(2) = tl(1)+dtPlot;
    end
    tl
end
