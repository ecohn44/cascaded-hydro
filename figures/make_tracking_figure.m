%MAKE_TRACKING_FIGURE  Monthly mean storage against the seasonal reference,
%                      for each tracking weight theta.
%
%   Run it:  >> make_tracking_figure        (script, not a function)
%   Set SHOW_ALL=false for a single dam.
%   Set SHOW_CASCADE_MEAN=true to average storage across all four dams.
%   COMBINE_CALIBRATION=true exports both combined layouts, using the same
%   three paired DDU scenarios at epsilon=0.05 in every panel.
%   Set EXTEND_THETAS=true for the extended sweep or false for the original
%   four manuscript weights. MAX_THETA controls the upper plotted weight.
%   DISPLAY_FLOOR_PCT selects the displayed P20, P15 or P10 envelope.
%   This changes the plotted floor only; the saved dispatch remains P20.
%
%   Replaces the archived Python version
%       archive/2026-09-25_cleanup/paper_figures_before_move/
%           make_traj_tracking_symmetric.py
%   which predates the BPA price signal and the WY2024 grid. Everything is
%   read from the finished BPA_HL2 runs; nothing is refitted or re-solved.
%
%   Alternative display floors use the same historical seasonal window.
%
%   Output: figures_out/traj_tracking_theta_all_dams.{pdf,png}
%   (extended: figures_out/traj_tracking_theta_all_dams_extended.{pdf,png})
%   (single dam: figures_out/traj_tracking_theta.{pdf,png})

clear; clc;

%% ---------------------------------------------------------------- CONFIG
here = fileparts(mfilename('fullpath'));
ROOT = fileparts(here);                        % the repository root
addpath(ROOT); addpath(fullfile(ROOT,'functions'));
FIGD = fullfile(ROOT,'figures_out');
if ~isfolder(FIGD), mkdir(FIGD); end

SHOW_ALL = true;
SHOW_CASCADE_MEAN = true;         % false: individual dam or four-panel view
COMBINE_CALIBRATION = true;       % export both combined epsilon=0.05 layouts
DISPLAY_FLOOR_PCT = 0.15;          % 0.20 = P20, 0.15 = P15, 0.10 = P10
EXTEND_THETAS = true;             % true: extended sweep; false: manuscript
MAX_THETA = 3200;                 % 3200: hide highest curve; 6400: full sweep
THETAS = [100 200 400 800];        % original manuscript weights
if EXTEND_THETAS
    THETAS = [THETAS 1600 3200 6400];
    THETAS = THETAS(THETAS<=MAX_THETA);
end
JOB    = 's01_e010_DDU_k100_BON.mat';   % scenario 1, eps = 0.01, DDU, BON
UNIT   = 'JDA';                    % 'MCN' | 'JDA' | 'TDA' | 'BON'
YEAR   = 2024;  HALFWIN = 7;
T0     = datetime(2023,10,1);      % WY2024 starts here
saved = load(fullfile(ROOT,'results','runs','BPA_HL2_TH0000400','sweep_config.mat'),'cfg');
FLOORPCT = saved.cfg.FloorPct;

% House conventions, matching window_figure_TDA.m and make_fig_tracking_demo.m:
% the operating floor is a grey fill under a black dashed outline, the
% reference takes the operating-envelope blue, and theta -- an ordered
% magnitude -- takes a single-hue sequential green ramp, light to dark.
FILL_C  = [0.90 0.89 0.87];        % displayed floor fill
FLOOR_C = [0 0 0];                 % displayed floor outline, black dashed
REF_C   = [ 42 120 214]/255;       % envelope blue
RAMP = [162 208 124; 108 174 72; 67 133 44; 15 58 11]/255;
RAMP = interp1(linspace(0,1,size(RAMP,1)),RAMP,linspace(0,1,numel(THETAS)));
FS   = 16;                        % match the price and hydrograph figures

%% ------------------------------------------------- envelope and reference
C = dataload(ROOT, YEAR, FLOORPCT, HALFWIN);
assert(ismember(DISPLAY_FLOOR_PCT,[0.10 0.15 0.20]), ...
    'DISPLAY_FLOOR_PCT must be 0.10, 0.15 or 0.20.');
plotFloor = C.qLow;
floorLabel = sprintf('P10 Floor');
floorSuffix = '';
if DISPLAY_FLOOR_PCT ~= FLOORPCT
    displayCase = dataload(ROOT,YEAR,DISPLAY_FLOOR_PCT,HALFWIN);
    plotFloor = displayCase.qLow;
    floorSuffix = sprintf('_floor_p%.0f_comparison',100*DISPLAY_FLOOR_PCT);
end
if COMBINE_CALIBRATION
    makeCombinedFigures(ROOT,FIGD,C,plotFloor,floorLabel,floorSuffix, ...
        THETAS,RAMP,T0,FS,FILL_C,FLOOR_C,REF_C);
    return
end
if SHOW_CASCADE_MEAN
    SHOW_ALL = false;
    units = 1;
elseif SHOW_ALL
    units = 1:numel(C.units);
else
    units = find(strcmp(C.units, UNIT));
    assert(~isempty(units), 'UNIT must be one of %s', strjoin(C.units,', '));
end
damNames = {'McNary','John Day','The Dalles','Bonneville'};

%% ---------------------------------------------------------- trajectories
V = cell(numel(THETAS),1);
available = false(size(THETAS));
for k = 1:numel(THETAS)
    f = fullfile(ROOT,'results','runs', ...
                 sprintf('BPA_HL2_TH%07d',THETAS(k)),'jobs',JOB);
    if THETAS(k)>800 && ~isfile(f)
        warning('make_tracking_figure:MissingRun', ...
            'Omitting theta = %d until its extension run completes.',THETAS(k));
        continue
    end
    assert(isfile(f), 'missing run: %s', f);
    S = load(f,'small');
    V{k} = S.small.V;
    available(k) = true;
end
THETAS = THETAS(available);
RAMP = RAMP(available,:);
V = V(available);
T = size(V{1},1);

%% --------------------------------------------------- monthly means, Jan-Dec
% The record is one water year (Oct 2023 - Sep 2024), so Oct-Dec precede
% Jan-Sep chronologically; the axis is ordered by calendar month.
MCM = 1.23348;                     % 10^6 m^3 per kaf (1 af = 1233.48 m^3)
dt  = T0 + hours(0:T-1);
mo  = month(dt(:));
cal = 1:12;
MON = {'Jan','Feb','Mar','Apr','May','Jun','Jul','Aug','Sep','Oct','Nov','Dec'};
mm  = @(v) MCM * arrayfun(@(m) mean(v(mo == m), 'omitnan'), cal(:));

%% ---------------------------------------------------------------- FIGURE
if SHOW_ALL
    f = figure('Units','inches','Position',[1 1 7.2 7.2],'Color','w');
    tl = tiledlayout(f,2,2,'TileSpacing','compact','Padding','compact');
    outputName = 'traj_tracking_theta_all_dams';
else
    f = figure('Units','inches','Position',[1 1 6.2 3.3],'Color','w');
    if SHOW_CASCADE_MEAN
        outputName = 'traj_tracking_theta_cascade_mean';
    else
        outputName = 'traj_tracking_theta';
    end
end
if EXTEND_THETAS, outputName = sprintf('%s_extended_th%d',outputName,max(THETAS)); end
outputName = [outputName floorSuffix];
x = 1:12;
for panel = 1:numel(units)
    iu = units(panel);
    if SHOW_CASCADE_MEAN
        lo = mm(mean(plotFloor(1:T,:),2));
        rf = mm(mean(C.ref(1:T,:),2));
        mV = cellfun(@(v) mm(mean(v,2)), V, 'UniformOutput', false);
        panelName = 'Cascade mean';
    else
        lo = mm(plotFloor(1:T,iu));
        rf = mm(C.ref(1:T,iu));
        mV = cellfun(@(v) mm(v(:,iu)), V, 'UniformOutput', false);
        panelName = C.units{iu};
    end

    if SHOW_ALL
        ax = nexttile(tl);
        title(ax,damNames{iu},'FontWeight','normal');
    else
        ax = axes(f);
    end
    hold(ax,'on'); grid(ax,'off');
    if panel==1, firstAx = ax; end

    values = [lo; rf; vertcat(mV{:})];
    yl = [max(0,floor(min(values)/5)*5-5), ceil(max(values)/5)*5+5];
    patch(ax,[x fliplr(x)],[lo(:)' repmat(yl(1),1,12)],FILL_C, ...
        'EdgeColor','none','HandleVisibility','off');
    plot(ax,x,lo,'--','Color',FLOOR_C,'LineWidth',1.1,'DisplayName',floorLabel);
    plot(ax,x,rf,'-','Color',REF_C,'LineWidth',2.0,'DisplayName','Reference');
    for k = 1:numel(THETAS)
        plot(ax,x,mV{k},'-o','Color',RAMP(k,:),'LineWidth',1.5, ...
            'MarkerSize',5,'MarkerFaceColor',RAMP(k,:),'MarkerEdgeColor',RAMP(k,:), ...
            'DisplayName',sprintf('\\theta = %d',THETAS(k)));
    end
    xticks(ax,x); xticklabels(ax,MON); xtickangle(ax,-45); xlim(ax,[1 12]); ylim(ax,yl);
    ax.FontSize = FS; ax.FontName = 'Times New Roman';
    ax.LineWidth = 0.7; ax.XColor = [0.25 0.25 0.25]; ax.YColor = [0.25 0.25 0.25];
    ax.GridColor = [0.86 0.85 0.85]; ax.GridAlpha = 1; ax.Box = 'on';

    fprintf('%s, %s (storage in 10^6 m^3)\n',panelName,JOB);
    fprintf('  %-16s mean %6.2f  min %6.2f  max %6.2f\n',floorLabel,mean(lo),min(lo),max(lo));
    fprintf('  %-16s mean %6.2f  min %6.2f  max %6.2f\n','reference',mean(rf),min(rf),max(rf));
    for k = 1:numel(THETAS)
        v = mV{k};
        fprintf('  theta %-10d mean %6.2f  min %6.2f  max %6.2f   |dev| %5.2f\n', ...
            THETAS(k),mean(v),min(v),max(v),mean(abs(v-rf)));
    end
end

if SHOW_ALL
    ylabel(tl,'Monthly Mean Storage (10^6 m^3)','FontName','Times New Roman');
    lgd = legend(firstAx,'Box','off','NumColumns',3);
    lgd.Layout.Tile = 'south';
else
    if SHOW_CASCADE_MEAN
        ylabel(firstAx,'Mean Monthly Storage per Dam (10^6 m^3)');
    else
        ylabel(firstAx,'Monthly Mean Storage (10^6 m^3)');
    end
    legend(firstAx,'Location','southoutside','Box','off','NumColumns',3);
end
exportgraphics(f,fullfile(FIGD,[outputName '.pdf']),'ContentType','vector');
exportgraphics(f,fullfile(FIGD,[outputName '.png']),'Resolution',400);
fprintf('wrote %s\n',fullfile(FIGD,[outputName '.pdf']));

function makeCombinedFigures(root,figDir,C,plotFloor,floorLabel,floorSuffix, ...
        thetas,ramp,t0,fs,fillColor,floorColor,refColor)
    scenarios = 1:3;
    epsilon = 0.05;
    nHours = size(C.ref,1);
    monthIndex = month(t0+hours(0:nHours-1));
    months = {'Jan','Feb','Mar','Apr','May','Jun','Jul','Aug','Sep','Oct','Nov','Dec'};
    monthly = @(v) 1.23348*arrayfun(@(m) mean(v(monthIndex==m),'omitnan'),(1:12)');
    volumes = cell(numel(thetas),1);

    for k = 1:numel(thetas)
        folder = fullfile(root,'results','runs',sprintf('BPA_TH7_P20_TH%07d',thetas(k)));
        volume = zeros(nHours,numel(C.units),numel(scenarios));
        for s = 1:numel(scenarios)
            file = fullfile(folder,'jobs',sprintf('s%02d_e050_DDU_k100_BON.mat',scenarios(s)));
            assert(isfile(file),'Missing epsilon=0.05 trajectory: %s',file);
            S = load(file,'small','traj');
            assert(isequal(size(S.small.V),size(C.ref)),'Incomplete trajectory: %s',file);
            assert(max(abs(S.traj.ref-C.ref),[],'all')<1e-8 && ...
                   max(abs(S.traj.qLow-C.qLow),[],'all')<1e-8, ...
                   'Reference or P20 floor differs from the saved run: %s',file);
            volume(:,:,s) = S.small.V;
        end
        volumes{k} = mean(volume,3);
    end

    calibrationTheta = thetas;
    calibration = zeros(size(calibrationTheta));
    for k = 1:numel(calibrationTheta)
        tag = sprintf('BPA_TH7_P20_TH%07d',calibrationTheta(k));
        T = readtable(fullfile(root,'results','runs',tag,['summary_' tag '.csv']));
        use = string(T.policy)=="DDU" & string(T.method)=="BON" & ...
              abs(T.eps-epsilon)<1e-9 & ismember(T.scen,scenarios);
        rows = T(use,:);
        assert(isequal(sort(rows.scen(:)),scenarios') && all(rows.hours==nHours), ...
            'Incomplete calibration data for theta=%d.',calibrationTheta(k));
        calibration(k) = mean(rows.revenue_sched_usd)/1e6;
    end

    damNames = {'McNary','John Day','The Dalles','Bonneville'};
    for showMean = [true false]
        if showMean
            f = figure('Units','inches','Position',[1 1 7.4 5.0],'Color','w');
            tl = tiledlayout(f,3,1,'TileSpacing','compact','Padding','compact');
            panels = 1;
            outputName = 'fig_tracking_calibration_mean_e050';
            bottomSpan = [1 1];
        else
            f = figure('Units','inches','Position',[1 1 7.4 7.3],'Color','w');
            tl = tiledlayout(f,6,2,'TileSpacing','compact','Padding','compact');
            panels = 1:4;
            outputName = 'fig_tracking_calibration_all_dams_e050';
            bottomSpan = [2 2];
        end
        outputName = [outputName floorSuffix];
        for i = panels
            ax = nexttile(tl,[2 1]);
            if i==1, firstAx = ax; end
            if showMean
                lo = monthly(mean(plotFloor,2));
                rf = monthly(mean(C.ref,2));
                curves = cellfun(@(v) monthly(mean(v,2)),volumes,'UniformOutput',false);
                title(ax,'Mean across four reservoirs','FontWeight','normal');
                ylabel(ax,'Mean storage per dam (10^6 m^3)');
            else
                lo = monthly(plotFloor(:,i));
                rf = monthly(C.ref(:,i));
                curves = cellfun(@(v) monthly(v(:,i)),volumes,'UniformOutput',false);
                title(ax,damNames{i},'FontWeight','normal');
                if mod(i,2)==1, ylabel(ax,'Storage (10^6 m^3)'); end
            end
            hold(ax,'on');
            values = [lo;rf;vertcat(curves{:})];
            yl = [max(0,5*floor(min(values)/5)-5),5*ceil(max(values)/5)+5];
            x = 1:12;
            patch(ax,[x fliplr(x)],[lo(:)' repmat(yl(1),1,12)],fillColor, ...
                'EdgeColor','none','HandleVisibility','off');
            plot(ax,x,lo,'--','Color',floorColor,'LineWidth',1.1,'DisplayName',floorLabel);
            plot(ax,x,rf,'-','Color',refColor,'LineWidth',1.8,'DisplayName','Reference');
            for k = 1:numel(thetas)
                plot(ax,x,curves{k},'-o','Color',ramp(k,:),'LineWidth',1.8, ...
                    'MarkerSize',4.5,'MarkerFaceColor',ramp(k,:), ...
                    'DisplayName',sprintf('\\theta = %d',thetas(k)));
            end
            xticks(ax,x); xticklabels(ax,months); xlim(ax,[1 12]); ylim(ax,yl);
            ax.FontName = 'Times New Roman'; ax.FontSize = fs-1;
            ax.Box = 'on'; ax.LineWidth = 0.7;
            ax.XColor = [0.25 0.25 0.25]; ax.YColor = [0.25 0.25 0.25];
            xtickangle(ax,-45);
            if ~showMean, ax.XAxis.FontSize = fs-2; end
        end

        ax = nexttile(tl,bottomSpan);
        plot(ax,calibrationTheta,calibration,'-o','Color',refColor, ...
            'LineWidth',2.4,'MarkerSize',4.5,'MarkerFaceColor',refColor);
        ax.XScale = 'log';
        xticks(ax,thetas); xticklabels(ax,string(thetas));
        xlim(ax,[min(thetas) max(thetas)]);
        yPad = max(0.08*(max(calibration)-min(calibration)),0.05);
        ylim(ax,[min(calibration)-yPad max(calibration)+1.35*yPad]);
        xlabel(ax,'Tracking Weight \theta'); ylabel(ax,'Net Revenue (M$)');
        if max(calibration)-min(calibration)>=4
            yticks(ax,2*ceil(min(calibration)/2):2:2*floor(max(calibration)/2));
            ytickformat(ax,'%.0f');
        else
            ytickformat(ax,'%.1f');
        end
        ax.XMinorTick = 'off'; ax.YMinorTick = 'off';
        grid(ax,'off'); ax.Box = 'on';
        ax.FontName = 'Times New Roman'; ax.FontSize = fs-1;
        ax.LineWidth = 0.7; ax.XColor = [0.25 0.25 0.25]; ax.YColor = [0.25 0.25 0.25];

        lgd = legend(firstAx,'Box','off','NumColumns',4, ...
            'FontName','Times New Roman','FontSize',fs-2);
        lgd.Layout.Tile = 'south';
        exportgraphics(f,fullfile(figDir,[outputName '.pdf']),'ContentType','vector');
        exportgraphics(f,fullfile(figDir,[outputName '.png']),'Resolution',400);
        fprintf('wrote %s\n',fullfile(figDir,[outputName '.pdf']));
    end
end
