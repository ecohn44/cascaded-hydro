%MAKE_TRACKING_FIGURE  Monthly mean storage against the seasonal reference,
%                      for each tracking weight theta.
%
%   Run it:  >> make_tracking_figure        (script, not a function)
%   Set SHOW_ALL=true for a 2-by-2 cascade view, or false to plot UNIT alone.
%   Set P15_AUDIT=true to plot the results of reproduce/trackingSweepP15.m.
%   P15_TRACK_NORMALIZATION selects the individual or common penalty.
%   P15_PHYSICAL_PARAMS selects the published or historical geometry.
%   P15_THETA_VIEW selects the four paper weights or full published sweep.
%
%   Replaces the archived Python version
%       archive/2026-09-25_cleanup/paper_figures_before_move/
%           make_traj_tracking_symmetric.py
%   which predates the BPA price signal and the WY2024 grid. Everything is
%   read from saved sweep results; nothing is refitted or re-solved.
%
%   P15 audit runs use their saved reference and operating floor. The
%   original view uses dataload and the configured FLOORPCT.
%
%   Output: figures_out/traj_tracking_theta.{pdf,png} (single dam)
%           figures_out/traj_tracking_theta_all_dams.{pdf,png} (all dams)

clear; clc;

%% ---------------------------------------------------------------- CONFIG
here = fileparts(mfilename('fullpath'));
ROOT = fileparts(here);                        % the repository root
addpath(ROOT); addpath(fullfile(ROOT,'functions'));
FIGD = fullfile(ROOT,'figures_out');
if ~isfolder(FIGD), mkdir(FIGD); end

P15_AUDIT = false;                % false: original manuscript runs; true: P15 audit
P15_TRACK_NORMALIZATION = 'capacity';  % 'capacity' or 'mean_capacity'
P15_PHYSICAL_PARAMS = 'published'; % 'published' or 'historical'
P15_THETA_VIEW = 'paper';          % 'paper' or 'full' (published geometry)
SHOW_ALL = true;                  % true: 2-by-2 grid; false: single dam
UNIT   = 'JDA';                    % single-dam view: 'MCN' | 'JDA' | 'TDA' | 'BON'
YEAR   = 2024;  FLOORPCT = 0.15;  HALFWIN = 7;
T0     = datetime(2023,10,1);      % WY2024 starts here

if P15_AUDIT
    P15_TRACK_NORMALIZATION = validatestring(P15_TRACK_NORMALIZATION,{'capacity','mean_capacity'});
    P15_PHYSICAL_PARAMS = validatestring(P15_PHYSICAL_PARAMS,{'historical','published'});
    P15_THETA_VIEW = validatestring(P15_THETA_VIEW,{'paper','full'});
    if strcmp(P15_PHYSICAL_PARAMS,'published')
        if strcmp(P15_THETA_VIEW,'paper')
            THETAS = [100 200 400 800];
        else
            THETAS = [100 200 400 800 1600 3200 6400 12800 25600 51200 102400 204800];
        end
        physicalTag = '_PUBLISHED_EIS';
    else
        THETAS = [400 800 1600 3200 6400 12800];
        physicalTag = '';
    end
    if strcmp(P15_TRACK_NORMALIZATION,'mean_capacity')
        TAG_FORMAT = ['BPA_TABLEC_PAPERAX_P15' physicalTag '_LOWER_MEANCAP_TH%07d_S01_E050'];
    else
        TAG_FORMAT = ['BPA_TABLEC_PAPERAX_P15' physicalTag '_LOWER_TH%07d_S01_E050'];
    end
    JOB = 's01_e050_DDU_k100_SSH.mat';
else
    P15_PHYSICAL_PARAMS = 'historical';
    THETAS = [100 200 400 800];
    TAG_FORMAT = 'BPA_HL2_TH%07d';
    JOB = 's01_e010_DDU_k100_BON.mat';
    savedCfg = load(fullfile(ROOT,'results','runs', ...
        sprintf(TAG_FORMAT,THETAS(1)),'sweep_config.mat'),'cfg');
    FLOORPCT = savedCfg.cfg.FloorPct;
end

% House conventions, matching window_figure_TDA.m and make_fig_tracking_demo.m:
% the operating floor is a grey fill under a black dashed outline, the
% reference takes the operating-envelope blue, and theta -- an ordered
% magnitude -- takes a single-hue sequential green ramp, light to dark.
FILL_C  = [0.90 0.89 0.87];        % floor fill
FLOOR_C = [0 0 0];                 % floor outline, black dashed
REF_C   = [ 42 120 214]/255;       % envelope blue
RAMP = [162 208 124; 108 174 72; 67 133 44; 15 58 11]/255;
RAMP = interp1(linspace(0,1,size(RAMP,1)),RAMP,linspace(0,1,numel(THETAS)));
FS   = 11;

%% ------------------------------------------------- envelope and reference
C = dataload(ROOT, YEAR, FLOORPCT, HALFWIN, P15_PHYSICAL_PARAMS);
if SHOW_ALL
    units = 1:numel(C.units);
else
    units = find(strcmp(C.units, UNIT));
    assert(~isempty(units), 'UNIT must be one of %s', strjoin(C.units,', '));
end
damNames = {'McNary','John Day','The Dalles','Bonneville'};
floorLabel = sprintf('P%.0f floor',100*FLOORPCT);

%% ---------------------------------------------------------- trajectories
V = cell(numel(THETAS),1);
available = false(size(THETAS));
plotFloor = C.qLow;
plotReference = C.ref;
for k = 1:numel(THETAS)
    f = fullfile(ROOT,'results','runs', ...
                 sprintf(TAG_FORMAT,THETAS(k)),'jobs',JOB);
    if P15_AUDIT && ~isfile(f)
        warning('make_tracking_figure:MissingRun', ...
            'Omitting theta = %d because its completed trajectory is missing.',THETAS(k));
        continue
    end
    assert(isfile(f), 'missing run: %s', f);
    if P15_AUDIT
        S = load(f,'small','traj');
        if ~any(available)
            plotFloor = S.traj.qLow;
            plotReference = S.traj.ref;
        else
            assert(isequal(plotFloor,S.traj.qLow) && isequal(plotReference,S.traj.ref), ...
                'Saved floor or reference differs at theta = %d.',THETAS(k));
        end
    else
        S = load(f,'small');
    end
    V{k} = S.small.V;
    available(k) = true;
end
assert(any(available),'No completed trajectories are available for this figure.');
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
    outputName = 'traj_tracking_theta';
end
if P15_AUDIT
    outputName = [outputName '_p15_' P15_TRACK_NORMALIZATION];
    if strcmp(P15_PHYSICAL_PARAMS,'published')
        outputName = [outputName '_published_eis'];
        if strcmp(P15_THETA_VIEW,'paper'), outputName = [outputName '_paper_theta']; end
    end
end
x = 1:12;
for panel = 1:numel(units)
    iu = units(panel);
    lo = mm(plotFloor(1:T,iu));
    rf = mm(plotReference(1:T,iu));
    mV = cellfun(@(v) mm(v(:,iu)), V, 'UniformOutput', false);

    if SHOW_ALL
        ax = nexttile(tl);
        title(ax,damNames{iu},'FontWeight','normal');
    else
        ax = axes(f);
    end
    hold(ax,'on'); grid(ax,'off');
    if panel == 1, firstAx = ax; end

    % Include the reference and all trajectories in each reservoir's range.
    values = [lo; rf; vertcat(mV{:})];
    yl = [max(0,floor(min(values)/5)*5-5), ceil(max(values)/5)*5+5];
    patch(ax, [x fliplr(x)], [lo(:)' repmat(yl(1),1,12)], FILL_C, ...
          'EdgeColor','none', 'HandleVisibility','off');

    plot(ax, x, lo, '--', 'Color',FLOOR_C, 'LineWidth',1.1, 'DisplayName',floorLabel);
    plot(ax, x, rf, '-', 'Color',REF_C, 'LineWidth',2.0, 'DisplayName','Reference');
    for k = 1:numel(THETAS)
        plot(ax, x, mV{k}, '-o', 'Color',RAMP(k,:), 'LineWidth',1.5, ...
             'MarkerSize',5, 'MarkerFaceColor',RAMP(k,:), 'MarkerEdgeColor',RAMP(k,:), ...
             'DisplayName', sprintf('\\theta = %d', THETAS(k)));
    end

    xticks(ax,x); xticklabels(ax,MON); xtickangle(ax,-30); xlim(ax,[1, 12]); ylim(ax,yl);
    ax.FontSize = FS; ax.FontName = 'Times New Roman';
    ax.LineWidth = 0.7; ax.XColor = [0.25 0.25 0.25]; ax.YColor = [0.25 0.25 0.25];
    ax.GridColor = [0.86 0.86 0.85]; ax.GridAlpha = 1; ax.Box = 'on';

    fprintf('%s, %s   (storage in 10^6 m^3)\n', C.units{iu}, strrep(JOB,'_','\_'));
    fprintf('  %-16s mean %6.2f  min %6.2f  max %6.2f\n', floorLabel, mean(lo), min(lo), max(lo));
    fprintf('  %-16s mean %6.2f  min %6.2f  max %6.2f\n', 'reference', mean(rf), min(rf), max(rf));
    for k = 1:numel(THETAS)
        v = mV{k};
        fprintf('  theta %-10d mean %6.2f  min %6.2f  max %6.2f   |dev| %5.2f\n', ...
                THETAS(k), mean(v), min(v), max(v), mean(abs(v - rf)));
    end
end

if SHOW_ALL
    ylabel(tl,'Monthly Mean Storage (10^6 m^3)','FontName','Times New Roman');
    lgd = legend(firstAx,'Box','off','NumColumns',3);
    lgd.Layout.Tile = 'south';
else
    ylabel(firstAx,'Monthly Mean Storage (10^6 m^3)');
    legend(firstAx,'Location','southoutside','Box','off','NumColumns',3);
end

exportgraphics(f, fullfile(FIGD,[outputName '.pdf']), 'ContentType','vector');
exportgraphics(f, fullfile(FIGD,[outputName '.png']), 'Resolution', 400);
fprintf('wrote %s\n', fullfile(FIGD,[outputName '.pdf']));
