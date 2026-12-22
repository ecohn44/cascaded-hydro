%MAKE_DDU_FIGURE  Fig. 1: empirical evidence for DDU at The Dalles (TDA).
%
%   (a) Raincloud of forecast error per effective-release bin (test years).
%   (b) Std. dev. of forecast error per effective-release bin (test years).
%   (c) Two-week window: DDU and DIU 95% bands vs. realized forecast error.
%   All three panels are exported together as fig1_ddu_combined.{pdf,png}.
%
%   RESIDUAL_MODEL selects a saved hourly reconstruction fit or the native
%   six-hour audit fit. Each view uses its own residuals and ARCH-X parameters.
%   Nothing is refitted here.

clear; clc; close all;

%% ---------------------------------------------------------------- CONFIG
ROOT = fileparts(fileparts(mfilename('fullpath')));
FIGD = fullfile(ROOT, 'figures_out');
if ~isfolder(FIGD), mkdir(FIGD); end

DAM  = 'TDA';
RESIDUAL_MODEL = 'ridge24';       % 'ridge24' | 'paperform' | 'native_6h'
CMS  = 28.3168;                 % m^3/s per kcfs
FIGW = 7.6;                     % figure width, inches
FS   = 18;                      % axis titles and panel labels
TICK_FS = 16;                   % tick labels and legend

DIU_C = [  0 114 178]/255;
DDU_C = [213  94   0]/255;
INK   = [ 26  26  26]/255;

% Orange gradient for the bars (45-85% slice of matplotlib's YlOrBr)
DDU_LUT = [
    0.996078 0.666128 0.219223;  0.996078 0.650258 0.205198;
    0.996078 0.634387 0.191173;  0.996078 0.618516 0.177147;
    0.994971 0.597478 0.159493;  0.988328 0.582345 0.151742;
    0.981684 0.567213 0.143991;  0.972826 0.547036 0.133656;
    0.966182 0.531903 0.125905;  0.959539 0.516770 0.118155;
    0.950681 0.496594 0.107820;  0.944037 0.481461 0.100069;
    0.937393 0.466328 0.092318;  0.928535 0.446151 0.081984;
    0.919093 0.432018 0.074833;  0.907282 0.418731 0.068189;
    0.891534 0.401015 0.059331;  0.879723 0.387728 0.052687;
    0.867912 0.374441 0.046044;  0.856101 0.361153 0.039400;
    0.840354 0.343437 0.030542;  0.828543 0.330150 0.023899;
    0.816732 0.316863 0.017255;  0.800984 0.299146 0.008397;
    0.782745 0.289919 0.008520;  0.763922 0.281061 0.009258;
    0.738824 0.269250 0.010242;  0.720000 0.260392 0.010980;
    0.701176 0.251534 0.011719;  0.676078 0.239723 0.012703;
    0.657255 0.230865 0.013441;  0.638431 0.222007 0.014179];

%% ------------------------------------------------------------- LOAD DATA
switch RESIDUAL_MODEL
    case {'ridge24', 'paperform'}
        D = readtable(fullfile(ROOT, 'data', ['fullyear_' RESIDUAL_MODEL '.csv']));
        PAR = readtable(fullfile(ROOT, 'data', 'fullyear_params.csv'));
    case 'native_6h'
        nativeFile = fullfile(FIGD, 'figure1_native_6h.csv');
        assert(isfile(nativeFile), 'Generate native residuals with python figures/export_native_residuals.py');
        D = readtable(nativeFile);
        PAR = readtable(fullfile(ROOT, 'validation', 'inflow_fit_summary.csv'));
    otherwise
        error('Unknown RESIDUAL_MODEL: %s', RESIDUAL_MODEL);
end
p = PAR(strcmp(PAR.model, RESIDUAL_MODEL) & strcmp(PAR.unit, DAM), :);
assert(height(p) == 1, 'Missing or duplicate parameter row for %s / %s', RESIDUAL_MODEL, DAM);

suffix = '';
if ~strcmp(RESIDUAL_MODEL, 'ridge24'), suffix = ['_' RESIDUAL_MODEL]; end

D = rmmissing(D, 'DataVariables', strcat(DAM, {'_residual','_sigma_archx','_up_release','_up_ramp'}));
dt  = datetime(D.datetime);
E   = D.([DAM '_residual'])    * CMS;      % forecast error, m^3/s
sig = D.([DAM '_sigma_archx']) * CMS;      % ARCH-X std. dev., m^3/s
sigDIU = p.sigma_DIU * CMS;                % constant DIU std. dev., m^3/s

% Effective upstream release (m^3/s): release plus weighted ramp
C = (p.gamma_ramp * p.release_range) / (p.gamma_release * p.ramp_range);
U = (D.([DAM '_up_release']) + C * (D.([DAM '_up_ramp']) - p.ramp_min)) * CMS;

% Test years, binned into NBIN equal-count effective-release bins
NBIN   = 8;
isTest = strcmp(D.split, 'test');
Et  = E(isTest);  Ut = U(isTest);
bin = discretize(Ut, quantile(Ut, linspace(0, 1, NBIN+1)));
ctr = splitapply(@mean, Ut, bin)';         % mean release per bin
sd  = splitapply(@std,  Et, bin)';         % std. dev. of forecast error per bin

%% ------------------------------------------------------------- FIGURE
f = figure('Units','inches', 'Position',[1 1 FIGW 11.2], 'Color','w');
tl = tiledlayout(f,3,1,'TileSpacing','compact','Padding','compact');
tl.Units = 'normalized';
tl.OuterPosition = [0 0 1 0.98];

%% ============================================================ (a) RAINCLOUD
% Match the manuscript raincloud from fitting/lognormalDistributions.ipynb.
% Trim the largest 2% of absolute errors in each bin for this panel only.
% Draw 250 points per bin and estimate the density from the same sample.
keepRain = false(size(Et));
for b = 1:NBIN
    inBin = bin == b;
    keepRain(inBin) = abs(Et(inBin)) <= quantile(abs(Et(inBin)),0.98);
end
rainCtr = splitapply(@mean, Ut(keepRain), bin(keepRain))';
rainSD = splitapply(@std, Et(keepRain), bin(keepRain))';
rainLo = min(rainSD) - 0.15*(max(rainSD) - min(rainSD));
rainColorFor = @(v) interp1(linspace(rainLo,max(rainSD),size(DDU_LUT,1)), DDU_LUT, v);

NRAIN = 250;
rng(20260930);
ax = nexttile(tl); hold(ax, 'on');
for b = 1:NBIN
    x = Et(keepRain & bin == b);
    col = rainColorFor(rainSD(b));
    n = min(NRAIN, numel(x));
    rain = x(randperm(numel(x), n));
    yy = linspace(min(rain), max(rain), 300);
    bandwidth = std(rain)*n^(-1/5);  % Scott's rule, as in the original notebook
    density = ksdensity(rain, yy, 'Bandwidth',bandwidth);
    halfWidth = 0.4*density/max(density);
    fill(ax, [b + zeros(size(yy)), fliplr(b + halfWidth)], ...
         [yy, fliplr(yy)], col, 'EdgeColor','none');
    scatter(ax, b - 0.05 - 0.25*rand(n,1), rain, 8, col, 'filled');
end
xlim(ax, [0.4 NBIN+0.6]); ylim(ax, [-1000 1000]);
xticks(ax, 1:NBIN); xticklabels(ax, withCommas(round(rainCtr,-2)));
yticks(ax, -900:300:900);
xlabel(ax, {'Upstream Release (m^3/s)', '(a)'});
ylabel(ax, 'Forecast Error (m^3/s)');
styleAxes(ax, FS, TICK_FS); ax.XColor = 'k'; ax.YColor = 'k';

%% ===================================================== (b) SIGMA vs RELEASE
% Colour scale spans the bar heights, floored 15% below the smallest
cLo = min(sd) - 0.15 * (max(sd) - min(sd));
colorFor = @(v) interp1(linspace(cLo, max(sd), size(DDU_LUT,1)), DDU_LUT, v);

ax = nexttile(tl); hold(ax, 'on');
hb = bar(ax, 1:NBIN, sd, 0.64, 'FaceColor','flat', ...
         'EdgeColor',[0.357 0.486 0.569], 'LineWidth',0.7);
hb.CData = colorFor(sd(:));

xlim(ax, [0.4 NBIN+0.6]);  ylim(ax, [0 max(sd)*1.08]);
xticks(ax, 1:NBIN);  xticklabels(ax, withCommas(round(ctr, -2)));
xlabel(ax, {'Upstream Release (m^3/s)', '(b)'});
ylabel(ax, 'Standard Deviation (m^3/s)');
styleAxes(ax, FS, TICK_FS); ax.XColor = 'k'; ax.YColor = 'k';

%% ========================================================= (c) DDU WINDOW
win = dt >= datetime(2024,7,10) & dt <= datetime(2024,7,24);
tw  = dt(win);
z   = 1.959964;                            % 95% two-sided

ax = nexttile(tl); hold(ax, 'on');
fill(ax, [tw; flipud(tw)], z*sigDIU*[ones(size(tw)); -ones(size(tw))], DIU_C, ...
     'FaceAlpha',0.18, 'EdgeColor','none', 'DisplayName','DIU');
plot(ax, tw,  z*sig(win), 'Color',DDU_C, 'LineWidth',1.5, 'HandleVisibility','off');
plot(ax, tw, -z*sig(win), 'Color',DDU_C, 'LineWidth',1.5, 'DisplayName','DDU');
plot(ax, tw, E(win), 'Color',INK, 'LineWidth',1.2, 'DisplayName','Realized Forecast Error');
yline(ax, 0, 'Color',[0.85 0.85 0.85], 'HandleVisibility','off');

xlim(ax, [tw(1) tw(end)]);
ylim(ax, [-1500 1500]); yticks(ax, -1500:500:1500);
xlabel(ax, '(c)');
ylabel(ax, 'Forecast Error (m^3/s)');
styleAxes(ax, FS, TICK_FS);
legend(ax, 'Location','south', 'Orientation','horizontal', 'Box','off', ...
    'FontSize',TICK_FS, 'FontName','Times New Roman');
exportFig(f, FIGD, ['fig1_ddu_combined' suffix]);

%% ---------------------------------------------------------------- helpers
function styleAxes(ax, FS, tickFS)
ax.FontSize = tickFS; ax.FontName = 'Times New Roman'; ax.LineWidth = 0.6;
ax.LabelFontSizeMultiplier = FS/tickFS;
ax.TickDir = 'in';
ax.XColor = [0.33 0.33 0.33]; ax.YColor = [0.33 0.33 0.33]; ax.Box = 'on';
end

function exportFig(f, FIGD, name)
exportgraphics(f, fullfile(FIGD, [name '.pdf']), 'ContentType','vector');
exportgraphics(f, fullfile(FIGD, [name '.png']), 'Resolution',400);
fprintf('wrote %s\n', fullfile(FIGD, [name '.pdf']));
end

function s = withCommas(v)
% Add thousands separators, e.g. 7600 -> "7,600"
s = regexprep(compose('%.0f', v), '(\d)(?=(\d{3})+$)', '$1,');
end
