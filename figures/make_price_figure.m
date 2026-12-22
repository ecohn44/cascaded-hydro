%MAKE_PRICE_FIGURE  The price signal: BPA PF Tier 1 Equivalent Rates.
%
%   Source: Bonneville Power Administration, BP-24, Table J "PF Tier 1
%   Equivalent Rates", energy rate by month for HLH and LLH. Rates in
%   mills/kWh, which are numerically equal to $/MWh, and are used unmodified.
%   Data: data/bpa_pf24_tableJ_rates.csv and data/bpa_pf24_tableJ_lmp_wy2024.csv.
%
%   Heavy Load Hours: hours ending 0700-2200 Pacific Prevailing Time,
%   Monday-Saturday, excluding NERC holidays. All other hours, all of Sunday
%   and all NERC holidays are Light Load Hours.
%
%   Both figures run January to December. The hourly series is the WY2024
%   price used in the simulations (Oct 2023 - Sep 2024), reordered by
%   calendar month, so Oct-Dec come from 2023. The rates are the same in
%   both years.

clear; clc; close all;

%% CONFIG
ROOT = fileparts(fileparts(mfilename('fullpath')));   % repository root
DATA = fullfile(ROOT, 'data');
FIGD = fullfile(ROOT, 'figures_out');
if ~isfolder(FIGD), mkdir(FIGD); end

HLH_C  = [0 114 178]/255;                      % colour-blind-safe pair
LLH_C  = [0 158 115]/255;
FS     = 16;                                   % font size
MONTHS = {'Jan','Feb','Mar','Apr','May','Jun','Jul','Aug','Sep','Oct','Nov','Dec'};

%% LOAD DATA
P = readtable(fullfile(DATA,'bpa_pf24_tableJ_lmp_wy2024.csv'));   % hourly price
R = readtable(fullfile(DATA,'bpa_pf24_tableJ_rates.csv'));        % monthly HLH/LLH rates

P = sortrows(P, {'month','hour'});             % Jan..Dec, hours in order within each month
R = sortrows(R, 'month');                      % Jan..Dec

%% FIGURE 1: Hourly price over the year
f1 = figure('Units','inches','Position',[1 1 7.16 3.4],'Color','w');
ax = axes(f1); hold(ax,'on');
stairs(ax, 1:height(P), P.price_usd_per_mwh, 'Color', HLH_C, 'LineWidth', 0.8);

monthStart = arrayfun(@(m) find(P.month == m, 1), 1:12);
xticks(ax, monthStart); xticklabels(ax, MONTHS);
xlim(ax, [1 height(P)]); ylim(ax, [0 80]);
ylabel(ax, '$/MWh');
styleAxes(ax, FS);

% Inset: 36 hours of hourly prices, Mon 8 Jan 00:00 - Tue 9 Jan 12:00, 2024 (1 Jan is a Monday)
i0  = find(P.month == 1, 1) + 7*24;            % first hour of Mon 8 Jan
win = i0 : i0 + 36 - 1;                        % 36 hours
t   = P.datetime(win);
if ~isdatetime(t), t = datetime(t, 'InputFormat','yyyy-MM-dd HH:mm'); end
p   = P.price_usd_per_mwh(win);

axIn = axes(f1, 'Position', [0.18 0.7 0.36 0.2]);  % [left bottom width height], figure fraction
stairs(axIn, t, p, 'Color', HLH_C, 'LineWidth', 1);
xlim(axIn, [t(1) t(end)]);
xticks(axIn, t(1) + hours([6 18 30]));         % Jan 8 06:00, Jan 8 18:00, Jan 9 06:00
xtickformat(axIn, 'MMM d HH:mm');
xtickangle(axIn, 0);
axIn.XAxis.SecondaryLabel.Visible = 'off';     % hide the "2024" under the axis
ylim(axIn, [min(p) - 2, max(p) + 2]);          % tight around the data
styleAxes(axIn, FS - 4);

exportgraphics(f1, fullfile(FIGD,'bpa_price_signal.pdf'), 'ContentType','vector');

%% FIGURE 2: Published monthly tariff
f2 = figure('Units','inches','Position',[1 1 7.16 2.6],'Color','w');
ax = axes(f2); hold(ax,'on');
b = bar(ax, 1:12, [R.hlh_usd_per_mwh R.llh_usd_per_mwh], 0.82, 'EdgeColor','none');
b(1).FaceColor = HLH_C;  b(1).DisplayName = 'Heavy Load Hour';
b(2).FaceColor = LLH_C;  b(2).DisplayName = 'Light Load Hour';

xticks(ax, 1:12); xticklabels(ax, MONTHS); xlim(ax, [0.4 12.6]);
ylabel(ax, '$/MWh');
legend(ax, 'Location','northwest', 'Box','off', 'NumColumns', 1);
styleAxes(ax, FS);

exportgraphics(f2, fullfile(FIGD,'bpa_price_tariff.pdf'), 'ContentType','vector');


function styleAxes(ax, FS)
    ax.FontSize = FS; ax.FontName = 'Times New Roman';
    ax.LineWidth = 0.7; ax.Box = 'on';
    ax.XColor = [0.25 0.25 0.25]; ax.YColor = [0.25 0.25 0.25];
    xtickangle(ax,-45);
end
