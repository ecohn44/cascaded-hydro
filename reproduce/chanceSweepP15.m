% One full-year P15 scenario, using the paper-production inflow model.
% Start with a paired SSH review of the published physical parameters.
% Set RUN_CHANCE_COMPARISON=true after review to compare both methods and sides.

clear; clc;
root = fileparts(fileparts(mfilename('fullpath')));
addpath(root);

THETA = 400;
PHYSICAL_PARAMS = 'published';
TRACK_NORMALIZATION = 'mean_capacity';  % keep this fixed across chance configurations
RUN_CHANCE_COMPARISON = false;
if RUN_CHANCE_COMPARISON
    SIDES = {'lower','both'};
    METHODS = {'BON','SSH'};
else
    SIDES = {'lower'};
    METHODS = {'SSH'};
end

P = readtable(fullfile(root,'data','archx_params.csv'));
assert(all(string(P.variance_source) == "paper_production") && ...
       all(P.own_lag_hours == 6), ...
       'Expected the six-hour paper mean and original production variance.');

base = { ...
    'MeanForecast','paperform', ...
    'Horizon',24, 'Year',2024, 'MaxHours',8760, ...
    'PowerModel','mccormick', 'ChanceMode','on', ...
    'PhysicalParams',PHYSICAL_PARAMS, ...
    'TrackSide','both', 'TrackBand',0, 'FloorPct',0.15, ...
    'TrackNormalization',TRACK_NORMALIZATION, ...
    'PriceMode','bpa', 'PriceFlatten',0, 'PriceNoiseSigma',0, ...
    'WorldKappa',1, 'Kappa',1, 'PolicyKappa',1, ...
    'Theta',THETA, 'Scenarios',1, 'Epsilon',0.05, ...
    'Methods',METHODS, ...
    'SaveTrajEpsilon',0.05, 'SaveTrajKappa',[0 1], 'Workers',2 };

if strcmp(TRACK_NORMALIZATION,'mean_capacity')
    normTag = '_MEANCAP';
else
    normTag = '';
end
if strcmp(PHYSICAL_PARAMS,'published')
    physicalTag = '_PUBLISHED_EIS';
else
    physicalTag = '';
end

results = cell(numel(SIDES),1);
for j = 1:numel(SIDES)
    sides = SIDES{j};
    % Reuse a completed lower-only SSH pair with these exact settings.
    tag = sprintf('BPA_TABLEC_PAPERAX_P15%s_%s%s_TH%07d_S01_E050', ...
        physicalTag,upper(sides),normTag,THETA);
    fprintf('\n===== P15, %s chance constraints =====\n',sides);
    try
        T = runSweep('Tag',tag,base{:},'ChanceSides',sides);
        T = T(ismember(T.method,string(METHODS)),:);
        if height(T) ~= 2*numel(METHODS) || any(T.hours ~= 8760)
            warning('chanceSweepP15:Incomplete','Incomplete run: %s.',tag);
        end
        % below_eps_hrs uses the configured chance event at the first scheduled
        % hour of each rolling solve and the solver's probability tolerance.
        results{j} = table(T.chance_sides,T.policy,T.method,T.energy_MWh/1000, ...
            T.lower_ivi_kaf*1.23348,T.hours-T.below_eps_hrs,T.below_eps_hrs,T.hours, ...
            'VariableNames',{'chance_sides','policy','method','generation_GWh', ...
            'IVI_Mm3','target_met_hours','below_target_hours','hours'});
    catch ME
        warning('chanceSweepP15:RunFailed','%s: %s',tag,ME.message);
    end
end

completed = ~cellfun(@isempty,results);
assert(any(completed),'No completed chance-constraint runs.');
comparison = vertcat(results{completed});
disp(comparison);
comparisonFile = fullfile(root,'results','runs',tag,'chance_comparison.csv');
writetable(comparison,comparisonFile);
fprintf('Saved comparison: %s\n',comparisonFile);
