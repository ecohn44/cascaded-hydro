% Experiment 2: P15 tracking sensitivity with published physical parameters.
% Run after reviewing the theta=400 published-parameter pair.

clear; clc;
root = fileparts(fileparts(mfilename('fullpath')));
addpath(root);

THETAS = [100 200 400 800 1600 3200 6400 12800 25600 51200 102400 204800];
PHYSICAL_PARAMS = 'published';
NORMALIZATIONS = {'mean_capacity'};

P = readtable(fullfile(root,'data','archx_params.csv'));
assert(all(string(P.variance_source) == "paper_production") && ...
       all(P.own_lag_hours == 6), ...
       'Expected the six-hour paper mean and original production variance.');

base = { ...
    'MeanForecast','paperform', ...
    'Horizon',24, 'Year',2024, 'MaxHours',8760, ...
    'PowerModel','mccormick', 'PhysicalParams',PHYSICAL_PARAMS, ...
    'ChanceMode','on', 'ChanceSides','lower', ...
    'TrackSide','both', 'TrackBand',0, 'FloorPct',0.15, ...
    'PriceMode','bpa', 'PriceFlatten',0, 'PriceNoiseSigma',0, ...
    'WorldKappa',1, 'Kappa',1, 'PolicyKappa',1, ...
    'Scenarios',1, 'Epsilon',0.05, 'Methods',{'SSH'}, ...
    'SaveTrajEpsilon',0.05, 'SaveTrajKappa',[0 1], 'Workers',2 };

if strcmp(PHYSICAL_PARAMS,'published')
    physicalTag = '_PUBLISHED_EIS';
else
    physicalTag = '';
end

for theta = THETAS
    for m = 1:numel(NORMALIZATIONS)
        normalization = NORMALIZATIONS{m};
        if strcmp(normalization,'mean_capacity')
            tag = sprintf('BPA_TABLEC_PAPERAX_P15%s_LOWER_MEANCAP_TH%07d_S01_E050',physicalTag,theta);
        else
            tag = sprintf('BPA_TABLEC_PAPERAX_P15%s_LOWER_TH%07d_S01_E050',physicalTag,theta);
        end
        fprintf('\n===== P15, theta = %d, %s normalization =====\n',theta,normalization);
        try
            T = runSweep('Tag',tag,base{:},'Theta',theta, ...
                'TrackNormalization',normalization);
            T = T(T.method == "SSH",:);
            if height(T) ~= 2 || any(T.hours ~= 8760)
                warning('trackingSweepP15:Incomplete','Incomplete run: %s.',tag);
            end
        catch ME
            warning('trackingSweepP15:RunFailed','%s: %s',tag,ME.message);
        end
    end
end

fprintf('\nCompleted the P15 tracking sweep. Check each run summary for completeness.\n');
