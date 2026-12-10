%% RELEASE-AND-RAMP ARCH-X INTEGRATION SMOKE (about one minute)
% Run from the repository root:
%   addpath(pwd); addpath(fullfile(pwd,'functions')); addpath(fullfile(pwd,'tests'));
%   smokeTestReleaseOnly

% This exercises both DIU and DDU through Gurobi without writing result files.

clear; clc;
ROOT = fileparts(fileparts(mfilename('fullpath')));
addpath(ROOT); addpath(fullfile(ROOT,'functions'));

HOURS = 48;
C = dataload(ROOT, 2024, 0.20, 7);
C = sliceCase(C, 4032, HOURS);

cfg = struct( ...
    'Horizon',24, 'Epsilon',0.05, 'Kappa',1, 'Theta',400, ...
    'MaxHours',HOURS, 'ScenarioID',1, 'ScenarioSeed',1, ...
    'SolutionMethod','BON', 'ProgressHours',1e9, 'Verbose',false, ...
    'ChanceMode','on', 'ChanceSides','lower', ...
    'TrackSide','both', 'TrackBand',0, 'PriceMode','flat', ...
    'WorldKappa',1, 'PolicyKappa',1, ...
    'PowerModel','mccormick');

diu = realtimeSimulation(C, 'DIU', cfg);
ddu = realtimeSimulation(C, 'DDU', cfg);

% Exact backend gate: reconstruct every realized inflow from the active
% fitted mean and variance coefficients. This catches any future return to
% the legacy local-inflow AR chain.
P = readtable(fullfile(ROOT,'data','archx_params.csv'));
P.unit = string(P.unit);
for i=1:numel(C.units)
    p = P(P.unit==string(C.units{i}),:);
    assert(height(p)==1, 'missing fitted row for %s', C.units{i});
    if i==1
        observed=C.local(1:HOURS,i)+C.routedExo(1:HOURS);
        assert(max(abs(ddu.trajectory.total_inflow_raw(:,i)-observed))<1e-9, ...
            'MCN realized inflow differs from the observed boundary');
        assert(max(abs(diu.trajectory.total_inflow_raw(:,i)-observed))<1e-9, ...
            'MCN boundary differs between policies');
        continue
    end
    lastE2=0;
    initialTotal=C.local(1,i)+C.outObs(1,C.upstream(i));
    previousTotal=initialTotal;
    j=C.upstream(i);
    upstreamOutflow=ddu.trajectory.U(:,j)+ddu.trajectory.spill(:,j);
    for t=1:HOURS
        t0=t-1;
        if p.travel_lag_hours==0
            uLev=upstreamOutflow(t);
            if t==1, uPrev=C.outObs(1,j); else, uPrev=upstreamOutflow(t-1); end
        else
            % Match known_out exactly. Before lagged history exists, both
            % lookups use the same current Qprev fallback, so startup ramp
            % is zero rather than a difference of successive fallbacks.
            if t==1, qPrev=C.outObs(1,j); else, qPrev=upstreamOutflow(t-1); end
            tt=t0-p.travel_lag_hours;
            if tt>=0, uLev=upstreamOutflow(tt+1); else, uLev=qPrev; end
            if tt-1>=0, uPrev=upstreamOutflow(tt); else, uPrev=qPrev; end
        end
        assert(abs(ddu.trajectory.routed(t,i)-uLev)<1e-9, ...
            'routed release reconstruction differs at hour %d, unit %s', ...
            t,C.units{i});
        duRamp=abs(uLev-uPrev);
        variance=p.omega+p.alpha*lastE2+ ...
            p.gamma_release*max((uLev-p.release_min)/p.release_range,0)+ ...
            p.gamma_ramp*max((duRamp-p.ramp_min)/p.ramp_range,0);
        sigma=min(max(sqrt(max(variance,1e-12)),0.2*p.sigma_DIU),3*p.sigma_DIU);
        innovation=sigma*C.zseq(t,i);
        expected=p.a0+p.a1*previousTotal+p.b1*uLev+innovation;
        assert(abs(ddu.trajectory.total_inflow_raw(t,i)-expected)<1e-9, ...
            'simulated inflow differs from fitted model at hour %d, unit %s', ...
            t,C.units{i});
        previousTotal=ddu.trajectory.total_inflow_raw(t,i);
        lastE2=innovation^2;
    end
end

assert(all(isfinite(diu.trajectory.V(:))) && all(isfinite(ddu.trajectory.V(:))), ...
    'storage trajectory contains non-finite values');
assert(isfinite(diu.summary.energy_MWh) && isfinite(ddu.summary.energy_MWh), ...
    'summary energy is non-finite');
assert(diu.summary.total_inflow_raw_neg_hours == 0 && ...
       ddu.summary.total_inflow_raw_neg_hours == 0, ...
    'negative raw total inflow detected: DIU %d, DDU %d project-hours', ...
    diu.summary.total_inflow_raw_neg_hours, ...
    ddu.summary.total_inflow_raw_neg_hours);
assert(diu.summary.total_inflow_real_neg_hours == 0 && ...
       ddu.summary.total_inflow_real_neg_hours == 0, ...
    'negative realized total inflow detected: DIU %d, DDU %d project-hours', ...
    diu.summary.total_inflow_real_neg_hours, ...
    ddu.summary.total_inflow_real_neg_hours);

fprintf('PASS: release-and-ramp ARCH-X completed %d h for DIU and DDU.\n', HOURS);
fprintf('  MCN observed boundary and downstream fitted equations match exactly.\n');
fprintf('  energy MWh: DIU %.3f, DDU %.3f\n', ...
    diu.summary.energy_MWh, ddu.summary.energy_MWh);
fprintf('  raw negative total-inflow project-hours: DIU %d, DDU %d\n', ...
    diu.summary.total_inflow_raw_neg_hours, ...
    ddu.summary.total_inflow_raw_neg_hours);
fprintf('  minimum raw total inflow (kcfs): DIU %.3f, DDU %.3f\n', ...
    diu.summary.total_inflow_raw_min_kcfs, ...
    ddu.summary.total_inflow_raw_min_kcfs);
