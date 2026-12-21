%% ========================================================================
% RUN SETUP
% ========================================================================

function D = dispatchSetup(C, policy, cfg)
% Turn one case, policy and config into the setup a whole run needs
%
% Inputs:
%   C       - the case struct from dataload
%   policy  - 'DIU' or 'DDU'; selects whether sigma responds to decisions
%   cfg     - the run's options; every default is filled in here
%
% Outputs:
%   D       - a flat struct carrying the setup under the names the caller
%             uses, so realtimeSimulation restores its locals in one block
%
% Second of the three tiers, and the only one that reads cfg:
%
%   dataload(root,year,...)        once per sweep   -> C      the water year
%   dispatchSetup(C,policy,cfg)    once per job     -> D      this run's setup
%   realtimeDispatch(t,S,ctx)      once per hour    -> model  the hour's LP
%
% Everything here is fixed for the whole run: the horizon and unit scaling,
% the flat variable index map, the constraint rows and bounds whose
% coefficients do not depend on the real-time hour, the forecast-error model
% and its correlation, and the safety multiplier z. Nothing here looks at
% reservoir state, so a run that fails validation fails before hour 1.
%
% It is separate from dataload for a reason worth keeping: dataload is called
% ONCE per sweep and the result is sliced across a parfor of hundreds of jobs,
% while this depends on cfg and so must be rebuilt for every one of them.
% Folding the two together would reload the water year hundreds of times.
%
% See realtime.md.

%% 1. Dimensions, power model and solver switches

% n comes from the case, not a literal. It is 4 for every published run,
% so this is inert for them, but tileCase builds 8- and 12-unit cascades
% for the scalability study and a hardcoded 4 silently runs only the first
% four units -- then C.qLow (T x 8) meets V (T x 4) in the scoring below.
n = numel(C.units); H = cfg.Horizon; NV = 10; NR = 10;
% PowerModel: 'fixed' (default; head fixed at the implemented state for the
% whole look-ahead) or 'mccormick' (head linear in planned storage; the
% bilinear storage*release product is replaced by its McCormick envelope,
% exactly as in the paper, eq. (2)). The chance constraint, Sigma, SSH and
% all diagnostics are identical for both power models.
if ~isfield(cfg,'PowerModel'), cfg.PowerModel='fixed'; end
if ~isfield(cfg,'MeanForecast'), cfg.MeanForecast='paperform'; end
cfg.MeanForecast=validatestring(cfg.MeanForecast,{'paperform','ridge24'});
ridgeMean.active=false(1,n);
if strcmp(cfg.MeanForecast,'ridge24')
    ridgeMean=ridge24Forecast(C);
end
mcc=strcmpi(cfg.PowerModel,'mccormick');
if mcc, NV=11; NR=14; end
T = min([cfg.MaxHours, size(C.ref,1), size(C.zseq,1)]);
KAF = C.KAF; CPOW = C.CPOW;
if ~isfield(cfg,'SolutionMethod'), cfg.SolutionMethod='BON'; end
solutionMethod=upper(char(cfg.SolutionMethod));
if ~ismember(solutionMethod,{'BON','SSH'})
    error('SolutionMethod must be ''BON'' or ''SSH'' (received %s).',solutionMethod);
end
if ~isfield(cfg,'SSHMaxIterations'), cfg.SSHMaxIterations=20; end
if ~isfield(cfg,'SSHPhiTolerance'), cfg.SSHPhiTolerance=5e-4; end
if ~isfield(cfg,'SSHBoundaryTolerance'), cfg.SSHBoundaryTolerance=1e-5; end
if ~isfield(cfg,'SSHLookaheadHours'), cfg.SSHLookaheadHours=H; end
cfg.SSHLookaheadHours=max(1,min(cfg.SSHLookaheadHours,H));
if ~isfield(cfg,'SSHInteriorPoint'), cfg.SSHInteriorPoint='bonferroni'; end
% TrackBand: tracking deadband as a fraction of pool size. Deviations
% |V-ref| <= TrackBand*R are free; only the excess is penalized by Theta.
% TrackBand=0 (default) reproduces plain L1 tracking.
if ~isfield(cfg,'TrackBand'), cfg.TrackBand=0; end
% TrackSide: 'both' (default, symmetric L1) or 'below' (penalize only V<ref-band,
% so full pools are never pulled down toward the historical mean).
if ~isfield(cfg,'TrackSide'), cfg.TrackSide='both'; end
trackBelow=strcmpi(cfg.TrackSide,'below');
% Normalize by each reservoir's usable capacity, or use the mean capacity
% to give equal absolute storage deviations the same penalty at every dam.
if ~isfield(cfg,'TrackNormalization')
    cfg.TrackNormalization='capacity';
    if isfield(C,'physicalParams') && strcmp(C.physicalParams,'published')
        cfg.TrackNormalization='mean_capacity';
    end
end
cfg.TrackNormalization=validatestring(cfg.TrackNormalization,{'capacity','mean_capacity'});
trackCapacity=[C.sys.R];
if strcmp(cfg.TrackNormalization,'mean_capacity')
    trackCapacity(:)=mean(trackCapacity);
end
trackPenalty=cfg.Theta./trackCapacity;
if ~isfield(cfg,'ProgressHours'), cfg.ProgressHours=168; end
if ~isfield(cfg,'Verbose'), cfg.Verbose=true; end
% ChanceSides: 'lower' (default) enforces the chance constraint only on the
% P20 lower storage bound. The upper bound is the physical maximum, and any
% water above it is spilled by physical recourse, so an upper chance
% constraint only wastes risk budget. 'both' reproduces the original
% two-sided formulation (Bonferroni splits epsilon over 2n tails).
if ~isfield(cfg,'ChanceSides'), cfg.ChanceSides='lower'; end
lowerOnly=strcmpi(cfg.ChanceSides,'lower');
runTimer=tic;
scenarioID=NaN; scenarioSeed=NaN;
if isfield(cfg,'ScenarioID'), scenarioID=cfg.ScenarioID; end
if isfield(cfg,'ScenarioSeed'), scenarioSeed=cfg.ScenarioSeed; end

%% 2. Flat variable index map
% ix(unit,hour,var) addresses the single stacked decision vector; the
% variable and row codes below name its blocks.
VOL=1; REL=2; SPL=3; POW=4; TRK=5; RMP=6; SLO=7; SHI=8; MINSLK=9; WDEF=10;
RUP=1; RDN=2; RPOS=3; RNEG=4; RLO=5; RHI=6; RTP=7; RTN=8; RPW=9; RMIN=10;
PROD=11; MC1=11; MC2=12; MC3=13; MC4=14;   % McCormick only (NV=11, NR=14)
ix = @(i,k,v) ((i-1)*H + (k-1))*NV + v;
nvar = n*H*NV;

%% 3. Forecast-error model
% Release-and-ramp ARCH-X conditional variance.
%   sigma^2_{i,m} = omega_i(kappa) + alpha_i e^2_{i,m-1}
%                   + kappa*(gu_i*ut_{j} + gr_i*dut_{j})
% with ut the upstream release level and dut its absolute one-hour change,
% each min-max normalised on the estimation range. Inside the look-ahead
% e^2 is unknown for m>=2, so the
% standard multi-step recursion replaces it with sigma^2_{m-1}.
AX = struct();
axFile = fullfile(fileparts(mfilename('fullpath')), 'data','archx_params.csv');
Tax = readtable(axFile); Tax.unit = string(Tax.unit);
AX.a0=zeros(1,n); AX.a1=zeros(1,n); AX.b1=zeros(1,n); AX.tau=zeros(1,n);
AX.omega=zeros(1,n); AX.alpha=zeros(1,n); AX.gu=zeros(1,n); AX.gr=zeros(1,n);
AX.umin=zeros(1,n); AX.urng=ones(1,n);
AX.rmin=zeros(1,n); AX.rrng=ones(1,n);
AX.sbar=zeros(1,n); AX.ubar=zeros(1,n); AX.dbar=zeros(1,n);
for i=1:n
    % Replicas made by tileCase inherit their base project's parameters.
    baseUnit = regexprep(C.units{i}, '_\d+$', '');
    r = Tax(Tax.unit==string(baseUnit),:);
    assert(height(r) == 1, 'dispatchSetup:noArchXRow', ...
        'data/archx_params.csv has %d rows for "%s"; expected 1.', ...
        height(r), baseUnit);
    AX.a0(i)=r.a0; AX.a1(i)=r.a1; AX.b1(i)=r.b1;
    AX.tau(i)=r.travel_lag_hours;
    AX.omega(i)=r.omega; AX.alpha(i)=r.alpha; AX.gu(i)=r.gamma_release;
    AX.gr(i)=r.gamma_ramp;
    AX.umin(i)=r.release_min; AX.urng(i)=max(r.release_range,eps);
    AX.rmin(i)=r.ramp_min; AX.rrng(i)=max(r.ramp_range,eps);
    AX.sbar(i)=r.sigma_DIU;
    if i==1, up=C.upReleaseExo(1:T); else, up=C.outObs(1:T,i-1); end
    AX.ubar(i)=mean(max((up-AX.umin(i))/AX.urng(i),0));
    du=abs([0; diff(up)]);
    AX.dbar(i)=mean(max((du-AX.rmin(i))/AX.rrng(i),0));
end
sigDIU = AX.sbar;

%% 4. Belief knobs: Kappa, PolicyKappa, and the sigma evaluator
% PolicyKappa scales the whole sigma the optimizer assumes, the belief-side
% twin of WorldKappa. PolicyKappa = WorldKappa
% is an operator who knows the forecast is k times more uncertain than fitted;
% PolicyKappa = 1 is one who does not. Matches k_policy in Ning's code.
if ~isfield(cfg,'PolicyKappa'), cfg.PolicyKappa=1; end
if cfg.PolicyKappa~=1
    sigDIU = cfg.PolicyKappa*sigDIU;
end

% Conditional s.d. used everywhere below.
%   sigEval(i,uLev,duRamp,s2prev) -> [sigma, sigma^2]
sigCeil = 3.0*sigDIU;                     % ceiling, mirroring the 0.2*sigDIU floor
kap = cfg.Kappa; if strcmpi(policy,'DIU'), kap = 0; end
omgK = max(AX.omega + (1-kap)*(AX.gu.*AX.ubar + AX.gr.*AX.dbar), 1e-6);
sigEval = @(i,uLev,duRamp,s2p) forecastError(i,uLev,duRamp,s2p,AX,omgK,kap, ...
    cfg.PolicyKappa,0.2*sigDIU(i),sigCeil(i));

%% 5. Safety multiplier and the inflow-error correlation
% Bonferroni quantile for upper/lower limits at all four projects.
if lowerOnly
    nTails=n;      % one lower tail per project
else
    nTails=2*n;    % lower and upper tails per project
end
z = -sqrt(2)*erfcinv(2*(1-cfg.Epsilon/nTails));
% ChanceMode: 'on' (default) enforces the chance constraint; 'off' is the
% deterministic MPC benchmark (no safety margin, z=0). Epsilon is still used
% to score realised reliability, so metrics stay comparable.
if ~isfield(cfg,'ChanceMode'), cfg.ChanceMode='on'; end
% WorldKappa: severity of the REALIZED world (default 1 = the fitted DDU model).
% The realized error is e = WorldKappa * sigmaWorld(d) * z, i.e. z ~ K*N(0,R) in
% the flowchart notation. It is independent of cfg.Kappa, which sets only what
% the optimizer believes. WorldKappa>1 is a misspecification / stress test in
% which BOTH DIU and DDU are under-protective.
if ~isfield(cfg,'WorldKappa'), cfg.WorldKappa=1; end
if strcmpi(cfg.ChanceMode,'off'), z=0; end
if isfield(C,'Rcorr') && isequal(size(C.Rcorr),[n n])
    Rcorr=nearest_correlation_local(C.Rcorr);
else
    Rcorr=eye(n);
end
%% 6. Benchmark margin rules
% Selects how the predicted-storage row is protected. Every variant shares
% horizon, sampling period, power model, recourse, world and shock path and
% differs ONLY in this scalar, which is what makes the benchmark table one
% code path rather than four controllers.
%
%   'chance' (default) : z = Phi^-1(1 - eps/nTails), the paper's controller
%   'none'             : z = 0, deterministic MPC / certainty equivalence
%   'robust'           : z = cfg.Gamma, box or ellipsoidal robust MPC
%   'scenario'         : z = order statistic over cfg.NScen sampled paths,
%                        discarding cfg.NDiscard of them (Calafiore-Campi,
%                        Campi-Garatti). See scenarioMargin.m.
%
% PLACED HERE, not beside the ChanceMode line, because 'scenario' needs
% Rcorr, which is built just above. cfg.Epsilon is deliberately untouched in
% every case so realised reliability is still scored on the same axis.
%
% 'robust' and 'scenario' DECOUPLE the multiplier from epsilon. That is the
% entire point of both benchmarks: neither carries a calibrated probability,
% so whatever reliability they deliver is whatever the hydrology hands back.
% Do NOT derive Gamma or the sample size from epsilon to make them "fair" --
% that collapses them onto Bonferroni and destroys the comparison.
%
% Ordering note: ChanceMode='off' has already zeroed z above and
% MarginRule='chance' leaves it zeroed, so pre-existing configs are
% unaffected.
if ~isfield(cfg,'MarginRule'), cfg.MarginRule='chance'; end
marginRule=lower(char(cfg.MarginRule));
switch marginRule
    case 'chance'
        % leave z exactly as computed above
    case 'none'
        z=0;
    case 'robust'
        assert(isfield(cfg,'Gamma') && isscalar(cfg.Gamma) && ...
               isfinite(cfg.Gamma) && cfg.Gamma>=0, ...
            ['MarginRule ''robust'' needs a finite scalar cfg.Gamma >= 0. ' ...
             'Gamma is the size of the uncertainty set, NOT a probability.']);
        z=cfg.Gamma;
    case 'scenario'
        assert(isfield(cfg,'NScen') && isscalar(cfg.NScen) && cfg.NScen>=1, ...
            'MarginRule ''scenario'' needs cfg.NScen >= 1 (samples)');
        nDisc=0;
        if isfield(cfg,'NDiscard') && ~isempty(cfg.NDiscard), nDisc=cfg.NDiscard; end
        scenSeed=20260928;
        if isfield(cfg,'ScenSeed') && ~isempty(cfg.ScenSeed), scenSeed=cfg.ScenSeed; end
        % Deliberately NOT seeded from ScenarioID: the multiplier is a
        % property of the sampling design, not of the inflow scenario, so
        % every scenario in an arm must use the identical z or the arm is
        % not internally paired.
        % NOTE the horizon is NOT passed. the chance constraint is
        % per look-ahead step (nTails = n, one lower tail per project), so
        % the scenario statistic is the max over UNITS only. Maxing over
        % units and steps would enforce a joint-over-the-horizon constraint
        % nobody asked for and inflate z from 2.23 to 2.94 at eps = 0.05.
        [z,scenInfo]=scenarioMargin(n,Rcorr,cfg.NScen,nDisc,scenSeed); %#ok<ASGLU>
    otherwise
        error('realtimeSimulation:badMarginRule', ...
            'unknown cfg.MarginRule ''%s'' (chance | none | robust | scenario)', ...
            marginRule);
end

% Built once per run: exact closed form when Rcorr is the identity,
% deterministic fixed-lattice evaluator otherwise.
%% 7. Joint-probability evaluator
probCache=sshProbabilityCache(Rcorr);

%% 8. Rows and bounds that do not change with the hour
Aeq = sparse(n*H,nvar); Aub0 = sparse(NR*n*H,nvar);
lb = -inf(nvar,1); ub = inf(nvar,1);
varNames = cell(nvar,1);
rowNames = cell(n*H+NR*n*H,1);
varLabels = {'V','release','spill','power','tracking','ramp', ...
    'lowSlack','highSlack','minReleaseSlack','forecastWaterDeficit'};
rowLabels = {'rampUp','rampDown','rampAbsPos','rampAbsNeg', ...
    'storageLow','storageHigh','trackPos','trackNeg','powerLimit', ...
    'minimumRelease'};
if mcc
    varLabels{end+1}='product';
    rowLabels=[rowLabels {'mcLower1','mcLower2','mcUpper1','mcUpper2'}];
end
for i = 1:n
    p = C.sys(i);
    % Coefficients of planned upstream outflow in the fitted total-inflow
    % recursion. Constants (the lagged observed inflow and any upstream
    % outflow before this horizon) are supplied in realtimeDispatch.
    qPlanCoeff=zeros(H,H);
    for k = 1:H
        r=(i-1)*H+k; b=(r-1)*NR;
        rowNames{r}=sprintf('balance_%s_h%02d',C.units{i},k);
        for v=1:NV
            varNames{ix(i,k,v)}=sprintf('%s_%s_h%02d', ...
                varLabels{v},C.units{i},k);
        end
        for rr=1:NR
            rowNames{n*H+b+rr}=sprintf('%s_%s_h%02d', ...
                rowLabels{rr},C.units{i},k);
        end
        Aeq(r,ix(i,k,VOL))=1;
        Aeq(r,ix(i,k,REL))=1;
        Aeq(r,ix(i,k,SPL))=1;
        % Emergency forecast-water correction enters as additional supply.
        Aeq(r,ix(i,k,WDEF))=-1;
        if k>1, Aeq(r,ix(i,k-1,VOL))=-1; end
        j=C.upstream(i);
        if ridgeMean.active(i)
            own=1:min(k-1,size(ridgeMean.own,2));
            if ~isempty(own)
                qPlanCoeff(k,:)=ridgeMean.own(i,own)*qPlanCoeff(k-own,:);
            end
            planned=k-ridgeMean.releaseLag(i,:);
            inside=planned>=1;
            qPlanCoeff(k,planned(inside))=qPlanCoeff(k,planned(inside))+ ...
                ridgeMean.release(i,inside);
        else
            if k>1
                qPlanCoeff(k,:)=AX.a1(i)*qPlanCoeff(k-1,:);
            end
            src=(k-1)-AX.tau(i);
            if j>0 && src>=0
                qPlanCoeff(k,src+1)=qPlanCoeff(k,src+1)+AX.b1(i);
            end
        end
        if j>0
            for m=find(qPlanCoeff(k,:)~=0)
                Aeq(r,ix(j,m,REL))=Aeq(r,ix(j,m,REL))-qPlanCoeff(k,m);
                Aeq(r,ix(j,m,SPL))=Aeq(r,ix(j,m,SPL))-qPlanCoeff(k,m);
            end
        end

        Aub0(b+RPW,ix(i,k,POW))=1;
        Aub0(b+RUP,ix(i,k,REL))=1;
        Aub0(b+RDN,ix(i,k,REL))=-1;
        Aub0(b+RPOS,ix(i,k,REL))=1;
        Aub0(b+RPOS,ix(i,k,RMP))=-1;
        Aub0(b+RNEG,ix(i,k,REL))=-1;
        Aub0(b+RNEG,ix(i,k,RMP))=-1;
        if k>1
            Aub0(b+RUP,ix(i,k-1,REL))=-1;
            Aub0(b+RDN,ix(i,k-1,REL))=1;
            Aub0(b+RPOS,ix(i,k-1,REL))=-1;
            Aub0(b+RNEG,ix(i,k-1,REL))=1;
        end
        Aub0(b+RLO,ix(i,k,VOL))=-1;
        Aub0(b+RLO,ix(i,k,SLO))=-1;
        Aub0(b+RHI,ix(i,k,VOL))=1;
        Aub0(b+RHI,ix(i,k,SHI))=-1;
        Aub0(b+RTP,ix(i,k,VOL))=1;
        Aub0(b+RTP,ix(i,k,TRK))=-1;
        Aub0(b+RTN,ix(i,k,VOL))=-1;
        Aub0(b+RTN,ix(i,k,TRK))=-1;
        % release + emergency slack >= minimum release
        Aub0(b+RMIN,ix(i,k,REL))=-1;
        Aub0(b+RMIN,ix(i,k,MINSLK))=-1;
        if mcc
            % McCormick envelope for w = V*release, V in [0,R], release in
            % [yL,yU]. Storage coefficients (yL, yU) and right-hand sides
            % are set every rolling hour from the ramp-reachable bounds.
            Aub0(b+MC1,ix(i,k,PROD))=-1;
            Aub0(b+MC2,ix(i,k,REL))= p.R; Aub0(b+MC2,ix(i,k,PROD))=-1;
            Aub0(b+MC3,ix(i,k,REL))=-p.R; Aub0(b+MC3,ix(i,k,PROD))= 1;
            Aub0(b+MC4,ix(i,k,PROD))= 1;
        end

        lb(ix(i,k,VOL))=0; ub(ix(i,k,VOL))=p.R;
        lb(ix(i,k,REL))=0; ub(ix(i,k,REL))=p.umax*KAF;
        lb(ix(i,k,SPL))=0;
        lb(ix(i,k,POW))=0; ub(ix(i,k,POW))=p.pmax;
        lb(ix(i,k,TRK))=0; lb(ix(i,k,RMP))=0;
        lb(ix(i,k,SLO))=0; lb(ix(i,k,SHI))=0;
        % Zero upper bound keeps the original minimum release hard.
        % It is unlocked only after the original LP is proven infeasible.
        lb(ix(i,k,MINSLK))=0; ub(ix(i,k,MINSLK))=0;
        lb(ix(i,k,WDEF))=0; ub(ix(i,k,WDEF))=0;
        if mcc
            lb(ix(i,k,PROD))=0; ub(ix(i,k,PROD))=p.R*p.umax*KAF;
        end
    end
end

%% 9. Pack
% Returned under the names the caller already uses, so realtimeSimulation
% restores its locals in one block and the simulation below it is
% untouched by this split.

% dimensions and unit scaling
D.n=n; D.H=H; D.T=T; D.NR=NR;
D.nvar=nvar; D.KAF=KAF; D.CPOW=CPOW; D.mcc=mcc;

% flat index map: ix(unit,hour,var), the variable codes, and the row codes
D.ix=ix; D.VOL=VOL; D.REL=REL; D.SPL=SPL;
D.POW=POW; D.TRK=TRK; D.RMP=RMP; D.SLO=SLO;
D.SHI=SHI; D.MINSLK=MINSLK; D.WDEF=WDEF; D.PROD=PROD;
D.RUP=RUP; D.RDN=RDN; D.RPOS=RPOS; D.RNEG=RNEG;
D.RLO=RLO; D.RHI=RHI; D.RTP=RTP; D.RTN=RTN;
D.RPW=RPW; D.RMIN=RMIN; D.MC1=MC1; D.MC2=MC2;
D.MC3=MC3; D.MC4=MC4;

% rows and bounds whose coefficients never change with the hour
D.Aeq=Aeq; D.Aub0=Aub0; D.lb=lb; D.ub=ub;
D.varNames=varNames; D.rowNames=rowNames;

% forecast-error model, correlation and the safety multiplier
D.sigEval=sigEval; D.sigDIU=sigDIU; D.AX=AX; D.Rcorr=Rcorr;
D.ridgeMean=ridgeMean;
D.probCache=probCache; D.z=z;

% resolved switches; cfg comes back because every default is filled in above
D.cfg=cfg; D.solutionMethod=solutionMethod; D.marginRule=marginRule; D.lowerOnly=lowerOnly;
D.trackBelow=trackBelow;
D.trackPenalty=trackPenalty;

% run bookkeeping
D.runTimer=runTimer; D.scenarioID=scenarioID; D.scenarioSeed=scenarioSeed;

end


function ridge = ridge24Forecast(C)
% Historical hourly Ridge24 mean from fitInflowFullYear.py at 2b29a68.
% Rows contain the intercept, 24 own-inflow lags, and three release lags.
% Clipped predictions reproduce the archived CSV to its printed precision.
units={'JDA','TDA','BON'};
releaseLags=[9 10 11; 1 2 3; 3 4 5];
coefs=[
    0.2422556970629159, ...
    1.120746758751753, -0.231434581005668, -0.009129262199220141, -0.004690432441715541, ...
    -0.004956926969326848, -0.02671501219617791, -0.02952233784540353, -0.02662365068529, ...
    0.06508141046534868, 0.0006172860444470579, 0.01556348672161795, 0.01556628857665177, ...
    -0.01286978469058944, -0.01749456623660166, -0.01029469693623166, -0.05393532863359744, ...
    0.02530520557287778, 0.01839793700223613, 0.02234139177755464, 0.008450664575701847, ...
    0.01049563727435877, 0.03165185898832391, 0.1389444751278079, -0.0786083388466515, ...
    0.01957648260667124, 0.006953731378657013, 0.005485361166350418;
    0.5197481112130049, ...
    0.8971439962658593, -0.1578852684660344, 0.02877378844337897, -0.0118839996142731, ...
    -0.01417420011563672, -0.03312761534511136, -0.0145582561815804, -0.0008495837958354141, ...
    0.05319990164990807, 0.007907279369732723, 0.01585622608578623, -0.009116694904583226, ...
    0.003315788588405675, -0.01981390807385306, -0.002723607092932601, -0.05251301436383466, ...
    0.02447719198725573, 0.01244897241326702, 0.01294585880707046, 0.01514866792733991, ...
    0.002141103874193734, 0.02506730861104867, 0.1308420084592872, -0.08391526057813853, ...
    0.366152226820402, -0.2153375442538208, 0.00757300683888317;
    0.3062949697103079, ...
    1.233372972137877, -0.3009718736025964, 0.0043671783612697, -0.006836753583701906, ...
    -0.01495384288055935, -0.02616896218525019, 0.002462226043392721, -0.01315425256351184, ...
    0.03047101349657809, 0.01889004249319745, 0.0005208732914564611, 0.007523041200855056, ...
    -0.003823321889589596, -0.004247878972719847, -0.02447321987876884, -0.005019776969905916, ...
    0.01339631383046609, 0.006440786680984323, 0.01249212824346466, 0.004584867303565173, ...
    0.01846936530066173, 0.02785399315485643, 0.09847428290231343, -0.1017116184571851, ...
    0.02864034608470827, -0.009154015705707973, 0.001841864191462914
];
n=numel(C.units);
ridge.active=false(1,n);
ridge.intercept=zeros(1,n);
ridge.own=zeros(n,24);
ridge.release=zeros(n,3);
ridge.releaseLag=zeros(n,3);
for i=1:n
    baseUnit=regexprep(C.units{i},'_[0-9]+$','');
    r=find(strcmp(baseUnit,units),1);
    if isempty(r)
        continue  % McNary retains its current forecast
    end
    ridge.active(i)=true;
    ridge.intercept(i)=coefs(r,1);
    ridge.own(i,:)=coefs(r,2:25);
    ridge.release(i,:)=coefs(r,26:28);
    ridge.releaseLag(i,:)=releaseLags(r,:);
end
end


function R=nearest_correlation_local(R)
R=(R+R')/2; R(~isfinite(R))=0;
R(1:size(R,1)+1:end)=1;
[Q,D]=eig(R); D=diag(max(diag(D),1e-10)); R=Q*D*Q';
d=sqrt(max(diag(R),1e-12)); R=R./(d*d');
R=(R+R')/2; R(1:size(R,1)+1:end)=1;
end
