% GA_EXHAUSTIVE_1FBS2MBS  Exhaustive landscape sweep for the 1 FBS - 2 MBS setting.
%
% Purpose
%   Brute-force the entire implemented decision space of the scenario-2 world
%   (X-Y-Z code 1-2-1) to map the fitness landscape and surface candidate
%   regions for the best solution -- a ground-truth reference the GA can be
%   validated against. This is the two-macro sibling of ga_exhaustive_1fbs1mbs.m
%   and shares its design and (verbatim) physics helpers.
%
% Variables covered (see the printed VARIABLE COVERAGE report at the end):
%   FBS x        [0, W=4000] m      grid, STEP_XY
%   FBS y        [0, H=3000] m      grid, STEP_XY
%   FBS z height [20, 150]  m       grid, Z_VALS
%   FBS power    [30, 33.5] dBm     grid, POWER_VALS
%   FBS on/off   {0, 1}             both states
%   MBS1 CapacityOn {0, 1}          both states (macro-1 capacity carrier toggle)
%   MBS2 CapacityOn {0, 1}          both states (macro-2 capacity carrier toggle)
%   gene 6 (FBS band flag)          FIXED at 0 (coverage) -- gaControlsFbsBand=false.
%   gamma (power-penalty exponent)  re-scored for every value in GAMMAS (free).
%
% What changes vs the 1-MBS version
%   * Two fixed base macros at the scenario-2 coordinates (matches
%     ga_experiment.scenarios(2): xs=[1000 3500], ys=[1000 2200], W/H=4000/3000).
%   * Four fixed MBS power vectors instead of two (coverage + capacity per macro).
%   * eval_fast generalizes same-band interference: band-0 (coverage) now sums
%     FBS + BOTH macro coverage carriers; band-1 (capacity) is the OTHER macro's
%     capacity carrier. Serving/tie order follows build_mbs_slots + bsBandIds:
%     [FBS, MBS1_cov, MBS1_cap, MBS2_cov, MBS2_cap].
%   * Capacity sweep is 2^2 = 4 combos; controlledPower charges (cap1+cap2)*mbsPower;
%     maxPowerTotal = max FBS + numBaseMbs*mbsPower, all in mW (mirrors evaluatePopulation).
%
% Tractability
%   The only expensive op is the QuaDRiGa FBS power map, which depends ONLY on
%   (x, y, z) -- and is UNCHANGED by adding a macro. Transmit power scales the
%   received map linearly, so it is a cheap post-multiply (the law is VALIDATED
%   at runtime, not assumed). FBS on/off and both MBS capacity carriers are
%   handled by trivial arithmetic on the cached maps. So we compute Nx*Ny*Nz FBS
%   maps once, then sweep everything else for free. NOTE: scenario 2 is a 4x
%   larger area than scenario 1, so at equal STEP_XY the FBS tensor is ~16x
%   heavier (4x more grid points x 4x more pixels/map). STEP_XY=40 over this
%   4 km span reproduces the same grid size as the 1-MBS run did at 20 m.
%
% Faithfulness
%   calculate_power / sample_nearest below are verbatim copies of the local
%   functions in SINREvaluation.m, and the SINR / connection / rate / fitness
%   math mirrors calculate_power_iterator + evaluatePopulation exactly. A
%   post-run validation re-evaluates sampled grid points through the real
%   evaluatePopulation and asserts the fast evaluator agrees.
%
% Outputs (under OUTDIR):
%   tensor cache   cache_exhaustive/<key>_z<zi>.mat   resumable per-height slice
%                  (transient numeric working cache; safe to delete post-run)
%   results.csv    full landscape: every config + metrics + per-gamma fitness
%   run_config.json  the sweep configuration
%   ranked_by_*.csv  top-K rows by connected users and by fitness(gamma=0)
%   figures/       x-y heatmaps per height

clearvars; clc;

% QuaDRiGa on path (override per-machine via GA_QUADRIGA_PATH)
qpath = getenv('GA_QUADRIGA_PATH');
if isempty(qpath), qpath = fullfile(getenv('HOME'), 'Documents', 'MATLAB', 'quadriga_src'); end
if exist(qpath,'dir') && ~exist('qd_simulation_parameters','class'), addpath(qpath); end

%% ======================= CONFIG =======================================
SMOKE_TEST = false;   % true -> coarse fast end-to-end check; false -> full run

% World (scenario 2 / code 1-2-1) -- do not change without reason.
W = 4000; H = 3000;
mbsXs       = [1000, 3500];       % world x of the two base macros (ga_experiment scen 2)
mbsYs       = [1000, 2200];       % world y of the two base macros
numBaseMbs  = numel(mbsXs);
mbsHeight   = 25;
mbsPower    = 43;                 % dBm per band, per macro (QuaDRiGa reads dBm)
maxUsers    = 1000;
sinrThreshold = 5;               % dB
scenario    = '3GPP_38.901_UMa_LOS';
mapMode     = 'quick';
ueHeight    = 1.5;
noise_power = 1e-11;             % matches SINREvaluation calculate_power_iterator

% Fitness weights (mirror makeConfig '1-2-1' defaults; gamma swept separately)
beta        = 0.8;
fbsWeight   = 0.4;
fbsExponent = 1.0;
powerIncludesMacroCapacity = true;
GAMMAS      = [0.0 0.1 0.2 0.4 0.6 0.8 1.0];

% Search grid
% -------------------------------------------------------------------------
% STEP_XY is THE cost knob. Over the 4000x3000 scenario-2 area:
%   40 m -> 101 x 76 = 7,676 FBS positions (== the 1-MBS run's grid size);
%           ~4x the 1-MBS Phase-1 time (maps are 4x larger), ~400 MB results.csv.
%   20 m -> 201 x 151 = 30,351 positions; ~16x Phase-1 time, ~1.5 GB results.csv,
%           and ~4x the eval memory. Use only if you want the finest reference.
% -------------------------------------------------------------------------
if SMOKE_TEST
    STEP_XY    = 400;
    Z_VALS     = [20 80 150];
    POWER_VALS = [30 33.5];
else
    STEP_XY    = 40;                          % see note above (40 recommended; 20 = finest)
    Z_VALS     = [20 30 50 80];          % 5 heights (fine x-y, coarser in z) -> ~28 h

    POWER_VALS = linspace(30, 33.5, 8);
end
POWER_REF = 10.5;                             % dBm of the SAVED FBS maps (ref10.50): reused and rescaled to POWER_VALS

LOSS_DB   = building_loss_db();                 % set in building_loss.json; 0 = off
lossGain  = 10^(-LOSS_DB/10);                 % applied to received power, not to the saved maps
lossTag   = '';
if LOSS_DB > 0, lossTag = sprintf('_loss%gdb', LOSS_DB); end

NUM_WORKERS = 5;     % 4km maps spike several GB each; 5 workers keeps peak RAM well under 26GB (no swap)
OUTDIR   = fullfile(pwd, ['ga_exhaustive_results_1fbs2mbs_typical_dbm_mw' lossTag]);   % old results stay in ga_exhaustive_results_1fbs2mbs
TENSDIR  = fullfile(pwd, 'cache_exhaustive');
if ~exist(OUTDIR,'dir'), mkdir(OUTDIR); end
if ~exist(TENSDIR,'dir'), mkdir(TENSDIR); end

%% ======================= WORLD BUILD ==================================
fprintf('[world] building scenario-2 (1 FBS - 2 MBS) world...\n');
freqs = band_frequencies();
fbsCovAnt = setup_antenna(freqs.coverage);          % FBS pinned to coverage band
mbsAntenna = [setup_antenna(freqs.coverage), setup_antenna(freqs.capacity)];

% Fixed macros -> pack -> legacy x<->y row swap (matches ga_experiment train).
[mbs_params, antennaObjectMbs, ~, ~] = pack_mbs_params(mbsXs, mbsYs, mbsHeight, mbsPower, mbsAntenna);
tmp = mbs_params(1,:); mbs_params(1,:) = mbs_params(2,:); mbs_params(2,:) = tmp;  % x<->y swap

extraBs = [];
[mbs_params, antennaObjectMbs, containsMbs, numMbs] = ...
    append_fixed_bs(mbs_params, antennaObjectMbs, extraBs, mbsAntenna);
mbsBandPolicy = struct('siteIsBaseMbs', true(1,numMbs), 'siteFixedBand', zeros(1,numMbs));
assert(numMbs == numBaseMbs, 'Expected %d base macros, got %d.', numBaseMbs, numMbs);

subset = struct('xmin',0,'xmax',W,'ymin',0,'ymax',H);
mbsCache = precompute_mbs_power_maps(mbs_params, antennaObjectMbs, subset, ...
    scenario, mapMode, ueHeight, TENSDIR);
fprintf('[world] MBS1 at (x=%.0f, y=%.0f), MBS2 at (x=%.0f, y=%.0f). mbsCache %dx%d.\n', ...
    mbs_params(2,1), mbs_params(1,1), mbs_params(2,2), mbs_params(1,2), ...
    size(mbsCache,1), size(mbsCache,2));

% Fixed seed-0 user demand map (isolated stream -> matches SINREvaluation default path)
user_positions = generate_user_positions_seed0(0, W, 0, H, maxUsers);

% MBS received power at the users. Coverage carriers (band 1) always transmit;
% capacity carriers (band 2) are toggled per macro in the sweep.
P_mbs1_cov = lossGain * sample_nearest(mbsCache(1,1).map, user_positions);   % macro 1, coverage
P_mbs2_cov = lossGain * sample_nearest(mbsCache(1,2).map, user_positions);   % macro 2, coverage
P_mbs1_cap = lossGain * sample_nearest(mbsCache(2,1).map, user_positions);   % macro 1, capacity
P_mbs2_cap = lossGain * sample_nearest(mbsCache(2,2).map, user_positions);   % macro 2, capacity

%% =============== VALIDATE THE POWER-SCALING LAW =======================
% Received power vs tx_power: check whether it follows the dBm law
% (P propto 10^(dp/10)) or a linear-Watt law (P propto p/pref). Hard error
% if neither fits -- we never silently apply a wrong physics scaling.
vx = mbsXs(1) + 137; vy = mbsYs(1) - 91; vz = 60;
v_lo = sample_nearest(calculate_power(fbsCovAnt, vx, vy, vz, POWER_REF,       0,W,0,H), user_positions);
v_hi = sample_nearest(calculate_power(fbsCovAnt, vx, vy, vz, POWER_VALS(end), 0,W,0,H), user_positions);
r = median(v_hi(v_lo>0) ./ v_lo(v_lo>0));
r_dbm = 10^((POWER_VALS(end)-POWER_REF)/10);   r_lin = POWER_VALS(end)/POWER_REF;   % checked over the full rescaling range
if abs(r - r_dbm)/r_dbm < 0.02
    powerScale = @(p) 10.^((p - POWER_REF)/10);          % dBm law
    fprintf('[validate] power law = dBm (ratio %.3f ~ %.3f). OK.\n', r, r_dbm);
elseif abs(r - r_lin)/r_lin < 0.02
    powerScale = @(p) (p ./ POWER_REF);                  % linear-Watt law
    fprintf('[validate] power law = linear (ratio %.3f ~ %.3f). OK.\n', r, r_lin);
else
    error('Power-scaling law unrecognized (ratio %.4f; dBm=%.4f lin=%.4f). Aborting.', r, r_dbm, r_lin);
end

%% ======================= PHASE 1: FBS TENSOR ==========================
x_grid = 0:STEP_XY:W;   Nx = numel(x_grid);
y_grid = 0:STEP_XY:H;   Ny = numel(y_grid);
Nz = numel(Z_VALS);     Ng = Nx*Ny;   U = maxUsers;
tensorKey = sprintf('fbs2_%dx%d_step%d_ref%.2f_u%d', Nx, Ny, STEP_XY, POWER_REF, U);
fprintf('[phase1] FBS tensor: %d x %d positions x %d heights = %d maps.\n', Nx, Ny, Nz, Ng*Nz);

startPool(NUM_WORKERS);
[XX, YY] = ndgrid(x_grid, y_grid);      % [Nx x Ny]
xv = XX(:); yv = YY(:);                 % Ng x 1

for zi = 1:Nz
    zval = Z_VALS(zi);
    sliceFile = fullfile(TENSDIR, sprintf('%s_z%03.0f.mat', tensorKey, zval));
    if exist(sliceFile,'file')
        fprintf('[phase1] z=%.0f cached, skip.\n', zval);
        continue;
    end
    fprintf('[phase1] z=%.0f computing %d maps...\n', zval, Ng);
    sliceP = zeros(Ng, U, 'single');
    ant = fbsCovAnt;
    parfor g = 1:Ng
        P = calculate_power(ant, xv(g), yv(g), zval, POWER_REF, 0, W, 0, H);
        sliceP(g,:) = single(sample_nearest(P, user_positions));
    end
    save(sliceFile, 'sliceP', 'x_grid', 'y_grid', 'zval', '-v7.3');
    fprintf('[phase1] z=%.0f done -> %s\n', zval, sliceFile);
end

%% ======================= PHASE 2: SWEEP ===============================
% Columns of the results matrix R:
COL = struct('x',1,'y',2,'z',3,'power',4,'status',5,'mbs1cap',6,'mbs2cap',7, ...
    'connected',8,'fbs',9,'mbscov',10,'mbscap_u',11,'fbsshare',12, ...
    'ctrlpower',13,'sumrate',14,'avgrate',15);
nBaseCols = 15;
gammaCols = nBaseCols + (1:numel(GAMMAS));
Ncols = nBaseCols + numel(GAMMAS);

% maxPowerTotal in evaluatePopulation is the FBS power UPPER BOUND plus
% (if charged) EVERY base-macro capacity carrier, all in mW. Matches
% maxPowerTotal there for scenario 2.
maxPowerTotal = dbm_to_mw(max(POWER_VALS)) + (powerIncludesMacroCapacity * numBaseMbs * dbm_to_mw(mbsPower));

% Capacity combos: each macro's capacity carrier independently on/off (2^2 = 4).
capCombos = [0 0; 1 0; 0 1; 1 1];
nCombos   = size(capCombos,1);

nGridRows = Ng*Nz*numel(POWER_VALS)*nCombos;   % status=1 x cap combos
R = zeros(nGridRows + nCombos, Ncols);         % + baseline (status=0) rows, one per combo
row = 0;

fprintf('[phase2] sweeping %d grid combinations...\n', nGridRows);
for zi = 1:Nz
    zval = Z_VALS(zi);
    slice = load(fullfile(TENSDIR, sprintf('%s_z%03.0f.mat', tensorKey, zval)));
    sliceP = double(slice.sliceP);       % Ng x U at POWER_REF
    for ci = 1:nCombos
        cap1 = capCombos(ci,1);  cap2 = capCombos(ci,2);
        for pIdx = 1:numel(POWER_VALS)
            pval = POWER_VALS(pIdx);
            S_fbs = sliceP .* (powerScale(pval) * lossGain);            % Ng x U
            [tot, fbsC, covC, capC, sumRate] = eval_fast2( ...
                S_fbs, P_mbs1_cov, P_mbs2_cov, P_mbs1_cap, P_mbs2_cap, ...
                cap1, cap2, noise_power, sinrThreshold);

            ctrlPower = dbm_to_mw(pval) + ((cap1+cap2)*powerIncludesMacroCapacity*dbm_to_mw(mbsPower));   % mW
            fbsShare  = fbsC ./ max(tot,1);
            avgRate   = sumRate ./ max(tot,1);  avgRate(tot==0) = NaN;

            idx = row + (1:Ng);
            R(idx, COL.x)        = xv;
            R(idx, COL.y)        = yv;
            R(idx, COL.z)        = zval;
            R(idx, COL.power)    = pval;
            R(idx, COL.status)   = 1;
            R(idx, COL.mbs1cap)  = cap1;
            R(idx, COL.mbs2cap)  = cap2;
            R(idx, COL.connected)= tot;
            R(idx, COL.fbs)      = fbsC;
            R(idx, COL.mbscov)   = covC;
            R(idx, COL.mbscap_u) = capC;
            R(idx, COL.fbsshare) = fbsShare;
            R(idx, COL.ctrlpower)= ctrlPower;
            R(idx, COL.sumrate)  = sumRate;
            R(idx, COL.avgrate)  = avgRate;
            R(idx, gammaCols)    = fitnessCols(tot, fbsShare, ctrlPower, ...
                maxPowerTotal, maxUsers, beta, fbsWeight, fbsExponent, GAMMAS);
            row = row + Ng;
        end
    end
    fprintf('[phase2] z=%.0f done (%d/%d rows).\n', zval, row, nGridRows);
end

% Baseline rows: FBS off (status=0). Result depends only on (cap1,cap2).
for ci = 1:nCombos
    cap1 = capCombos(ci,1);  cap2 = capCombos(ci,2);
    [tot, fbsC, covC, capC, sumRate] = eval_fast2( ...
        zeros(1,U), P_mbs1_cov, P_mbs2_cov, P_mbs1_cap, P_mbs2_cap, ...
        cap1, cap2, noise_power, sinrThreshold);
    row = row + 1;
    ctrlPower = (cap1+cap2)*powerIncludesMacroCapacity*dbm_to_mw(mbsPower);   % mW, FBS off = 0
    fbsShare  = fbsC/max(tot,1);
    R(row, [COL.x COL.y COL.z COL.power]) = NaN;
    R(row, COL.status)=0; R(row, COL.mbs1cap)=cap1; R(row, COL.mbs2cap)=cap2;
    R(row, COL.connected)=tot; R(row, COL.fbs)=fbsC; R(row, COL.mbscov)=covC; R(row, COL.mbscap_u)=capC;
    R(row, COL.fbsshare)=fbsShare; R(row, COL.ctrlpower)=ctrlPower;
    R(row, COL.sumrate)=sumRate;
    if tot>0, R(row, COL.avgrate)=sumRate/tot; else, R(row, COL.avgrate)=NaN; end
    R(row, gammaCols) = fitnessCols(tot, fbsShare, ctrlPower, maxPowerTotal, maxUsers, beta, fbsWeight, fbsExponent, GAMMAS);
end
R = R(1:row, :);

%% ======================= PHASE 3: SAVE + RANK =========================
colNames = [{'x','y','z','power','power_status','mbs1_capacity','mbs2_capacity', ...
    'connected','fbs_connected','mbs_cov_connected','mbs_cap_connected','fbs_share', ...
    'controlled_power','sum_rate','avg_rate'}, ...
    arrayfun(@(g) sprintf('fitness_gamma_%g',g), GAMMAS, 'UniformOutput', false)];
cfg = struct('W',W,'H',H,'STEP_XY',STEP_XY,'Z_VALS',Z_VALS,'POWER_VALS',POWER_VALS, ...
    'POWER_REF',POWER_REF,'GAMMAS',GAMMAS,'beta',beta,'fbsWeight',fbsWeight, ...
    'fbsExponent',fbsExponent,'sinrThreshold',sinrThreshold,'maxUsers',maxUsers, ...
    'numBaseMbs',numBaseMbs,'maxPowerTotal',maxPowerTotal, ...
    'mbsX',[mbs_params(2,1) mbs_params(2,2)],'mbsY',[mbs_params(1,1) mbs_params(1,2)], ...
    'smoke',SMOKE_TEST, ...
    'mbsPower_dBm',mbsPower,'buildingLoss_dB',LOSS_DB,'costPowerUnit','mW');
fid = fopen(fullfile(OUTDIR,'run_config.json'),'w');
fprintf(fid, '%s', jsonencode(cfg, 'PrettyPrint', true)); fclose(fid);

T = array2table(R, 'VariableNames', colNames);
writetable(T, fullfile(OUTDIR,'results.csv'));    % full landscape (CSV, no .mat)
gridT = T(T.power_status==1, :);
[~, oi] = sort(gridT.connected, 'descend');   topConn = gridT(oi(1:min(2000,height(gridT))), :);
[~, oi] = sort(gridT.fitness_gamma_0, 'descend'); topFit = gridT(oi(1:min(2000,height(gridT))), :);
writetable(topConn, fullfile(OUTDIR,'ranked_by_connected.csv'));
writetable(topFit,  fullfile(OUTDIR,'ranked_by_fitness_g0.csv'));

%% ======================= PHASE 4: VALIDATION =========================
% Re-evaluate a few sampled grid points AND the best point through the REAL
% evaluatePopulation and assert the fast evaluator agrees on connected users.
fprintf('[validate] cross-checking fast evaluator against evaluatePopulation...\n');
setappdata(0,'GA_LEGACY_USER_RNG',false);
bounds = [repmat([0 W;0 H;20 150;30 33.5;0 1;0 1],1,1); repmat([0 1],numMbs,1)];
wp = struct('beta',beta,'gamma',0.0,'fbsWeight',fbsWeight,'fbsExponent',fbsExponent, ...
    'maxUsers',maxUsers,'sinrThreshold',sinrThreshold,'gaControlsFbsBand',false, ...
    'gaControlsMbsCapacity',true,'mbsBandPolicy',mbsBandPolicy, ...
    'powerIncludesMacroCapacity',powerIncludesMacroCapacity);
[~, bestConnIdx] = max(gridT.connected);
rs = randsample(height(gridT), min(4,height(gridT)));
checkRows = [bestConnIdx; rs(:)];
okAll = true;
for rr = checkRows(:)'
    rowv = gridT(rr,:);
    % chromosome: [x y z power status band(=0) mbs1cap mbs2cap]
    chrom = [rowv.x, rowv.y, rowv.z, rowv.power, rowv.power_status, 0, ...
             rowv.mbs1_capacity, rowv.mbs2_capacity];
    [~, det] = evaluatePopulation([fbsCovAnt, setup_antenna(freqs.capacity)], chrom, false, 1, [W H], ...
        containsMbs, mbs_params, antennaObjectMbs, bounds, mbsCache, 1, wp);
    delta = abs(det.numUsers - rowv.connected);
    fprintf('   (x=%.0f y=%.0f z=%.0f p=%.2f cap=[%d %d]): fast=%d real=%d  |d|=%d\n', ...
        rowv.x, rowv.y, rowv.z, rowv.power, rowv.mbs1_capacity, rowv.mbs2_capacity, ...
        rowv.connected, det.numUsers, delta);
    okAll = okAll && (delta==0);
end
if okAll, fprintf('[validate] PASS -- fast evaluator matches the real pipeline exactly.\n');
else,     warning('[validate] MISMATCH -- inspect coordinate/scaling assumptions.'); end

%% ======================= PHASE 5: FIGURES ============================
figdir = fullfile(OUTDIR,'figures'); if ~exist(figdir,'dir'), mkdir(figdir); end
% Best-over-(power,cap1,cap2) connectivity heatmap per height.
for zi = 1:Nz
    zval = Z_VALS(zi);
    sub = gridT(gridT.z==zval, :);
    xi = round(sub.x./STEP_XY) + 1;   yi = round(sub.y./STEP_XY) + 1;
    best = accumarray([xi yi], sub.connected, [Nx Ny], @max, 0);   % max over power/cap combos
    f = figure('Visible','off');
    imagesc(x_grid, y_grid, best'); axis xy; colorbar;
    hold on;
    plot(mbs_params(2,:), mbs_params(1,:), 'r^','MarkerFaceColor','r','MarkerSize',10);
    xlabel('x (m)'); ylabel('y (m)');
    title(sprintf('Max connected users vs FBS (x,y), z=%.0f m', zval));
    saveas(f, fullfile(figdir, sprintf('heatmap_z%03.0f.png', zval))); close(f);
end
fprintf('[figures] wrote %d heatmaps to %s\n', Nz, figdir);

%% ======================= SUMMARY =====================================
[bv, bi] = max(gridT.connected);
b = gridT(bi,:);
fprintf('\n===== BEST BY CONNECTED USERS =====\n');
fprintf('  x=%.0f y=%.0f z=%.0f power=%.2f cap=[%d %d] -> %d/%d users (fbs %d, mbs_cov %d, mbs_cap %d)\n', ...
    b.x, b.y, b.z, b.power, b.mbs1_capacity, b.mbs2_capacity, bv, maxUsers, ...
    b.fbs_connected, b.mbs_cov_connected, b.mbs_cap_connected);
[fv, fi2] = max(gridT.fitness_gamma_0); bf = gridT(fi2,:);
fprintf('===== BEST BY FITNESS (gamma=0) =====\n');
fprintf('  x=%.0f y=%.0f z=%.0f power=%.2f cap=[%d %d] -> fitness=%.4f (%d users)\n', ...
    bf.x, bf.y, bf.z, bf.power, bf.mbs1_capacity, bf.mbs2_capacity, fv, bf.connected);
fprintf('\nSaved: %s\n', fullfile(OUTDIR,'results.csv'));

%% ======================= VARIABLE COVERAGE ===========================
fprintf('\n===== VARIABLE COVERAGE =====\n');
fprintf('  FBS x        : %d values on [0, %d] (step %d m)\n', Nx, W, STEP_XY);
fprintf('  FBS y        : %d values on [0, %d] (step %d m)\n', Ny, H, STEP_XY);
fprintf('  FBS z        : %d values -> [%s] m\n', Nz, num2str(Z_VALS));
fprintf('  FBS power    : %d values on [%.2f, %.2f] dBm\n', numel(POWER_VALS), min(POWER_VALS), max(POWER_VALS));
fprintf('  FBS on/off   : {0,1}\n');
fprintf('  MBS1 cap     : {0,1}   MBS2 cap : {0,1}   (4 combos)\n');
fprintf('  FBS band     : FIXED 0 (coverage)\n');
fprintf('  gamma        : %d values re-scored for free -> [%s]\n', numel(GAMMAS), num2str(GAMMAS));
fprintf('  total grid rows (status=1): %d\n', nGridRows);

% Cleanup DISABLED: preserve the FBS tensor slices so added heights don't force
% an expensive recompute. Delete cache_exhaustive/fbs2_*_z*.mat manually when done.
delFiles = dir(fullfile(TENSDIR, sprintf('%s_z*.mat', tensorKey)));
fprintf('[cleanup] preserving %d tensor slices in %s (auto-delete off)\n', numel(delFiles), TENSDIR);

%% ======================= LOCAL FUNCTIONS =============================
function [tot, fbsC, covC, capC, sumRate] = eval_fast2(S_fbs, S1cov, S2cov, S1cap, S2cap, cap1, cap2, noise, thr)
% Faithful vectorized SINR/connection/rate for the 1 FBS - 2 MBS world.
%   Band 0 (coverage): FBS + MBS1 cov + MBS2 cov  (coverage carriers always on).
%   Band 1 (capacity): MBS1 cap (if cap1) + MBS2 cap (if cap2).
% Interference = same-band powers only (mirrors calculate_power_iterator +
% bsBandIds). Serving/tie order matches build_mbs_slots' slot order:
%   [FBS, MBS1_cov, MBS1_cap, MBS2_cov, MBS2_cap]  (ties -> earlier BS wins).
% S_fbs is [G x U]; the four MBS vectors are [1 x U].
    G = size(S_fbs,1);  U = size(S_fbs,2);
    S1cov = S1cov(:).';  S2cov = S2cov(:).';       % 1 x U
    S1cap = S1cap(:).';  S2cap = S2cap(:).';

    % --- Band-0 SINRs: interferers = the OTHER band-0 powers (+noise) ---
    denom0    = noise + S_fbs + S1cov + S2cov;      % G x U (total band-0 + noise)
    sinr_fbs  = S_fbs ./ (denom0 - S_fbs);          % others = S1cov + S2cov (+noise)
    sinr_1cov = S1cov ./ (denom0 - S1cov);          % others = S_fbs + S2cov (+noise)
    sinr_2cov = S2cov ./ (denom0 - S2cov);          % others = S_fbs + S1cov (+noise)

    band1 = noise + cap1.*S1cap + cap2.*S2cap;      % 1 x U (total band-1 + noise)

    % --- Running max over serving candidates, in slot order (strict > keeps
    %     the earlier candidate on ties, matching the real iteration order) ---
    best = 10*log10(sinr_fbs);        tier = ones(G, U, 'uint8');   % 1 = FBS
    cand = 10*log10(sinr_1cov);       m = cand > best; best(m) = cand(m); tier(m) = 2;  % MBS cov
    if cap1
        candc = 10*log10(S1cap ./ (band1 - S1cap));                 % 1 x U (alone if cap2=0)
        cand  = repmat(candc, G, 1);  m = cand > best; best(m) = cand(m); tier(m) = 3;  % MBS cap
    end
    cand = 10*log10(sinr_2cov);       m = cand > best; best(m) = cand(m); tier(m) = 2;  % MBS cov
    if cap2
        candc = 10*log10(S2cap ./ (band1 - S2cap));
        cand  = repmat(candc, G, 1);  m = cand > best; best(m) = cand(m); tier(m) = 3;  % MBS cap
    end

    conn = best >= thr;
    fbsC = sum(conn & tier==1, 2);
    covC = sum(conn & tier==2, 2);
    capC = sum(conn & tier==3, 2);
    tot  = fbsC + covC + capC;
    rate = log2(1 + 10.^(best/10)) .* conn;         % SINR of the serving BS
    sumRate = sum(rate, 2);
end

function F = fitnessCols(tot, fbsShare, ctrlPower, maxPowerTotal, maxUsers, beta, fbsWeight, fbsExponent, GAMMAS)
% targetIdx==1 connectivity-blend fitness, re-scored for each gamma. Vectorized over rows.
    normU = min(max(tot ./ maxUsers, 0), 1);
    normP = min(max(ctrlPower ./ maxPowerTotal, 0), 1);
    fbsT  = min(max(fbsShare,0),1) .^ fbsExponent;
    F = zeros(numel(tot), numel(GAMMAS));
    for k = 1:numel(GAMMAS)
        base = (normU.^beta) .* ((1 - normP).^GAMMAS(k));
        F(:,k) = (1-fbsWeight).*base + fbsWeight.*fbsT;
    end
end

function startPool(n)
    if isempty(gcp('nocreate'))
        try, parpool('local', n); catch, parpool; end
    end
end

% ---- verbatim copies from SINREvaluation.m (do not edit; keep byte-identical) ----
function [power_map, x_coords, y_coords] = calculate_power(antenna_object, tx_x, tx_y, tx_height, tx_power, subset_x_min, subset_x_max, subset_y_min, subset_y_max)
    antenna_object.tx_position(:,1) = [tx_x; tx_y; tx_height];
    [map, x_coords, y_coords] = antenna_object.power_map('3GPP_38.901_UMa_LOS', 'quick', 1, ...
        subset_x_min, subset_x_max, subset_y_min, subset_y_max, 1.5, tx_power);
    power_map = sum(cat(3, map{:}), 3)';
end

function user_powers = sample_nearest(P, user_positions)
    ix = round(user_positions(:,1)) + 1;
    iy = round(user_positions(:,2)) + 1;
    [nx, ny] = size(P);
    ix = min(max(ix, 1), nx);
    iy = min(max(iy, 1), ny);
    user_powers = P(sub2ind([nx, ny], ix, iy));
end

function user_positions = generate_user_positions_seed0(x_min, x_max, y_min, y_max, num_users)
% Isolated-stream seed-0 draw -- identical sequence to SINREvaluation's default path.
    x_min = max(1, x_min); y_min = max(1, y_min);
    s = RandStream('mt19937ar', 'Seed', 0);
    user_positions = [randi(s, [x_min, x_max], num_users, 1), ...
                      randi(s, [y_min, y_max], num_users, 1)];
end
