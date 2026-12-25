% GA_EXHAUSTIVE_1FBS1MBS  Exhaustive landscape sweep for the 1 FBS - 1 MBS setting.
%
% Purpose
%   Brute-force the entire implemented decision space of the canonical
%   scenario-1 world (code 1-1-1) to map the fitness landscape and surface
%   candidate regions for the best solution -- a ground-truth reference the
%   GA can be validated against.
%
% Variables covered (see the printed VARIABLE COVERAGE report at the end):
%   FBS x        [0, W=2000] m      grid, STEP_XY
%   FBS y        [0, H=1500] m      grid, STEP_XY
%   FBS z height [20, 150]  m       grid, Z_VALS
%   FBS power    [30, 33.5] dBm     grid, POWER_VALS
%   FBS on/off   {0, 1}             both states
%   MBS CapacityOn {0, 1}           both states (2nd MBS carrier toggle)
%   gene 6 (FBS band flag)          FIXED at 0 (coverage) -- gaControlsFbsBand=false.
%   gamma (power-penalty exponent)  re-scored for every value in GAMMAS (free).
%
% Tractability
%   The only expensive op is the QuaDRiGa FBS power map, which depends ONLY on
%   (x, y, z). transmit power scales the received map linearly, so it is a
%   cheap post-multiply (the law is VALIDATED at runtime, not assumed). FBS
%   on/off and MBS capacity are handled by trivial arithmetic on the cached
%   maps. So we compute Nx*Ny*Nz maps once, then sweep everything else for free.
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
%   ranked.csv     top-K rows by connected users and by fitness(gamma=0)
%   figures/       x-y heatmaps per height

clearvars; clc;

% QuaDRiGa on path (override per-machine via GA_QUADRIGA_PATH)
qpath = getenv('GA_QUADRIGA_PATH');
if isempty(qpath), qpath = fullfile(getenv('HOME'), 'Documents', 'MATLAB', 'quadriga_src'); end
if exist(qpath,'dir') && ~exist('qd_simulation_parameters','class'), addpath(qpath); end

%% ======================= CONFIG =======================================
SMOKE_TEST = false;   % true -> coarse fast end-to-end check; false -> full run

% World (scenario 1 / code 1-1-1) -- do not change without reason.
W = 2000; H = 1500;
numMbs      = 1;
ISD         = 500;
margin      = 100;
mbsHeight   = 25;
mbsPower    = 43;                 % dBm per carrier (QuaDRiGa reads dBm)
maxUsers    = 1000;
sinrThreshold = 5;               % dB
scenario    = '3GPP_38.901_UMa_LOS';
mapMode     = 'quick';
ueHeight    = 1.5;
noise_power = 1e-11;             % matches SINREvaluation calculate_power_iterator

% Fitness weights (mirror makeConfig '1-1-1' defaults; gamma swept separately)
beta        = 0.8;
fbsWeight   = 0.4;
fbsExponent = 1.0;
powerIncludesMacroCapacity = true;
GAMMAS      = [0.0 0.1 0.2 0.4 0.6 0.8 1.0];

% Search grid
if SMOKE_TEST
    STEP_XY    = 200;
    Z_VALS     = [20 80 150];
    POWER_VALS = [30 33.5];
else
    STEP_XY    = 20;                          % fine grid (user choice)
    Z_VALS     = [20 30 35 50 70 80 90 110 130 150];   % 30 and 80 match network B's heights
    POWER_VALS = linspace(30, 33.5, 8);
end
POWER_REF = 33.5;                             % reference power for the FBS tensor

LOSS_DB   = building_loss_db();                 % set in building_loss.json; 0 = off
lossGain  = 10^(-LOSS_DB/10);                 % applied to received power, not to the saved maps
lossTag   = '';
if LOSS_DB > 0, lossTag = sprintf('_loss%gdb', LOSS_DB); end

NUM_WORKERS = 10;
OUTDIR   = fullfile(pwd, ['ga_exhaustive_results_typical_dbm_mw' lossTag]);   % old results stay in ga_exhaustive_results
TENSDIR  = fullfile(pwd, 'cache_exhaustive');
if ~exist(OUTDIR,'dir'), mkdir(OUTDIR); end
if ~exist(TENSDIR,'dir'), mkdir(TENSDIR); end

%% ======================= WORLD BUILD ==================================
fprintf('[world] building scenario-1 (1 FBS - 1 MBS) world...\n');
freqs = band_frequencies();
fbsCovAnt = setup_antenna(freqs.coverage);          % FBS pinned to coverage band
mbsAntenna = [setup_antenna(freqs.coverage), setup_antenna(freqs.capacity)];

[xs, ys] = generate_hex_sites(W, H, ISD, margin, numMbs);
[mbs_params, antennaObjectMbs, ~, ~] = pack_mbs_params(xs, ys, mbsHeight, mbsPower, mbsAntenna);
tmp = mbs_params(1,:); mbs_params(1,:) = mbs_params(2,:); mbs_params(2,:) = tmp;  % x<->y swap (legacy convention)

extraBs = [];
numBaseMbs = size(mbs_params, 2);
[mbs_params, antennaObjectMbs, containsMbs, numMbs] = ...
    append_fixed_bs(mbs_params, antennaObjectMbs, extraBs, mbsAntenna);
mbsBandPolicy = struct('siteIsBaseMbs', true(1,numMbs), 'siteFixedBand', zeros(1,numMbs));

subset = struct('xmin',0,'xmax',W,'ymin',0,'ymax',H);
mbsCache = precompute_mbs_power_maps(mbs_params, antennaObjectMbs, subset, ...
    scenario, mapMode, ueHeight, TENSDIR);
fprintf('[world] MBS at (x=%.0f, y=%.0f). mbsCache %dx%d.\n', ...
    mbs_params(2,1), mbs_params(1,1), size(mbsCache,1), size(mbsCache,2));

% Fixed seed-0 user demand map (isolated stream -> matches SINREvaluation default path)
user_positions = generate_user_positions_seed0(0, W, 0, H, maxUsers);

% MBS received power at the users (coverage always; capacity toggled)
P_mbs_cov = lossGain * sample_nearest(mbsCache(1,1).map, user_positions);   % band 0 (coverage)
P_mbs_cap = lossGain * sample_nearest(mbsCache(2,1).map, user_positions);   % band 1 (capacity)

%% =============== VALIDATE THE POWER-SCALING LAW =======================
% Received power vs tx_power: check whether it follows the dBm law
% (P propto 10^(dp/10)) or a linear-Watt law (P propto p/pref). Hard error
% if neither fits -- we never silently apply a wrong physics scaling.
vx = xs(1) + 137; vy = ys(1) - 91; vz = 60;
v_lo = sample_nearest(calculate_power(fbsCovAnt, vx, vy, vz, POWER_VALS(1),   0,W,0,H), user_positions);
v_hi = sample_nearest(calculate_power(fbsCovAnt, vx, vy, vz, POWER_VALS(end), 0,W,0,H), user_positions);
r = median(v_hi(v_lo>0) ./ v_lo(v_lo>0));
r_dbm = 10^((POWER_VALS(end)-POWER_VALS(1))/10);   r_lin = POWER_VALS(end)/POWER_VALS(1);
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
tensorKey = sprintf('fbs_%dx%d_step%d_ref%.2f_u%d', Nx, Ny, STEP_XY, POWER_REF, U);
fprintf('[phase1] FBS tensor: %d x %d positions x %d heights = %d maps.\n', Nx, Ny, Nz, Ng*Nz);

startPool(NUM_WORKERS);
[XX, YY] = ndgrid(x_grid, y_grid);      % [Nx x Ny]
xv = XX(:); yv = YY(:);                 % Ng x 1

% Heights with no estimate from network B's saved maps go first; order does not affect results.
[~, mapOrder] = sort(ismember(Z_VALS, [20 30 50 80]));
for zi = mapOrder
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
COL = struct('x',1,'y',2,'z',3,'power',4,'status',5,'mbscap',6, ...
    'connected',7,'fbs',8,'mbscov',9,'mbscap_u',10,'fbsshare',11, ...
    'ctrlpower',12,'sumrate',13,'avgrate',14);
nBaseCols = 14;
gammaCols = nBaseCols + (1:numel(GAMMAS));
Ncols = nBaseCols + numel(GAMMAS);

% maxPower term in evaluatePopulation is the FBS power UPPER BOUND plus
% (if charged) the base-MBS capacity power, both in mW. Matches maxPowerTotal there.
maxPowerTotal = dbm_to_mw(max(POWER_VALS)) + (powerIncludesMacroCapacity*dbm_to_mw(mbsPower));

nGridRows = Ng*Nz*numel(POWER_VALS)*2;   % status=1 x mbscap{0,1}
R = zeros(nGridRows + 2, Ncols);         % +2 baseline (status=0) rows
row = 0;

fprintf('[phase2] sweeping %d grid combinations...\n', nGridRows);
for zi = 1:Nz
    zval = Z_VALS(zi);
    slice = load(fullfile(TENSDIR, sprintf('%s_z%03.0f.mat', tensorKey, zval)));
    sliceP = double(slice.sliceP);       % Ng x U at POWER_REF
    for mbscap = [0 1]
        capOn = (mbscap==1);
        for pIdx = 1:numel(POWER_VALS)
            pval = POWER_VALS(pIdx);
            S_fbs = sliceP .* (powerScale(pval) * lossGain);            % Ng x U
            [tot, fbsC, covC, capC, sumRate] = eval_fast( ...
                S_fbs, P_mbs_cov(:).', (capOn*P_mbs_cap(:).'), capOn, ...
                noise_power, sinrThreshold);

            ctrlPower = dbm_to_mw(pval) + (capOn*powerIncludesMacroCapacity*dbm_to_mw(mbsPower));   % mW
            fbsShare  = fbsC ./ max(tot,1);
            avgRate   = sumRate ./ max(tot,1);  avgRate(tot==0) = NaN;

            idx = row + (1:Ng);
            R(idx, COL.x)        = xv;
            R(idx, COL.y)        = yv;
            R(idx, COL.z)        = zval;
            R(idx, COL.power)    = pval;
            R(idx, COL.status)   = 1;
            R(idx, COL.mbscap)   = mbscap;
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

% Baseline rows: FBS off (status=0). Result depends only on mbscap.
for mbscap = [0 1]
    capOn = (mbscap==1);
    [tot, fbsC, covC, capC, sumRate] = eval_fast( ...
        zeros(1,U), P_mbs_cov(:).', (capOn*P_mbs_cap(:).'), capOn, noise_power, sinrThreshold);
    row = row + 1;
    ctrlPower = capOn*powerIncludesMacroCapacity*dbm_to_mw(mbsPower);   % mW, FBS off = 0
    fbsShare  = fbsC/max(tot,1);
    R(row, [COL.x COL.y COL.z COL.power]) = NaN;
    R(row, COL.status)=0; R(row, COL.mbscap)=mbscap;
    R(row, COL.connected)=tot; R(row, COL.fbs)=fbsC; R(row, COL.mbscov)=covC; R(row, COL.mbscap_u)=capC;
    R(row, COL.fbsshare)=fbsShare; R(row, COL.ctrlpower)=ctrlPower;
    R(row, COL.sumrate)=sumRate; R(row, COL.avgrate)= (tot>0)*(sumRate/max(tot,1)) + (tot==0)*NaN;
    R(row, gammaCols) = fitnessCols(tot, fbsShare, ctrlPower, maxPowerTotal, maxUsers, beta, fbsWeight, fbsExponent, GAMMAS);
end
R = R(1:row, :);

%% ======================= PHASE 3: SAVE + RANK =========================
colNames = [{'x','y','z','power','power_status','mbs_capacity','connected', ...
    'fbs_connected','mbs_cov_connected','mbs_cap_connected','fbs_share', ...
    'controlled_power','sum_rate','avg_rate'}, ...
    arrayfun(@(g) sprintf('fitness_gamma_%g',g), GAMMAS, 'UniformOutput', false)];
cfg = struct('W',W,'H',H,'STEP_XY',STEP_XY,'Z_VALS',Z_VALS,'POWER_VALS',POWER_VALS, ...
    'POWER_REF',POWER_REF,'GAMMAS',GAMMAS,'beta',beta,'fbsWeight',fbsWeight, ...
    'fbsExponent',fbsExponent,'sinrThreshold',sinrThreshold,'maxUsers',maxUsers, ...
    'mbsX',mbs_params(2,1),'mbsY',mbs_params(1,1),'smoke',SMOKE_TEST, ...
    'mbsPower_dBm',mbsPower,'buildingLoss_dB',LOSS_DB,'costPowerUnit','mW','maxPowerTotal',maxPowerTotal);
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
mbs_params_eval = mbs_params; mbs_params_eval([1 2],:) = mbs_params_eval([2 1],:); % undo swap for evaluatePopulation API
[~, bestConnIdx] = max(gridT.connected);
rs = randsample(height(gridT), min(4,height(gridT)));
checkRows = [bestConnIdx; rs(:)];
okAll = true;
for rr = checkRows(:)'
    rowv = gridT(rr,:);
    chrom = [rowv.x, rowv.y, rowv.z, rowv.power, rowv.power_status, 0, rowv.mbs_capacity];
    [~, det] = evaluatePopulation([fbsCovAnt, setup_antenna(freqs.capacity)], chrom, false, 1, [W H], ...
        containsMbs, mbs_params, antennaObjectMbs, bounds, mbsCache, 1, wp);
    delta = abs(det.numUsers - rowv.connected);
    fprintf('   (x=%.0f y=%.0f z=%.0f p=%.2f cap=%d): fast=%d real=%d  |d|=%d\n', ...
        rowv.x, rowv.y, rowv.z, rowv.power, rowv.mbs_capacity, rowv.connected, det.numUsers, delta);
    okAll = okAll && (delta==0);
end
if okAll, fprintf('[validate] PASS -- fast evaluator matches the real pipeline exactly.\n');
else,     warning('[validate] MISMATCH -- inspect coordinate/scaling assumptions.'); end

%% ======================= PHASE 5: FIGURES ============================
figdir = fullfile(OUTDIR,'figures'); if ~exist(figdir,'dir'), mkdir(figdir); end
% Best-over-(power,mbscap) connectivity heatmap per height.
for zi = 1:Nz
    zval = Z_VALS(zi);
    sub = gridT(gridT.z==zval, :);
    xi = round(sub.x./STEP_XY) + 1;   yi = round(sub.y./STEP_XY) + 1;
    best = accumarray([xi yi], sub.connected, [Nx Ny], @max, 0);   % max over power/mbscap
    f = figure('Visible','off');
    imagesc(x_grid, y_grid, best'); axis xy; colorbar;
    hold on; plot(mbs_params(2,1), mbs_params(1,1), 'r^','MarkerFaceColor','r','MarkerSize',10);
    xlabel('x (m)'); ylabel('y (m)');
    title(sprintf('Max connected users vs FBS (x,y), z=%.0f m', zval));
    saveas(f, fullfile(figdir, sprintf('heatmap_z%03.0f.png', zval))); close(f);
end
fprintf('[figures] wrote %d heatmaps to %s\n', Nz, figdir);

%% ======================= SUMMARY =====================================
[bv, bi] = max(gridT.connected);
b = gridT(bi,:);
fprintf('\n===== BEST BY CONNECTED USERS =====\n');
fprintf('  x=%.0f y=%.0f z=%.0f power=%.2f mbs_capacity=%d -> %d/%d users (fbs %d, mbs_cov %d, mbs_cap %d)\n', ...
    b.x, b.y, b.z, b.power, b.mbs_capacity, bv, maxUsers, b.fbs_connected, b.mbs_cov_connected, b.mbs_cap_connected);
[fv, fi2] = max(gridT.fitness_gamma_0); bf = gridT(fi2,:);
fprintf('===== BEST BY FITNESS (gamma=0) =====\n');
fprintf('  x=%.0f y=%.0f z=%.0f power=%.2f mbs_capacity=%d -> fitness=%.4f (%d users)\n', ...
    bf.x, bf.y, bf.z, bf.power, bf.mbs_capacity, fv, bf.connected);
fprintf('\nSaved: %s\n', fullfile(OUTDIR,'results.csv'));

% Cleanup DISABLED: keep the FBS tensor slices, they are expensive to recompute
% and can be rescaled to other transmit powers.
delFiles = dir(fullfile(TENSDIR, sprintf('%s_z*.mat', tensorKey)));
fprintf('[cleanup] preserving %d tensor slices in %s (auto-delete off)\n', numel(delFiles), TENSDIR);

%% ======================= LOCAL FUNCTIONS =============================
function [tot, fbsC, covC, capC, sumRate] = eval_fast(S_fbs, S_cov, S_cap, capOn, noise, thr)
% Faithful vectorized SINR/connection/rate for band-0 = {FBS, MBS coverage},
% band-1 = {MBS capacity}. S_fbs is [G x U]; S_cov,S_cap are [1 x U].
% Interference = same-band powers only (mirrors calculate_power_iterator).
    G = size(S_fbs,1);
    sinr_fbs = S_fbs ./ (S_cov + noise);            % other band-0 = MBS cov
    sinr_cov = S_cov ./ (S_fbs + noise);            % other band-0 = FBS  (G x U)
    fbs_db = 10*log10(sinr_fbs);
    cov_db = 10*log10(sinr_cov);
    if capOn
        cap_db = repmat(10*log10(S_cap ./ noise), G, 1);   % band-1 alone
        stack = cat(3, fbs_db, cov_db, cap_db);
    else
        stack = cat(3, fbs_db, cov_db);
    end
    [maxdb, serving] = max(stack, [], 3);           % ties -> first BS (=FBS/cov), matches iteration
    conn = maxdb >= thr;
    fbsC = sum(conn & serving==1, 2);
    covC = sum(conn & serving==2, 2);
    if capOn, capC = sum(conn & serving==3, 2); else, capC = zeros(G,1); end
    tot  = fbsC + covC + capC;
    rate = log2(1 + 10.^(maxdb/10)) .* conn;        % SINR of the serving BS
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
