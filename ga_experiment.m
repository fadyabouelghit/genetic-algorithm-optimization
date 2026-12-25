classdef ga_experiment
%GA_EXPERIMENT  Modularized GA train/test harness for FBS optimization.
%
% Configuration uses an X-Y-Z code (matches ppo_experiment.py):
%   X = numBS       (FBS count: 1 or 2)
%   Y = scenario    (1 = 1 MBS / 2000x1500, 2 = 2 MBSs / 4000x3000)
%   Z = config      (1 = reward gamma 0.0,  2 = reward gamma 0.1)
%
% The X-Y-Z code fixes the scenario; everything else has a default and can
% be overridden via name-value pairs to makeConfig:
%
%   exp = ga_experiment.makeConfig('2-2-2', 'numGenerations', 30, ...
%                                   'mbsPower', 40, 'gaControlsMbsCapacity', true);
%
% Configurable inputs (default in parens; "set on exp" means write to the
% returned struct directly after makeConfig if you prefer):
%
%   GA loop ----------------------------------------------------------------
%     populationSize         (15)        individuals per generation
%     initialPopulationSize  (30)        size of the over-sampled gen-0 pool
%     numGenerations         (10)        generations to run
%     crossoverProb          (0.3)       per-pair crossover probability [0..1]
%     mutationProb           (0.8)       per-individual mutation probability [0..1]
%     mutationScale          (0.2)       continuous-var sigma as fraction of range
%     targetIdx              (1)         1 = connectivity blend, 2 = sum rate (bps/Hz)
%
%   Fitness shaping --------------------------------------------------------
%     beta                   (0.8)       connectivity exponent
%     gamma                  (from Z)    power-penalty exponent (0.0 or 0.1)
%     fbsWeight              (0.4)       FBS-share term weight [0..1]
%     fbsExponent            (1.0)       FBS-share exponent
%
%   Users / SINR -----------------------------------------------------------
%     maxUsers               (1000)      uniformly placed UEs
%     sinrThreshold          (5)         dB connection threshold
%
%   MBS / map --------------------------------------------------------------
%     mbsHeight              (25)        m
%     mbsPower               (43)        per-band (dBm); same value used on
%                                        coverage and capacity slots
%     margin                 (100)       m, edge keep-out
%     ISD                    (500)       m, inter-site distance for scen 1
%     scenario               ('3GPP_38.901_UMa_LOS')  QuaDRiGa scenario
%     mode                   ('quick')   QuaDRiGa power_map mode
%     ueHeight               (1.5)       m
%
%   Band-flag wiring -------------------------------------------------------
%     gaControlsFbsBand      (false)     true  -> GA controls FBS band gene
%                                        false -> FBS held on coverage band
%     gaControlsMbsCapacity  (false)     true  -> GA toggles each base MBS's
%                                                 capacity slot per chromosome
%                                        false -> every base MBS coverage-only
%   (Femtos appended via extraBs are always single-band, pinned to capacity.
%   See mbsBandPolicy in train() for the per-site rule.)
%
%   Extra fixed BSs --------------------------------------------------------
%     extraBs                ([])        struct array consumed by
%                                        append_fixed_bs. Each entry has
%                                        fields x, y, height, power, antenna.
%                                        Use femto_configs(...) to build
%                                        common layouts.
%
%   Side-channels ----------------------------------------------------------
%     notify                 (true)      ping notify_results on completion
%                                        (set false to drive your own pings)
%
% Usage:
%   exp    = ga_experiment.makeConfig('2-2-2');
%   runDir = ga_experiment.train(exp);
%   T      = ga_experiment.listRuns();
%   [bestInd, bestFit, info] = ga_experiment.test('latest');
%
% Each call to train(...) writes a folder
%   ga_runs/run_<DATE>_<TIME>_<CODE>[_<STUDY>]/
% (the _<STUDY> suffix is present when launched via ga_study) containing:
%   best_individual.csv      -- the optimized parameters
%   trajectory.csv           -- best individual per generation
%   history.csv              -- per-generation fitness
%   experiment_config.json   -- full experiment metadata + metrics (+ study)
%   result.mat               -- heavy full-state dump, ONLY if exp.saveResultMat=true
% (e.g. ga_runs/run_2026-05-08_14-23-15_2-2-2). Lex sort = chronological,
% so 'latest' resolution still works. Old run_NNN dirs are still matched.
% Appends one row to ga_training_log.csv (cumulative ledger).
%
% test(...) re-runs SINREvaluation on the saved best individual and writes
%   ga_test_logs/<X-Y-Z>/<run>_<timestamp>_eval.csv

methods (Static)

    function p = paths()
        repoRoot = fileparts(mfilename('fullpath'));
        p.repoRoot     = repoRoot;
        p.runsDir      = fullfile(repoRoot, 'ga_runs');
        p.trainingLog  = fullfile(repoRoot, 'ga_training_log_mw.csv');   % new ledger: dBm powers, mW cost (old runs stay in ga_training_log.csv)
        p.testLogDir   = fullfile(repoRoot, 'ga_test_logs');
        p.cacheDir     = fullfile(repoRoot, 'cache_mbs_maps');
        % QuaDRiGa source directory. Override per-machine via the env var
        % GA_QUADRIGA_PATH if you don't want to edit this file.
        envQ = getenv('GA_QUADRIGA_PATH');
        if ~isempty(envQ)
            p.quadrigaPath = envQ;
        else
            p.quadrigaPath = fullfile(getenv('HOME'), 'Documents', 'MATLAB', 'quadriga_src');
        end
    end

    function ensurePaths()
    %ENSUREPATHS  Add the repo and QuaDRiGa to the MATLAB path if missing.
    %   Idempotent; safe to call from any entry point.
        p = ga_experiment.paths();
        ga_experiment_addpath_if_missing(p.repoRoot);
        if exist(p.quadrigaPath, 'dir')
            ga_experiment_addpath_if_missing(p.quadrigaPath);
        else
            warning('ga_experiment:noQuadriga', ...
                'QuaDRiGa path not found: %s\nSet GA_QUADRIGA_PATH or edit ga_experiment.paths().', ...
                p.quadrigaPath);
        end
    end

    function s = scenarios(id)
        switch id
            case 1
                s = struct('numMbs', 1, 'xs', [], 'ys', [], ...
                           'W', 2000, 'H', 1500);
            case 2
                s = struct('numMbs', 2, ...
                           'xs', [1000, 3500], 'ys', [1000, 2200], ...
                           'W', 4000, 'H', 3000);
            otherwise
                error('ga_experiment:unknownScenario', ...
                      'Unknown scenario id %d (valid: 1, 2).', id);
        end
    end

    function c = configs(id)
        switch id
            case 1, c = struct('gamma', 0.0);
            case 2, c = struct('gamma', 0.1);
            otherwise
                error('ga_experiment:unknownConfig', ...
                      'Unknown config id %d (valid: 1, 2).', id);
        end
    end

    function exp = makeConfig(code, varargin)
    %MAKECONFIG  Build experiment struct from an X-Y-Z code.
    %   exp = ga_experiment.makeConfig('2-2-2')
    %   exp = ga_experiment.makeConfig('1-1-1', 'numGenerations', 20)

        parts = strsplit(code, '-');
        if numel(parts) ~= 3
            error('ga_experiment:badCode', 'Code must be X-Y-Z (got %s).', code);
        end
        x = str2double(parts{1});
        y = str2double(parts{2});
        z = str2double(parts{3});

        s = ga_experiment.scenarios(y);
        c = ga_experiment.configs(z);

        exp = struct( ...
            'code',       code, ...
            'numBS',      x, ...
            'scenarioId', y, ...
            'configId',   z, ...
            'numMbs',     s.numMbs, ...
            'xs',         s.xs, ...
            'ys',         s.ys, ...
            'W',          s.W, ...
            'H',          s.H, ...
            'gamma',      c.gamma);

        % Fixed hyperparameters (mirrors optimize_base_station_ga.m defaults)
        exp.populationSize        = 15;
        exp.initialPopulationSize = 30;
        exp.numGenerations        = 10;
        exp.crossoverProb         = 0.3;
        exp.mutationProb          = 0.8;
        exp.mutationScale         = 0.2;
        exp.beta                  = 0.8;
        exp.fbsWeight             = 0.4;
        exp.fbsExponent           = 1.0;
        exp.maxUsers              = 1000;
        exp.sinrThreshold         = 5;
        exp.targetIdx             = 1;
        exp.mbsHeight             = 25;
        exp.mbsPower              = 43;   % dBm, per carrier
        exp.margin                = 100;
        exp.ISD                   = 500;
        exp.scenario              = '3GPP_38.901_UMa_LOS';
        exp.mode                  = 'quick';
        exp.ueHeight              = 1.5;
        exp.gaControlsFbsBand     = false;   % false -> FBS freq flag held at 0
        exp.gaControlsMbsCapacity = false;   % false -> base MBSs coverage-only (capacity slot off)
        exp.powerIncludesMacroCapacity = true;   % toggle; set false for FBS-only cost

        % Persistence / bookkeeping
        exp.saveResultMat         = false;   % heavy ~19MB full-state dump per run;
                                             % off by default (CSVs + JSON suffice).
                                             % Set true to re-enable result.mat.
        exp.study                 = '';      % owning study name; set by ga_study.run
                                             % to tag the run dir + experiment_config.

        % RNG control (see optimizeBaseStation.m for the full contract):
        %   randomizeGA=false            -> legacy fixed mode (gaSeed, default 43)
        %   randomizeGA=true, gaSeed=[]  -> shuffled, independent runs
        %   randomizeGA=true, gaSeed=N   -> reproducible-yet-fully-random run
        %                                   (same-seed paired ablations)
        % User positions are always fixed (local stream in SINREvaluation).
        exp.randomizeGA           = false;
        exp.gaSeed                = [];

        % Send a per-run summary via notify_results when train() finishes.
        % ga_study sets this to false so it can drive its own progress pings.
        exp.notify                = true;

        % Extra fixed base stations (e.g. femtocells) appended to the MBS
        % set. Each entry: struct('x', X, 'y', Y, 'height', H, 'power', P,
        % 'antenna', []) -- antenna [] inherits mbsAntenna. Extras are pinned
        % to the capacity band (antenna row 2); see mbsBandPolicy built in
        % train() for the per-site rule.
        exp.extraBs               = [];
        % [exp.extraBs, descr, ~] = femto_configs('residential_random_v1', 'showFigure', false);
        % [exp.extraBs, descr, ~] = femto_configs('hotspot_clusters_v1', ...
        %     'numHotspots', 2, 'femtosPerHotspot', 3, 'showFigure', false);


        % extraBs = [ ...
        %             struct('x', 600,  'y', 400, 'height', 10, 'power', 0.2, 'antenna', []), ...
        %             struct('x', 1400, 'y', 900, 'height', 10, 'power', 0.2, ...
        %             'antenna', [setup_antenna(2.6e9), setup_antenna(2.6e9)]) ...
        %         ];

        % Optional name-value overrides
        for k = 1:2:numel(varargin)
            exp.(varargin{k}) = varargin{k+1};
        end
    end

    function runDir = train(exp)
    %TRAIN  Run the GA under exp; persist results + metadata + ledger row.
        ga_experiment.ensurePaths();
        p = ga_experiment.paths();

        % --- Build the world (mirrors optimize_base_station_ga.m) ---
        % Frequencies sourced from band_frequencies.m so train/test/optimize
        % cannot drift apart. Edit that one file to retune.
        freqs = band_frequencies();
        coverageFreq = freqs.coverage;
        capacityFreq = freqs.capacity;
        fbsAntenna = [setup_antenna(coverageFreq), setup_antenna(capacityFreq)];
        mbsAntenna = [setup_antenna(coverageFreq), setup_antenna(capacityFreq)];

        if exp.numMbs == 1
            [xs, ys] = generate_hex_sites(exp.W, exp.H, exp.ISD, exp.margin, exp.numMbs);
        else
            xs = exp.xs;
            ys = exp.ys;
        end

        [mbs_params, antennaObjectMbs, ~, ~] = ...
            pack_mbs_params(xs, ys, exp.mbsHeight, exp.mbsPower, mbsAntenna);

        % row swap
        tmp = mbs_params(1,:); mbs_params(1,:) = mbs_params(2,:); mbs_params(2,:) = tmp;

        % Append extras. containsMbs and the total numMbs come from the
        % post-append matrices so the cache and chromosome bounds cover
        % every fixed BS. Base MBSs (first numBaseMbs columns) are dual-band
        % (coverage always on, capacity slot toggled by the GA gene); femtos
        % appended after are single-band, pinned to capacity (band id 1).
        numBaseMbs = size(mbs_params, 2);
        [mbs_params, antennaObjectMbs, containsMbs, numMbs] = ...
            append_fixed_bs(mbs_params, antennaObjectMbs, exp.extraBs, mbsAntenna);
        mbsBandPolicy = struct( ...
            'siteIsBaseMbs', [true(1, numBaseMbs),  false(1, numMbs - numBaseMbs)], ...
            'siteFixedBand', [zeros(1, numBaseMbs), ones(1, numMbs - numBaseMbs)]);

        subset = struct('xmin', 0, 'xmax', exp.W, 'ymin', 0, 'ymax', exp.H);
        cache = precompute_mbs_power_maps( ...
            mbs_params, antennaObjectMbs, subset, ...
            exp.scenario, exp.mode, exp.ueHeight, p.cacheDir);

        % --- Build params struct expected by optimizeBaseStation ---
        params = struct( ...
            'enablePerformancePlotting', false, ...
            'enableLogging',     false, ...
            'plotTrajectory',    false, ...
            'initialPopulationSize', exp.initialPopulationSize, ...
            'populationSize',    exp.populationSize, ...
            'numGenerations',    exp.numGenerations, ...
            'crossoverProb',     exp.crossoverProb, ...
            'mutationProb',      exp.mutationProb, ...
            'mutationScale',     exp.mutationScale, ...
            'fitnessWeights',    struct( ...
                'beta',          exp.beta, ...
                'gamma',         exp.gamma, ...
                'fbsWeight',     exp.fbsWeight, ...
                'fbsExponent',   exp.fbsExponent, ...
                'maxUsers',      exp.maxUsers, ...
                'sinrThreshold', exp.sinrThreshold, ...
                'epsilon',       1e-4), ...
            'maxUsers',          exp.maxUsers, ...
            'sinrThreshold',     exp.sinrThreshold, ...
            'logFile',           '', ...
            'numBS',             exp.numBS, ...
            'gaControlsFbsBand',     exp.gaControlsFbsBand, ...
            'gaControlsMbsCapacity', exp.gaControlsMbsCapacity, ...
            'powerIncludesMacroCapacity', exp.powerIncludesMacroCapacity, ...
            'mbsBandPolicy',         mbsBandPolicy, ...
            'bounds',            [repmat([0 exp.W; 0 exp.H; 20 150; 30 33.5; 0 1; 0 1], exp.numBS, 1); ...
                                  repmat([0 1], numMbs, 1)], ...
            'spaceLimit',        [exp.W, exp.H], ...
            'mbsCache',          cache, ...
            'verbose',           1, ...
            'targetIdx',         exp.targetIdx, ...
            'randomizeGA',       exp.randomizeGA, ...
            'gaSeed',            exp.gaSeed);

        % --- Run GA ---
        t0 = tic;
        [bestInd, bestFit, history] = optimizeBaseStation( ...
            fbsAntenna, containsMbs, antennaObjectMbs, mbs_params, params);
        elapsed = toc(t0);

        % --- Final eval on bestInd (mirrors evaluatePopulation slicing) ---
        % Reproduces the per-individual SINREvaluation call so the reported
        % metrics are self-consistent with the optimization-time fitness.
        [metrics, userTable] = local_evalBest(bestInd, exp, fbsAntenna, ...
            mbs_params, antennaObjectMbs, containsMbs, ...
            mbsBandPolicy, numMbs, cache);

        % Push the final summary to whatever channels are enabled in
        % .notify_local.json (gitignored). Silent no-op if not configured.
        % ga_study suppresses this (exp.notify=false) and drives its own pings.
        if ~isfield(exp, 'notify') || exp.notify
            notify_results(sprintf('GA run complete: %s', exp.code), ...
                format_ga_summary(bestInd, bestFit, history, params));
        end

        % --- Allocate run dir ---
        runDir = local_nextRunDir(p.runsDir, exp);

        % --- Persist artifacts ---
        % Heavy full-state dump (~19 MB/run). Off by default; the CSVs +
        % experiment_config.json carry everything the studies consume. Set
        % exp.saveResultMat = true to re-enable (e.g. ga_experiment.test on
        % full saved state instead of the best_individual.csv fallback).
        if isfield(exp, 'saveResultMat') && exp.saveResultMat
            save(fullfile(runDir, 'result.mat'), ...
                 'bestInd', 'bestFit', 'history', ...
                 'mbs_params', 'elapsed', 'params', 'exp', 'metrics');
        end

        writematrix(bestInd, fullfile(runDir, 'best_individual.csv'));

        % Per-user SINR/power table for the final best individual, with the
        % user (x, y) positions appended. Lets downstream tooling map coverage.
        if ~isempty(userTable)
            writetable(userTable, fullfile(runDir, 'user_table.csv'));
        end

        % Per-generation best individual as a flat trajectory CSV (used by
        % plot_trajectories.py to compare against PPO rollouts). Layout:
        % 6 FBS genes per FBS (x, y, height, power, power_status, band_flag)
        % + 1 MBS band_flag per MBS, appended.
        if isfield(history, 'bestIndividuals') && ~isempty(history.bestIndividuals)
            best = history.bestIndividuals;
            colNames = local_traj_colnames(exp.numBS, numMbs);
            Ttraj = array2table(best, 'VariableNames', colNames);
            Ttraj.step = (1:size(best,1))';
            writetable(Ttraj, fullfile(runDir, 'trajectory.csv'));
        end

        if isfield(history, 'bestFitness')
            T = table((1:numel(history.bestFitness))', history.bestFitness(:), ...
                      'VariableNames', {'Generation', 'BestFitness'});
            if isfield(history, 'avgFitness')
                T.AvgFitness = history.avgFitness(:);
            end
            if isfield(history, 'stdFitness')
                T.StdFitness = history.stdFitness(:);
            end
            writetable(T, fullfile(runDir, 'history.csv'));
        end

        local_writeMetadata(runDir, exp, elapsed, bestFit, metrics);
        local_appendTrainingLog(p.trainingLog, runDir, exp, bestFit, elapsed);

        fprintf('[ga train] saved run -> %s (code %s)\n', runDir, exp.code);
    end

    function tbl = listRuns()
    %LISTRUNS  Return a table summarizing every saved run.
        p = ga_experiment.paths();
        tbl = table();
        if ~exist(p.runsDir, 'dir')
            return;
        end
        d = dir(fullfile(p.runsDir, 'run_*'));
        d = d([d.isdir]);
        rows = cell(numel(d), 1);
        for i = 1:numel(d)
            runDir = fullfile(p.runsDir, d(i).name);
            row = struct('run_dir', string(d(i).name), 'code', "", ...
                         'numBS', NaN, 'scenarioId', NaN, 'configId', NaN, ...
                         'gamma', NaN, 'bestFit', NaN, 'elapsed_sec', NaN);
            cfgPath = fullfile(runDir, 'experiment_config.json');
            if isfile(cfgPath)
                data = jsondecode(fileread(cfgPath));
                row.code        = string(local_getfield(data, 'code', ''));
                row.numBS       = local_getfield(data, 'numBS', NaN);
                row.scenarioId  = local_getfield(data, 'scenarioId', NaN);
                row.configId    = local_getfield(data, 'configId', NaN);
                row.gamma       = local_getfield(data, 'gamma', NaN);
                row.bestFit     = local_getfield(data, 'bestFit', NaN);
                row.elapsed_sec = local_getfield(data, 'elapsed', NaN);
            end
            rows{i} = row;
        end
        if ~isempty(rows)
            tbl = struct2table([rows{:}]);
        end
    end

    function [bestInd, bestFit, info] = test(runSpec, varargin)
    %TEST  Re-evaluate the saved best individual through SINREvaluation.
    %   [bestInd, bestFit, info] = ga_experiment.test('latest')
    %   [...] = ga_experiment.test('run_007')
    %   [...] = ga_experiment.test('run_007', 'codeOverride', '1-1-1')

        ga_experiment.ensurePaths();

        opts = struct('codeOverride', '');
        for k = 1:2:numel(varargin)
            opts.(varargin{k}) = varargin{k+1};
        end

        p = ga_experiment.paths();
        runDir = local_resolveRun(runSpec, p.runsDir);
        fprintf('[ga test] loading %s\n', runDir);

        % result.mat is optional (no longer saved by default). Prefer it when
        % present; otherwise reconstruct from best_individual.csv + the config.
        matPath = fullfile(runDir, 'result.mat');
        if isfile(matPath)
            R = load(matPath);
            bestInd = R.bestInd;
            bestFit = R.bestFit;
        else
            R = struct();   % keeps the isfield(R,'exp') fallback below valid
            bestInd = readmatrix(fullfile(runDir, 'best_individual.csv'));
            bestInd = bestInd(:).';
            cfg0 = fullfile(runDir, 'experiment_config.json');
            if isfile(cfg0)
                bestFit = local_getfield(jsondecode(fileread(cfg0)), 'bestFit', NaN);
            else
                bestFit = NaN;
            end
        end

        % Recover or override the experiment config
        cfgPath = fullfile(runDir, 'experiment_config.json');
        if ~isempty(opts.codeOverride)
            exp = ga_experiment.makeConfig(opts.codeOverride);
        elseif isfile(cfgPath)
            data = jsondecode(fileread(cfgPath));
            exp = local_restoreConfig(ga_experiment.makeConfig(data.code), data);
        elseif isfield(R, 'exp')
            exp = R.exp;
        else
            error('ga_experiment:noMeta', ...
                  ['No experiment_config.json in %s. Pass ' ...
                   '''codeOverride'', ''X-Y-Z'' to test it.'], runDir);
        end

        % Recreate the world to call SINREvaluation
        freqs = band_frequencies();
        coverageFreq = freqs.coverage;
        capacityFreq = freqs.capacity;
        fbsAntenna = [setup_antenna(coverageFreq), setup_antenna(capacityFreq)];
        % MBS now shares the FBS band space (row 1 = coverage, row 2 = capacity)
        % so the per-MBS band flag in the chromosome can resolve to either cache row.
        mbsAntenna = [setup_antenna(coverageFreq), setup_antenna(capacityFreq)];
        if exp.numMbs == 1
            [xs, ys] = generate_hex_sites(exp.W, exp.H, exp.ISD, exp.margin, exp.numMbs);
        else
            xs = exp.xs; ys = exp.ys;
        end
        [mbs_params, antennaObjectMbs, ~, ~] = ...
            pack_mbs_params(xs, ys, exp.mbsHeight, exp.mbsPower, mbsAntenna);
        tmp = mbs_params(1,:); mbs_params(1,:) = mbs_params(2,:); mbs_params(2,:) = tmp;

        % Same fixed sites and band policy as train().
        numBaseMbs = size(mbs_params, 2);
        [mbs_params, antennaObjectMbs, containsMbs, numMbs] = ...
            append_fixed_bs(mbs_params, antennaObjectMbs, exp.extraBs, mbsAntenna);
        mbsBandPolicy = struct( ...
            'siteIsBaseMbs', [true(1, numBaseMbs),  false(1, numMbs - numBaseMbs)], ...
            'siteFixedBand', [zeros(1, numBaseMbs), ones(1, numMbs - numBaseMbs)]);

        % Need a precomputed cache for SINREvaluation
        subset = struct('xmin', 0, 'xmax', exp.W, 'ymin', 0, 'ymax', exp.H);
        cache = precompute_mbs_power_maps( ...
            mbs_params, antennaObjectMbs, subset, ...
            exp.scenario, exp.mode, exp.ueHeight, p.cacheDir);

        % bestInd holds [x y z power status band] per FBS, then one capacity
        % gene per fixed site. Score it exactly as train() does.
        metrics = local_evalBest(bestInd, exp, fbsAntenna, mbs_params, ...
            antennaObjectMbs, containsMbs, mbsBandPolicy, numMbs, cache);

        info = struct( ...
            'numUsers',         metrics.numConnectedUsers, ...
            'transmittedPower', metrics.totalTransmittedPower, ...
            'avgRate',          metrics.avgRateConnected, ...
            'fbsConnected',     metrics.fbsConnectedUsers, ...
            'mbsConnected',     metrics.mbsConnectedUsers, ...
            'bestFit',          bestFit);

        % --- Persist eval under ga_test_logs/<code>/ ---
        outDir = fullfile(p.testLogDir, exp.code);
        if ~exist(outDir, 'dir'), mkdir(outDir); end
        ts = datestr(now, 'yyyymmdd_HHMMSS');
        [~, runName] = fileparts(runDir);
        stem = sprintf('%s_%s', runName, ts);

        T = struct2table(info);
        T.code    = string(exp.code);
        T.run_dir = string(runName);
        T.timestamp = string(ts);
        writetable(T, fullfile(outDir, [stem '_eval.csv']));

        fprintf('[ga test] eval logged -> %s/%s_eval.csv\n', outDir, stem);
    end

end % methods (Static)

end % classdef


% --- File-local helpers (callable from class methods) -------------------

function runDir = local_nextRunDir(rootDir, exp)
    if ~exist(rootDir, 'dir'), mkdir(rootDir); end
    ts = datestr(now, 'yyyy-mm-dd_HH-MM-SS');
    base = sprintf('run_%s_%s', ts, exp.code);
    % Tag the run dir with the owning study (when launched via ga_study) so
    % runs sharing the same X-Y-Z code can be told apart in ga_runs/.
    if isfield(exp, 'study') && ~isempty(exp.study)
        studyTag = regexprep(char(exp.study), '[^A-Za-z0-9._-]', '_');
        base = sprintf('%s_%s', base, studyTag);
    end
    candidate = fullfile(rootDir, base);
    suffix = 0;
    while exist(candidate, 'dir')
        suffix = suffix + 1;
        candidate = fullfile(rootDir, sprintf('%s_%02d', base, suffix));
    end
    mkdir(candidate);
    runDir = candidate;
end

function exp = local_restoreConfig(exp, saved)
%LOCAL_RESTORECONFIG  Put a run's saved settings over the defaults for its code,
%   so that test() rebuilds the world the run was trained in (powers, carriers,
%   extra sites), not today's defaults.
    names = fieldnames(exp);
    for k = 1:numel(names)
        if isfield(saved, names{k})
            exp.(names{k}) = saved.(names{k});
        end
    end
    exp.xs = reshape(exp.xs, 1, []);     % jsondecode returns columns
    exp.ys = reshape(exp.ys, 1, []);
    if ~isempty(exp.extraBs)             % antenna objects are not kept in JSON
        [exp.extraBs.antenna] = deal([]);
    end
    savedLoss = local_getfield(saved, 'buildingLossDb', 0);
    if savedLoss ~= building_loss_db()
        warning('ga_experiment:lossDiffers', ...
            'Run used %g dB building loss, current setting is %g dB: user counts will differ.', ...
            savedLoss, building_loss_db());
    end
end

function runDir = local_resolveRun(runSpec, rootDir)
    isAbs = ~isempty(runSpec) && (runSpec(1) == filesep || ...
                                   (numel(runSpec) >= 2 && runSpec(2) == ':'));
    if isAbs
        runDir = runSpec;
        return;
    end
    if strcmp(runSpec, 'latest')
        d = dir(fullfile(rootDir, 'run_*'));
        d = d([d.isdir]);
        if isempty(d)
            error('ga_experiment:noRuns', 'No runs found under %s', rootDir);
        end
        names = sort({d.name});
        runDir = fullfile(rootDir, names{end});
    else
        runDir = fullfile(rootDir, runSpec);
        if ~exist(runDir, 'dir')
            error('ga_experiment:notFound', '%s not found', runDir);
        end
    end
end

function local_writeMetadata(runDir, exp, elapsed, bestFit, metrics)
    payload = exp;
    payload.savedAt = datestr(now, 'yyyy-mm-dd HH:MM:SS');
    payload.elapsed = elapsed;
    payload.bestFit = bestFit;
    payload.buildingLossDb = building_loss_db();
    if nargin >= 5 && ~isempty(metrics)
        payload.metrics = metrics;
    end
    txt = jsonencode(payload, 'PrettyPrint', true);
    fid = fopen(fullfile(runDir, 'experiment_config.json'), 'w');
    assert(fid > 0, 'Cannot open experiment_config.json for writing');
    fwrite(fid, txt, 'char');
    fclose(fid);
end

function local_appendTrainingLog(logPath, runDir, exp, bestFit, elapsed)
    [~, runName] = fileparts(runDir);
    row = table( ...
        string(datestr(now, 'yyyy-mm-dd HH:MM:SS')), ...
        string(runName), ...
        string(exp.code), ...
        exp.numBS, exp.scenarioId, exp.configId, ...
        exp.gamma, exp.beta, exp.fbsWeight, exp.fbsExponent, ...
        exp.populationSize, exp.numGenerations, ...
        exp.crossoverProb, exp.mutationProb, exp.mutationScale, ...
        exp.W, exp.H, exp.numMbs, building_loss_db(), ...
        bestFit, elapsed, ...
        'VariableNames', { ...
            'timestamp', 'run_dir', 'code', ...
            'numBS', 'scenarioId', 'configId', ...
            'gamma', 'beta', 'fbsWeight', 'fbsExponent', ...
            'populationSize', 'numGenerations', ...
            'crossoverProb', 'mutationProb', 'mutationScale', ...
            'W', 'H', 'numMbs', 'buildingLossDb', ...
            'bestFit', 'elapsed_sec'});
    if isfile(logPath)
        writetable(row, logPath, 'WriteMode', 'append');
    else
        writetable(row, logPath);
    end
end

function v = local_getfield(s, name, defaultVal)
    if isstruct(s) && isfield(s, name) && ~isempty(s.(name))
        v = s.(name);
    else
        v = defaultVal;
    end
end

function [metrics, userTable] = local_evalBest(bestInd, exp, fbsAntenna, mbs_params, ...
        antennaObjectMbs, containsMbs, mbsBandPolicy, numMbs, cache)
%LOCAL_EVALBEST  Re-run SINREvaluation on bestInd to capture final metrics.
%   Mirrors the per-individual block in evaluatePopulation so reported
%   numbers stay self-consistent with the optimization-time fitness.

    n_fbs     = exp.numBS;
    blockSize = 6;
    fbsCount  = blockSize * n_fbs;

    fbsBlock     = bestInd(1:fbsCount);
    final_x      = fbsBlock(1:blockSize:end);
    final_y      = fbsBlock(2:blockSize:end);
    final_z      = fbsBlock(3:blockSize:end);
    final_power  = fbsBlock(4:blockSize:end);
    final_status = fbsBlock(5:blockSize:end);

    if exp.gaControlsFbsBand
        fbsFreqFlags = double(fbsBlock(6:blockSize:end) >= 0.5);
    else
        fbsFreqFlags = zeros(1, n_fbs);
    end

    if numMbs > 0
        if exp.gaControlsMbsCapacity
            mbsCapacityGenes = double(bestInd(fbsCount + (1:numMbs)) >= 0.5);
        else
            mbsCapacityGenes = zeros(1, numMbs);
        end
        if isempty(mbsBandPolicy)
            siteIsBaseMbs = true(1, numMbs);
            siteFixedBand = zeros(1, numMbs);
        else
            siteIsBaseMbs = logical(reshape(mbsBandPolicy.siteIsBaseMbs, 1, []));
            siteFixedBand = double(reshape(mbsBandPolicy.siteFixedBand, 1, []));
        end
        [mbsSlotMap, mbsSlotBands] = local_build_mbs_slots( ...
            siteIsBaseMbs, siteFixedBand, mbsCapacityGenes);
        mbsCapacityFlags = mbsCapacityGenes(siteIsBaseMbs);
    else
        mbsSlotMap       = zeros(0, 3);
        mbsSlotBands     = zeros(1, 0);
        mbsCapacityFlags = zeros(1, 0);
    end

    fbsAntennaEval = repmat(fbsAntenna(1), 1, n_fbs);
    if numel(fbsAntenna) >= 2
        capMask = (fbsFreqFlags >= 0.5);
        fbsAntennaEval(capMask) = fbsAntenna(2);
    end
    bsBandIds = [fbsFreqFlags, mbsSlotBands];

    [userPos, userTable, numUsers, transmittedPower, avgRate, fbsConn, mbsConn, ~, mbsCovConn, mbsCapConn] = ...
        SINREvaluation(fbsAntennaEval, final_status, ...
            final_x, final_y, final_z, n_fbs, final_power, ...
            mbs_params(2,:), mbs_params(1,:), mbs_params(3,:), mbs_params(4,:), ...
            0, exp.W, 0, exp.H, exp.maxUsers, exp.sinrThreshold, ...
            containsMbs, antennaObjectMbs, cache, bsBandIds, mbsSlotMap);

    % Attach user (x, y) positions for the per-user CSV dump. user_positions
    % from generate_user_positions is [x y] (col 1 = x, col 2 = y).
    userTable.user_x = userPos(:,1);
    userTable.user_y = userPos(:,2);

    isActiveFbs       = (final_status >= 0.5);
    perFbsActivePower = final_power .* isActiveFbs;                  % dBm, 0 = off (display only)
    totalPowerActive  = sum(dbm_to_mw(final_power(isActiveFbs)));    % mW

    macroCapacityPower = 0;
    if numMbs > 0
        macroCapacityPower = sum(dbm_to_mw(mbs_params(4, siteIsBaseMbs)) .* (mbsCapacityFlags >= 0.5));   % mW
    end
    controlledPower           = totalPowerActive + macroCapacityPower;
    numActiveCapacityCarriers = sum(mbsCapacityFlags >= 0.5);

    statusBits = arrayfun(@(b) sprintf('%d', double(b)), isActiveFbs, ...
                          'UniformOutput', false);
    powerStatusStr = strjoin(statusBits, ';');

    powerBits = arrayfun(@(p) sprintf('%.3g', p), perFbsActivePower, ...
                         'UniformOutput', false);
    if n_fbs > 1
        perFbsPowerStr = strjoin(powerBits, '+');
    elseif n_fbs == 1
        perFbsPowerStr = powerBits{1};
    else
        perFbsPowerStr = '';
    end

    metrics = struct( ...
        'numConnectedUsers',     numUsers, ...
        'fbsConnectedUsers',     fbsConn, ...
        'mbsConnectedUsers',     mbsConn, ...
        'mbsCoverageConnectedUsers', mbsCovConn, ...
        'mbsCapacityConnectedUsers', mbsCapConn, ...
        'totalTransmittedPower', transmittedPower, ...
        'totalPowerActive',      totalPowerActive, ...
        'controlledPower',           controlledPower, ...
        'numActiveCapacityCarriers', numActiveCapacityCarriers, ...
        'avgRateConnected',      avgRate, ...
        'numActiveFbs',          sum(isActiveFbs), ...
        'powerStatusStr',        powerStatusStr, ...
        'perFbsPowerStr',        perFbsPowerStr, ...
        'perFbsPowerActive',     perFbsActivePower, ...
        'fbsFreqFlags',          fbsFreqFlags, ...
        'mbsCapacityFlags',      mbsCapacityFlags);
end

function [slotMap, slotBands] = local_build_mbs_slots(siteIsBaseMbs, siteFixedBand, mbsGenes)
% Same expansion as build_mbs_slots in evaluatePopulation.m: base MBS site
% -> two slots (coverage always on, capacity gated by gene); fixed site ->
% one slot at the pinned band.
    numMbs = numel(siteIsBaseMbs);
    rows = cell(1, numMbs);
    bands = cell(1, numMbs);
    for j = 1:numMbs
        if siteIsBaseMbs(j)
            rows{j} = [ j, 1, 1; ...
                        j, 2, mbsGenes(j) ];
            bands{j} = [0, 1];
        else
            bandIdx = siteFixedBand(j) + 1;
            rows{j}  = [ j, bandIdx, 1 ];
            bands{j} = siteFixedBand(j);
        end
    end
    if isempty(rows)
        slotMap   = zeros(0, 3);
        slotBands = zeros(1, 0);
    else
        slotMap   = vertcat(rows{:});
        slotBands = horzcat(bands{:});
    end
end

function ga_experiment_addpath_if_missing(targetDir)
    % Add targetDir to the MATLAB path only if it isn't already there.
    parts = regexp(path, pathsep, 'split');
    if ~any(strcmp(parts, targetDir))
        addpath(targetDir);
    end
end

function names = local_traj_colnames(numFbs, numMbs)
    % Chromosome layout: 6 genes per FBS, then 1 band_flag per MBS appended.
    fbsBase = {'x', 'y', 'height', 'power', 'power_status', 'band_flag'};
    names = cell(1, numFbs * 6 + numMbs);
    k = 1;
    for f = 0:numFbs-1
        for g = 1:6
            names{k} = sprintf('fbs%d_%s', f, fbsBase{g});
            k = k + 1;
        end
    end
    for m = 0:numMbs-1
        names{k} = sprintf('mbs%d_band_flag', m);
        k = k + 1;
    end
end
