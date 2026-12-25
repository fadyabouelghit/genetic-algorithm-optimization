classdef ga_study
%GA_STUDY  Control center for batched GA experiments.
%
% A study is a named sweep over X-Y-Z codes and (optionally) GA
% hyperparameters. Each cell in the sweep becomes one
% ga_experiment.train(...) call. Per-run artifacts still land in
% ga_runs/run_<DATE>_<TIME>_<CODE>/ as before; the study folder layers a
% cross-reference + aggregate on top.
%
% USAGE
%   study = ga_study.makeStudy('sweep_pop_vs_code', ...
%       'codes',     {'1-1-1','2-1-1','2-2-2'}, ...
%       'overrides', struct('populationSize', [15 30], ...
%                           'crossoverProb',  [0.3 0.5]), ...
%       'mode',      'grid');         % cartesian over codes x fields
%   ga_study.run(study);              % runs, pings progress, aggregates
%   T = ga_study.aggregate('sweep_pop_vs_code');
%   ga_study.listStudies();
%
% LAYOUT (under ga_studies/<name>/)
%   study_config.json   full plan + metadata
%   status.json         live progress: total, done, current, started, last, state
%   runs.csv            one row per child run (params + bestFit + elapsed + run_dir)
%   aggregate.csv       analysis-ready snapshot (== runs.csv at end of study)
%   log.txt             plaintext per-run trace
%
% MODES
%   'grid' (default): cartesian product of codes x each override field.
%   'list':           overrides must be a struct array; row i pairs with
%                     codes(i) (or codes is scalar and broadcast).
%
% NOTIFICATIONS
%   notify_results is called at study start, after each run completes (or
%   fails), and at study end. Per-run summaries inside ga_experiment.train
%   are suppressed via exp.notify=false so the study drives its own pings.
%
% SAFETY
%   Sweeps that expand to >20 runs require 'force', true to proceed.
%   Per-run failures are caught: error logged, NaN row written, sweep
%   continues.

methods (Static)

    function p = paths()
        repoRoot = fileparts(mfilename('fullpath'));
        p.repoRoot   = repoRoot;
        p.studiesDir = fullfile(repoRoot, 'ga_studies');
    end

    function codes = allCodes()
    %ALLCODES  Cartesian product of every valid X-Y-Z (X,Y,Z all in {1,2}).
    %   Pair with makeStudy(..., 'codes', ga_study.allCodes()) or use the
    %   sentinel 'codes', 'all'.
        xs = 1:2; ys = 1:2; zs = 1:2;
        codes = cell(1, numel(xs)*numel(ys)*numel(zs));
        idx = 1;
        for x = xs
            for y = ys
                for z = zs
                    codes{idx} = sprintf('%d-%d-%d', x, y, z);
                    idx = idx + 1;
                end
            end
        end
    end

    function study = makeStudy(name, varargin)
    %MAKESTUDY  Build a study spec without running it.
    %   study = ga_study.makeStudy(name, 'codes', {...}, 'overrides', struct(...), 'mode', 'grid')

        opts = struct( ...
            'codes',     {{'2-2-2'}}, ...
            'overrides', struct(), ...
            'mode',      'grid', ...
            'force',     false);
        for k = 1:2:numel(varargin)
            opts.(varargin{k}) = varargin{k+1};
        end

        if (ischar(opts.codes) || isstring(opts.codes)) && ...
                isscalar(string(opts.codes)) && ...
                strcmpi(string(opts.codes), 'all')
            opts.codes = ga_study.allCodes();
        elseif ~iscell(opts.codes)
            opts.codes = {char(opts.codes)};
        end

        runs = local_buildPlan(opts.codes, opts.overrides, opts.mode);
        N = numel(runs);

        if N > 20 && ~opts.force
            error('ga_study:largeSweep', ...
                ['Study "%s" expands to %d runs. Re-call with ' ...
                 '''force'', true to proceed.'], name, N);
        end

        study = struct( ...
            'name',      name, ...
            'codes',     {opts.codes}, ...
            'overrides', opts.overrides, ...
            'mode',      opts.mode, ...
            'runs',      {runs}, ...
            'numRuns',   N);
    end

    function summary = run(study)
    %RUN  Execute the study, ping progress, persist runs.csv + aggregate.
    %   Each call writes to ga_studies/<name>_<DATE>_<TIME>/, so repeat
    %   runs of the same study never overwrite each other. Inside status.json
    %   you'll find both 'started' and 'last' timestamps.

        ga_experiment.ensurePaths();
        p = ga_study.paths();
        runStamp = datestr(now, 'yyyy-mm-dd_HH-MM-SS');
        studyDirName = sprintf('%s_%s', study.name, runStamp);
        studyDir = fullfile(p.studiesDir, studyDirName);
        if ~exist(studyDir, 'dir'); mkdir(studyDir); end

        local_writeJSON(fullfile(studyDir, 'study_config.json'), study);
        logPath = fullfile(studyDir, 'log.txt');
        runsCsv = fullfile(studyDir, 'runs.csv');

        N = study.numRuns;
        startedIso = datestr(now, 'yyyy-mm-dd HH:MM:SS');
        local_writeStatus(studyDir, struct( ...
            'name',    study.name, 'total', N, 'done', 0, ...
            'current', '', 'started', startedIso, 'last', startedIso, ...
            'state',   'running'));
        local_appendLog(logPath, sprintf('[%s] study "%s" started: %d runs (mode=%s)', ...
            startedIso, study.name, N, study.mode));

        notify_results( ...
            sprintf('Study %s started', study.name), ...
            sprintf('Plan: %d runs (mode=%s, codes=%s)', ...
                    N, study.mode, strjoin(study.codes, ', ')));

        rowStructs = struct([]);
        T0 = tic;
        for i = 1:N
            spec = study.runs{i};
            tagStr = local_tagify(spec.overrides);
            label = sprintf('%d/%d (%s%s)', i, N, spec.code, tagStr);
            tStart = datestr(now, 'yyyy-mm-dd HH:MM:SS');

            local_writeStatus(studyDir, struct( ...
                'name',    study.name, 'total', N, 'done', i-1, ...
                'current', label, 'started', startedIso, 'last', tStart, ...
                'state',   'running'));
            local_appendLog(logPath, sprintf('[%s] run %s -> starting', tStart, label));

            argList = local_overrideArgs(spec.overrides);
            argList = [argList, {'notify', false}]; %#ok<AGROW>

            tRun = tic;
            runName = '';
            bestFit = NaN;
            errMsg  = '';
            meta    = struct();
            try
                exp       = ga_experiment.makeConfig(spec.code, argList{:});
                exp.study = study.name;   % tag the run dir + config with the study
                runDir    = ga_experiment.train(exp);
                [~, runName] = fileparts(runDir);

                cfgPath = fullfile(runDir, 'experiment_config.json');
                if isfile(cfgPath)
                    data = jsondecode(fileread(cfgPath));
                    if isfield(data, 'bestFit'); bestFit = data.bestFit; end
                    meta = local_metaFromConfig(data);
                end
            catch ME
                errMsg = ME.message;
            end
            elapsed = toc(tRun);
            tEnd = datestr(now, 'yyyy-mm-dd HH:MM:SS');

            row = local_runRow(study.name, i, spec, runName, bestFit, elapsed, errMsg, meta);
            rowStructs = local_appendStruct(rowStructs, row);
            writetable(struct2table(rowStructs, 'AsArray', true), runsCsv);

            if isempty(errMsg)
                connTotal = local_metaGet(meta, 'numConnectedUsers', NaN);
                connFbs   = local_metaGet(meta, 'fbsConnectedUsers', NaN);
                connMbs   = local_metaGet(meta, 'mbsConnectedUsers', NaN);
                local_appendLog(logPath, sprintf( ...
                    '[%s] run %s -> done in %.1fs, users=%g (fbs=%g, mbs=%g) (%s)', ...
                    tEnd, label, elapsed, connTotal, connFbs, connMbs, runName));
                notify_results( ...
                    sprintf('Study %s: %d/%d done', study.name, i, N), ...
                    sprintf('%s%s\nusers=%g (fbs=%g, mbs=%g)  elapsed=%.1fs\n%s', ...
                            spec.code, tagStr, connTotal, connFbs, connMbs, ...
                            elapsed, runName));
            else
                local_appendLog(logPath, sprintf( ...
                    '[%s] run %s -> ERROR: %s', tEnd, label, errMsg));
                notify_results( ...
                    sprintf('Study %s: %d/%d FAILED', study.name, i, N), ...
                    sprintf('%s%s\nerror: %s', spec.code, tagStr, errMsg));
            end

            local_writeStatus(studyDir, struct( ...
                'name',    study.name, 'total', N, 'done', i, ...
                'current', '', 'started', startedIso, 'last', tEnd, ...
                'state',   'running'));
        end

        totalElapsed = toc(T0);
        endedIso = datestr(now, 'yyyy-mm-dd HH:MM:SS');

        agg = table();
        if isfile(runsCsv)
            agg = local_readRuns(runsCsv);
            writetable(agg, fullfile(studyDir, 'aggregate.csv'));
            local_writeReport(agg, fullfile(studyDir, 'report.csv'));
        end

        if isempty(agg) || all(isnan(agg.bestFit))
            bestRow = '(no successful runs)';
        else
            [~, ix] = max(agg.bestFit);
            bestRow = sprintf('best=%.4g (%s, run %d)', ...
                agg.bestFit(ix), char(string(agg.code(ix))), agg.run_index(ix));
        end

        local_writeStatus(studyDir, struct( ...
            'name',    study.name, 'total', N, 'done', N, ...
            'current', '', 'started', startedIso, 'last', endedIso, ...
            'state',   'complete'));
        local_appendLog(logPath, sprintf('[%s] study complete: %.1f min, %s', ...
            endedIso, totalElapsed/60, bestRow));
        notify_results( ...
            sprintf('Study %s complete', study.name), ...
            sprintf('%d runs in %.1f min\n%s\ndir: %s', ...
                    N, totalElapsed/60, bestRow, studyDir));

        fprintf('[ga study] %s complete -> %s\n', study.name, studyDir);

        summary = struct( ...
            'name',        study.name, ...
            'studyDir',    studyDir, ...
            'numRuns',     N, ...
            'elapsed_sec', totalElapsed, ...
            'aggregate',   agg);
    end

    function tbl = aggregate(name)
    %AGGREGATE  Return runs.csv as a table.
    %   Resolves 'name' to either an exact subdir or the latest timestamped
    %   variant matching '<name>_*' (so old call sites without timestamps
    %   keep working and pick the most recent run).
        p = ga_study.paths();
        studyDir = local_resolveStudyDir(p.studiesDir, name);
        runsCsv  = fullfile(studyDir, 'runs.csv');
        if ~isfile(runsCsv)
            error('ga_study:noRuns', 'No runs.csv in %s', studyDir);
        end
        tbl = local_readRuns(runsCsv);
    end

    function tbl = listStudies()
    %LISTSTUDIES  Summarize every study in ga_studies/.
        p = ga_study.paths();
        tbl = table();
        if ~exist(p.studiesDir, 'dir'); return; end
        d = dir(p.studiesDir);
        d = d([d.isdir] & ~ismember({d.name}, {'.', '..'}));
        rows = struct([]);
        for i = 1:numel(d)
            sd = fullfile(p.studiesDir, d(i).name);
            row = struct('name', string(d(i).name), 'state', "", ...
                         'total', NaN, 'done', NaN, ...
                         'started', "", 'last', "");
            sp = fullfile(sd, 'status.json');
            if isfile(sp)
                s = jsondecode(fileread(sp));
                row.state   = string(local_get(s, 'state', ''));
                row.total   = local_get(s, 'total', NaN);
                row.done    = local_get(s, 'done', NaN);
                row.started = string(local_get(s, 'started', ''));
                row.last    = string(local_get(s, 'last', ''));
            end
            rows = local_appendStruct(rows, row);
        end
        if ~isempty(rows); tbl = struct2table(rows, 'AsArray', true); end
    end

    function status = status(name)
    %STATUS  Read status.json for a study (returns [] if missing).
    %   Same resolution rule as aggregate(): exact match wins, else the
    %   latest '<name>_*' timestamped variant.
        p = ga_study.paths();
        try
            studyDir = local_resolveStudyDir(p.studiesDir, name);
        catch
            status = []; return;
        end
        sp = fullfile(studyDir, 'status.json');
        if ~isfile(sp); status = []; return; end
        status = jsondecode(fileread(sp));
    end

end % methods

end % classdef


% --- file-local helpers -----------------------------------------------------

function tbl = local_readRuns(runsCsv)
%LOCAL_READRUNS  Read runs.csv with the X-Y-Z code as text. Left to itself,
%   readtable takes a code such as 1-1-1 for a date.
    opts = detectImportOptions(runsCsv);
    opts = setvartype(opts, 'code', 'string');
    tbl  = readtable(runsCsv, opts);
end

function runs = local_buildPlan(codes, overrides, mode)
    if isempty(codes)
        error('ga_study:noCodes', 'No codes provided.');
    end
    fn = fieldnames(overrides);

    if isempty(fn)
        runs = cell(numel(codes), 1);
        for i = 1:numel(codes)
            runs{i} = struct('code', codes{i}, 'overrides', struct());
        end
        return;
    end

    switch lower(mode)
      case 'grid'
        valSets = cell(1, numel(fn));
        for k = 1:numel(fn)
            v = overrides.(fn{k});
            if iscell(v)
                valSets{k} = v;
            else
                valSets{k} = num2cell(v(:));
            end
        end
        grid = local_cartesian(valSets);
        nGrid = size(grid, 1);
        N = numel(codes) * nGrid;
        runs = cell(N, 1);
        idx = 1;
        for ci = 1:numel(codes)
            for gi = 1:nGrid
                ov = struct();
                for k = 1:numel(fn)
                    ov.(fn{k}) = grid{gi, k};
                end
                runs{idx} = struct('code', codes{ci}, 'overrides', ov);
                idx = idx + 1;
            end
        end

      case 'list'
        if ~isstruct(overrides) || numel(overrides) == 0
            error('ga_study:listMode', ...
                  'mode=list expects overrides as a non-empty struct array.');
        end
        M  = numel(overrides);
        nC = numel(codes);
        if M ~= nC && nC ~= 1 && M ~= 1
            error('ga_study:listLen', ...
                  ['list mode: overrides length (%d) must equal codes length ' ...
                   '(%d), or one of them must be 1.'], M, nC);
        end
        N = max(M, nC);
        runs = cell(N, 1);
        for i = 1:N
            ci = min(i, nC);
            oi = min(i, M);
            runs{i} = struct('code', codes{ci}, 'overrides', overrides(oi));
        end

      otherwise
        error('ga_study:badMode', ...
              'mode must be ''grid'' or ''list'' (got %s).', mode);
    end
end

function combos = local_cartesian(valSets)
    if isempty(valSets); combos = {}; return; end
    n = numel(valSets);
    sizes = cellfun(@numel, valSets);
    total = prod(sizes);
    combos = cell(total, n);
    for i = 1:total
        idx = i - 1;
        for k = 1:n
            this = mod(idx, sizes(k)) + 1;
            combos{i, k} = valSets{k}{this};
            idx = floor(idx / sizes(k));
        end
    end
end

function args = local_overrideArgs(ovStruct)
    fn = fieldnames(ovStruct);
    args = cell(1, 2 * numel(fn));
    for k = 1:numel(fn)
        args{2*k - 1} = fn{k};
        args{2*k}     = ovStruct.(fn{k});
    end
end

function s = local_tagify(ovStruct)
    fn = fieldnames(ovStruct);
    if isempty(fn); s = ''; return; end
    parts = cell(1, numel(fn));
    for k = 1:numel(fn)
        v = ovStruct.(fn{k});
        if isnumeric(v) && isscalar(v)
            parts{k} = sprintf('%s=%g', fn{k}, v);
        elseif (ischar(v) || isstring(v)) && isscalar(string(v))
            parts{k} = sprintf('%s=%s', fn{k}, char(string(v)));
        elseif islogical(v) && isscalar(v)
            parts{k} = sprintf('%s=%d', fn{k}, v);
        else
            parts{k} = sprintf('%s=?', fn{k});
        end
    end
    s = [' ', strjoin(parts, ' ')];
end

function row = local_runRow(studyName, i, spec, runName, bestFit, elapsed, errMsg, meta)
    if nargin < 8 || isempty(meta); meta = struct(); end
    row = struct();
    row.study               = string(studyName);
    row.run_index           = i;
    row.code                = string(spec.code);

    row.numBS               = local_metaGet(meta, 'numBS', NaN);
    row.scenarioId          = local_metaGet(meta, 'scenarioId', NaN);
    row.scenario_label      = string(local_metaGet(meta, 'scenarioLabel', ''));
    row.configId            = local_metaGet(meta, 'configId', NaN);
    row.gamma               = local_metaGet(meta, 'gamma', NaN);

    row.total_connected_users = local_metaGet(meta, 'numConnectedUsers', NaN);
    row.fbs_connected         = local_metaGet(meta, 'fbsConnectedUsers', NaN);
    row.mbs_connected         = local_metaGet(meta, 'mbsConnectedUsers', NaN);
    row.mbs_coverage_connected = local_metaGet(meta, 'mbsCoverageConnectedUsers', NaN);
    row.mbs_capacity_connected = local_metaGet(meta, 'mbsCapacityConnectedUsers', NaN);
    row.gaSeed                 = local_metaGet(meta, 'gaSeed', NaN);
    row.total_power           = local_metaGet(meta, 'totalPowerActive', NaN);
    row.total_power_str       = string(local_metaGet(meta, 'perFbsPowerStr', ''));
    row.power_status          = string(local_metaGet(meta, 'powerStatusStr', ''));
    row.num_active_fbs        = local_metaGet(meta, 'numActiveFbs', NaN);
    row.avg_rate_bpsHz        = local_metaGet(meta, 'avgRateConnected', NaN);
    row.transmittedPower_sum  = local_metaGet(meta, 'totalTransmittedPower', NaN);
    row.controlled_power             = local_metaGet(meta, 'controlledPower', NaN);
    row.num_active_capacity_carriers = local_metaGet(meta, 'numActiveCapacityCarriers', NaN);

    row.bestFit     = bestFit;
    row.elapsed_sec = elapsed;
    row.run_dir     = string(runName);
    row.error       = string(errMsg);

    fn = fieldnames(spec.overrides);
    for k = 1:numel(fn)
        v = spec.overrides.(fn{k});
        if isnumeric(v) && isscalar(v)
            row.(fn{k}) = v;
        elseif islogical(v) && isscalar(v)
            row.(fn{k}) = double(v);
        elseif ischar(v) || isstring(v)
            row.(fn{k}) = string(v);
        else
            row.(fn{k}) = string(jsonencode(v));
        end
    end
end

function meta = local_metaFromConfig(data)
%LOCAL_METAFROMCONFIG  Pull the report-relevant fields out of experiment_config.json.
    meta = struct();
    meta.numBS      = local_get(data, 'numBS',      NaN);
    meta.scenarioId = local_get(data, 'scenarioId', NaN);
    meta.configId   = local_get(data, 'configId',   NaN);
    meta.gamma      = local_get(data, 'gamma',      NaN);
    meta.gaSeed     = local_get(data, 'gaSeed',     NaN);  % [] (shuffled/legacy default) -> NaN in runs.csv
    numMbs = local_get(data, 'numMbs', NaN);
    if ~isnan(numMbs)
        if numMbs == 1
            meta.scenarioLabel = sprintf('%d (1 MBS)', meta.scenarioId);
        else
            meta.scenarioLabel = sprintf('%d (%d MBSs)', meta.scenarioId, numMbs);
        end
    end
    if isfield(data, 'metrics') && ~isempty(data.metrics)
        m = data.metrics;
        for f = {'numConnectedUsers','fbsConnectedUsers','mbsConnectedUsers', ...
                 'mbsCoverageConnectedUsers','mbsCapacityConnectedUsers', ...
                 'totalTransmittedPower','totalPowerActive','avgRateConnected', ...
                 'numActiveFbs','powerStatusStr','perFbsPowerStr', ...
                 'controlledPower','numActiveCapacityCarriers'}
            fn = f{1};
            if isfield(m, fn); meta.(fn) = m.(fn); end
        end
    end
end

function v = local_metaGet(meta, name, defaultVal)
    if isstruct(meta) && isfield(meta, name) && ~isempty(meta.(name))
        v = meta.(name);
    else
        v = defaultVal;
    end
end

function arr = local_appendStruct(arr, item)
    if isempty(arr)
        arr = item;
    else
        % Align fields: pad missing on either side with NaN/"" for type-compat.
        existingF = fieldnames(arr);
        newF      = fieldnames(item);
        missingInItem = setdiff(existingF, newF);
        for k = 1:numel(missingInItem)
            ref = arr(1).(missingInItem{k});
            if isnumeric(ref) || islogical(ref)
                item.(missingInItem{k}) = NaN;
            else
                item.(missingInItem{k}) = "";
            end
        end
        missingInArr = setdiff(newF, existingF);
        for k = 1:numel(missingInArr)
            ref = item.(missingInArr{k});
            if isnumeric(ref) || islogical(ref)
                pad = NaN;
            else
                pad = "";
            end
            for j = 1:numel(arr)
                arr(j).(missingInArr{k}) = pad;
            end
        end
        % Reorder fields to match
        item = orderfields(item, fieldnames(arr));
        arr(end+1) = item;
    end
end

function local_writeJSON(path, data)
    txt = jsonencode(data, 'PrettyPrint', true);
    fid = fopen(path, 'w');
    if fid < 0
        error('ga_study:io', 'Cannot open %s for writing', path);
    end
    fwrite(fid, txt, 'char');
    fclose(fid);
end

function local_writeStatus(studyDir, status)
    local_writeJSON(fullfile(studyDir, 'status.json'), status);
end

function local_appendLog(logPath, line)
    fid = fopen(logPath, 'a');
    if fid < 0
        warning('ga_study:io', 'Cannot append to %s', logPath);
        return;
    end
    fwrite(fid, [line newline], 'char');
    fclose(fid);
    fprintf('%s\n', line);
end

function studyDir = local_resolveStudyDir(studiesRoot, name)
%LOCAL_RESOLVESTUDYDIR  Map a study name to its on-disk directory.
%   1) Exact subdir match (legacy, no-timestamp dirs).
%   2) Latest '<name>_*' timestamped variant (lex-sort = chronological).
    candidate = fullfile(studiesRoot, name);
    if exist(candidate, 'dir')
        studyDir = candidate;
        return;
    end
    d = dir(fullfile(studiesRoot, [name '_*']));
    d = d([d.isdir]);
    if isempty(d)
        error('ga_study:notFound', ...
              'No study directory matching "%s" under %s', name, studiesRoot);
    end
    names = sort({d.name});
    studyDir = fullfile(studiesRoot, names{end});
end

function v = local_get(s, name, defaultVal)
    if isstruct(s) && isfield(s, name) && ~isempty(s.(name))
        v = s.(name);
    else
        v = defaultVal;
    end
end

function local_writeReport(agg, reportPath)
%LOCAL_WRITEREPORT  Curated, ordered snapshot mirroring the image layout.
%   Columns chosen to match: FBS Number / Scenario / Configuration /
%   total connected users / fbs connected / mbs connected / total power /
%   power status, plus diagnostic extras (bestFit, avg rate, elapsed, run_dir).

    if isempty(agg) || height(agg) == 0
        writetable(table(), reportPath);
        return;
    end

    cols = {'numBS', 'scenario_label', 'configId', ...
            'total_connected_users', 'fbs_connected', 'mbs_connected', ...
            'total_power_str', 'power_status', ...
            'bestFit', 'avg_rate_bpsHz', 'num_active_fbs', ...
            'elapsed_sec', 'run_dir'};
    have = intersect(cols, agg.Properties.VariableNames, 'stable');
    rep = agg(:, have);

    % Friendly column headers for the report only.
    renameMap = { ...
        'numBS',                 'FBS_Number'; ...
        'scenario_label',        'Scenario'; ...
        'configId',              'Configuration'; ...
        'total_connected_users', 'TotalConnectedUsers'; ...
        'fbs_connected',         'FbsConnected'; ...
        'mbs_connected',         'MbsConnected'; ...
        'total_power_str',       'TotalPower'; ...
        'power_status',          'PowerStatus'; ...
        'bestFit',               'BestFitness'; ...
        'avg_rate_bpsHz',        'AvgRate_bpsHz'; ...
        'num_active_fbs',        'NumActiveFbs'; ...
        'elapsed_sec',           'Elapsed_s'; ...
        'run_dir',               'RunDir'};
    for k = 1:size(renameMap, 1)
        from = renameMap{k, 1};
        to   = renameMap{k, 2};
        if ismember(from, rep.Properties.VariableNames)
            rep.Properties.VariableNames{from} = to;
        end
    end

    writetable(rep, reportPath);
end
