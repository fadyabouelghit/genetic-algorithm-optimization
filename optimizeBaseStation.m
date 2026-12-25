function [bestIndividual, bestFitness, history] = optimizeBaseStation(l, containsMbs, antennaObjectMbs, mbs_params, params)
% OPTIMIZEBASESTATION Genetic algorithm optimizer with enhanced diagnostics
%   Inputs:
%   l       - QuaDRiGa layout object
%   params  - Structure containing algorithm parameters:
%       populationSize    : Individuals per generation
%       numGenerations    : Number of generations
%       crossoverProb     : Crossover probability [0-1]
%       mutationProb      : Mutation probability [0-1]
%       bounds            : Parameter bounds matrix [min, max] per parameter
%       verbose           : Display level (0: none, 1: normal, 2: detailed)
%
%   Outputs:
%   bestIndividual      - Optimal parameters found [x, y, z, power]
%   bestFitness         - Best fitness value achieved
%   history             - Structure with optimization history

% Setup diagnostics
    defaultParams.verbose = 1;
    defaultParams.targetIdx = 1;  % 1 -> connectivity, 2 -> avg sum rate
    defaultParams.fitnessWeights = struct('beta', 1, 'gamma', 1, 'epsilon', 1e-3, 'fbsWeight', 0, 'fbsExponent', 1);
    defaultParams.initialPopulationSize = [];
    defaultParams.plotTrajectory = false;
    defaultParams.maxUsers = 1000;
    defaultParams.sinrThreshold = 5;
    defaultParams.gaControlsFbsBand = true;       % false -> FBS freq flag held at 0 (coverage band)
    defaultParams.gaControlsMbsCapacity = true;   % false -> every base MBS coverage-only (capacity slot off)
    defaultParams.mbsBandPolicy = [];             % see optimize_base_station_ga.m for shape
    defaultParams.powerIncludesMacroCapacity = true;  % false -> FBS-only power cost (no macro capacity charge)
    defaultParams.enableLogging = true;
    defaultParams.enablePerformancePlotting = false;
    defaultParams.logFile = '';
    defaultParams.randomizeGA = false;  % see RNG control block below
    defaultParams.gaSeed = [];          % [] -> 43 in legacy mode, shuffle in randomized mode
    params = mergeParams(defaultParams, params);

    % --- RNG control (GA operators + initial population) -----------------
    % User positions are NOT affected: SINREvaluation generates them from a
    % dedicated local RandStream with a fixed seed, regardless of this toggle.
    % Three modes:
    %   randomizeGA=false            -> legacy: rng(gaSeed, default 43) AND
    %                                   global rng(0) reset per evaluation
    %                                   (reproduces old logged runs bit-exact).
    %   randomizeGA=true, gaSeed=[]  -> rng('shuffle'): independent runs.
    %   randomizeGA=true, gaSeed=N   -> rng(N) with the isolated user RNG:
    %                                   reproducible-yet-fully-random runs
    %                                   (same seed = identical run; different
    %                                   seeds = independent runs). Enables
    %                                   same-seed paired ablations.
    if params.randomizeGA
        if isempty(params.gaSeed)
            rng('shuffle');
        else
            rng(params.gaSeed);
        end
    else
        if isempty(params.gaSeed)
            rng(43);
        else
            rng(params.gaSeed);
        end
    end
    rngInfo = rng;  % current settings (rng(...) returns the *previous* state)
    % Legacy flag: when false (fixed mode), SINREvaluation resets the GLOBAL
    % stream with rng(0) per evaluation — exactly the historical behavior, so
    % old logged runs are reproduced bit-for-bit. When true (randomized mode),
    % user positions come from an isolated local stream and the global stream
    % is never touched, so every run is truly independent.
    setappdata(0, 'GA_LEGACY_USER_RNG', ~params.randomizeGA);
if isempty(params.initialPopulationSize)
    params.initialPopulationSize = params.populationSize;
end
if params.initialPopulationSize < params.populationSize
    error('initialPopulationSize (%d) must be >= populationSize (%d).', ...
        params.initialPopulationSize, params.populationSize);
end

if params.enableLogging
    functionDir = fileparts(mfilename('fullpath'));
    logDir = fullfile(functionDir, 'logs');
    if ~exist(logDir, 'dir')
        mkdir(logDir);
    end
    if isempty(params.logFile)
        timestamp = datestr(now, 'yyyymmdd_HHMMSS');
        params.logFile = sprintf('ga_results_%s.csv', timestamp);
    elseif ~endsWith(params.logFile, '.csv', 'IgnoreCase', true)
        params.logFile = [params.logFile '.csv'];
    end
    [~, baseName, ext] = fileparts(params.logFile);
    if isempty(ext)
        ext = '.csv';
    end
    params.logFile = fullfile(logDir, [baseName ext]);
end
% 1 -> connectivity / 2 -> avg sum rate
targetIdx = params.targetIdx;

% Initialize history tracking
history = struct(...
    'bestFitness', zeros(params.numGenerations, 1), ...
    'avgFitness', zeros(params.numGenerations, 1), ...
    'stdFitness', zeros(params.numGenerations, 1), ...
    'minFitness', zeros(params.numGenerations,1), ...
    'maxFitness', zeros(params.numGenerations,1), ...
    'bestConnectedUsers', zeros(params.numGenerations, 1), ...
    'avgConnectedUsers', zeros(params.numGenerations, 1), ...
    'bestIndividuals', zeros(params.numGenerations, size(params.bounds, 1)), ...
    'crossovers', zeros(params.numGenerations, 1), ...
    'mutations', zeros(params.numGenerations, 1), ...
    'time', struct('total', 0, 'generation', zeros(params.numGenerations, 1)), ...
    'avgVariables', zeros(params.numGenerations, size(params.bounds,1)), ...  % Average value for each variable
    'currentAvgReward', zeros(params.numGenerations, 1) ...         % Current average reward (same as avgFitness but explicit)
);

totalTimer = tic;

if params.verbose > 0
    fprintf('\n=== Genetic Algorithm Optimization ===\n');
    fprintf('Population: %d, Generations: %d\n', params.populationSize, params.numGenerations);
    fprintf('Crossover: %.1f%%, Mutation: %.1f%%\n', params.crossoverProb*100, params.mutationProb*100);
    if params.randomizeGA
        if isempty(params.gaSeed)
            fprintf('RNG: randomized (shuffled seed=%u)\n', rngInfo.Seed);
        else
            fprintf('RNG: randomized, seed-controlled (seed=%u)\n', rngInfo.Seed);
        end
    else
        fprintf('RNG: fixed/legacy (seed=%u)\n', rngInfo.Seed);
    end
    disp('Initializing population...');
end

numMbs = containsMbs * size(mbs_params, 2);

filename = 'population_evolution.xlsx';
function headers = create_headers(n_fbs, n_mbs)
    headers = cell(1, n_fbs*6 + n_mbs + 1);
    headers{1} = 'Generation';
    for bs = 1:n_fbs
        base = (bs-1)*6;
        headers{base+2} = sprintf('BS%d_X', bs);
        headers{base+3} = sprintf('BS%d_Y', bs);
        headers{base+4} = sprintf('BS%d_Z', bs);
        headers{base+5} = sprintf('BS%d_Power', bs);
        headers{base+6} = sprintf('BS%d_Power_status', bs);
        headers{base+7} = sprintf('BS%d_fbsFreqFlag', bs);
    end
    for m = 1:n_mbs
        % For base MBSs this gene drives the capacity-band slot on/off; for
        % fixed-band sites (femtos) the gene is sampled but ignored at eval.
        headers{n_fbs*6 + 1 + m} = sprintf('MBS%d_CapacityOn', m);
    end
end


bandControls = struct('fbsBand', params.gaControlsFbsBand, 'mbsCapacity', params.gaControlsMbsCapacity);

population = initializePopulation_uniform(params.initialPopulationSize, params.bounds, params.numBS, numMbs, bandControls);

evalParams = params.fitnessWeights;
evalParams.maxUsers = params.maxUsers;
evalParams.sinrThreshold = params.sinrThreshold;
evalParams.gaControlsFbsBand = params.gaControlsFbsBand;
evalParams.gaControlsMbsCapacity = params.gaControlsMbsCapacity;
evalParams.mbsBandPolicy = params.mbsBandPolicy;
evalParams.powerIncludesMacroCapacity = params.powerIncludesMacroCapacity;

if params.initialPopulationSize > params.populationSize
    [initialFitness, ~] = evaluatePopulation(l, population, params.verbose, params.numBS, ...
        params.spaceLimit ,containsMbs, mbs_params, antennaObjectMbs, params.bounds, ...
        params.mbsCache, targetIdx, evalParams);
    [~, sortIdx] = sort(initialFitness, 'descend');
    keepCount = params.populationSize;
    population = population(sortIdx(1:keepCount), :);
else
    population = population(1:params.populationSize, :);
end

trajectoryPlot.enabled = params.plotTrajectory;
if trajectoryPlot.enabled && params.numBS ~= 1
    warning('plotTrajectory currently supports only numBS == 1. Disabling plot.');
    trajectoryPlot.enabled = false;
end
if trajectoryPlot.enabled
    trajectoryPlot.maxGenerations = params.numGenerations;
    trajectoryPlot.fig = figure('Name', 'FBS Population Trajectory', 'NumberTitle', 'off');
    trajectoryPlot.ax = axes('Parent', trajectoryPlot.fig);
    hold(trajectoryPlot.ax, 'on');
    grid(trajectoryPlot.ax, 'on');
    xlabel(trajectoryPlot.ax, 'X (m)');
    ylabel(trajectoryPlot.ax, 'Y (m)');
    zlabel(trajectoryPlot.ax, 'Z (m)');
    title(trajectoryPlot.ax, 'Population Trajectory (Gen 0)');
    trajectoryPlot.colormap = parula(max(2, params.numGenerations));
    colormap(trajectoryPlot.ax, trajectoryPlot.colormap);
    trajectoryPlot.cb = colorbar(trajectoryPlot.ax);
    trajectoryPlot.cb.Label.String = 'Generation';
    caxis(trajectoryPlot.ax, [1 params.numGenerations]);
end

headers = create_headers(params.numBS, numMbs);
initialData = [zeros(params.populationSize,1) population]; % Gen 0
% writetable(array2table(initialData, 'VariableNames', headers), filename, 'WriteMode', 'overwrite');

mbs_x = mbs_params(1,:);
mbs_y = mbs_params(2,:);
mbs_height = mbs_params(3,:);
mbs_power = mbs_params(4,:);

globalBestFitness = -inf;
globalBestIndividual = population(1,:);


for gen = 1:params.numGenerations
    genTimer = tic;
    
    % Evaluate fitness
    if params.verbose > 0
        fprintf('\nGeneration %d/%d:\n', gen, params.numGenerations);
        if params.verbose > 1
            disp('Evaluating population fitness...');
        end
    end
    
    % taregtIdx = 1; % optimize for connected users
    % taregtIdx = 2; % optimize for sum rate
    evalParams = params.fitnessWeights;
    evalParams.maxUsers = params.maxUsers;
    evalParams.sinrThreshold = params.sinrThreshold;
    evalParams.gaControlsFbsBand = params.gaControlsFbsBand;
    evalParams.gaControlsMbsCapacity = params.gaControlsMbsCapacity;
    evalParams.mbsBandPolicy = params.mbsBandPolicy;
    evalParams.powerIncludesMacroCapacity = params.powerIncludesMacroCapacity;
    [fitness, evalDetails] = evaluatePopulation(l, population, params.verbose, params.numBS, params.spaceLimit ,containsMbs, mbs_params, antennaObjectMbs, params.bounds, params.mbsCache, targetIdx, evalParams);
    
    if trajectoryPlot.enabled
        updateTrajectoryPlot(trajectoryPlot, population, gen, params.bounds);
    end
    
    % Track population statistics
    history.bestFitness(gen) = max(fitness);
    history.maxFitness(gen) = max(fitness);
    history.minFitness(gen) = min(fitness);
    history.avgFitness(gen) = mean(fitness);
    history.stdFitness(gen) = std(fitness);

    [bestFitness, bestIdx] = max(fitness);
    bestIndividual = population(bestIdx, :);
    history.bestIndividuals(gen, :) = bestIndividual;
    history.bestConnectedUsers(gen) = evalDetails.numUsers(bestIdx);
    history.avgConnectedUsers(gen) = mean(evalDetails.numUsers);
    
    if bestFitness > globalBestFitness
        globalBestFitness = bestFitness;
        globalBestIndividual = bestIndividual;
    end
    
    history.avgVariables(gen, :) = mean(population, 1);
    
    
    % Display generation summary
    if params.verbose > 0
        fprintf('Fitness: Best=%.3f, Avg=%.2f, Std=%.2f\n', ...
            history.bestFitness(gen), history.avgFitness(gen), history.stdFitness(gen));

        for fb = 1:params.numBS
            startIdx = (fb-1)*6 + 1;

            coords = bestIndividual(startIdx : startIdx+2);
            coordCells = cellstr(num2str(coords', '%g'));
            coordStr = strjoin(coordCells, ', ');

            powerVal = bestIndividual(startIdx+3);
            binaryVal = bestIndividual(startIdx+4);
            fbsFreqFlag = double(bestIndividual(startIdx+5) >= 0.5);
            if fbsFreqFlag == 0
                fbsBandLabel = 'Coverage Band';
            else
                fbsBandLabel = 'Capacity Band';
            end

            fprintf('Best Individual (FBS %d): [%s] Power: %.1f, Power Status: %d, Band: %s\n', ...
                    fb, coordStr, powerVal, binaryVal, fbsBandLabel);
        end

        % Compact MBS / extras summary. Base MBSs always run coverage; the
        % per-MBS gene drives whether the capacity slot is on. Femto/fixed
        % sites have their gene ignored -- they fire on their pinned band.
        if numMbs > 0
            mbsGenesBest = double(bestIndividual(6*params.numBS + (1:numMbs)) >= 0.5);
            policy = params.mbsBandPolicy;
            if isempty(policy)
                isBase = true(1, numMbs);
                fixedBand = zeros(1, numMbs);
            else
                isBase = logical(reshape(policy.siteIsBaseMbs, 1, []));
                fixedBand = double(reshape(policy.siteFixedBand, 1, []));
            end
            nBase = sum(isBase);
            nFixed = numMbs - nBase;
            if nBase > 0
                capOn = sum(mbsGenesBest(isBase) >= 0.5);
                baseSummary = sprintf('%d/%d capacity slots on', capOn, nBase);
            else
                baseSummary = 'no base MBSs';
            end
            if nFixed > 0
                fprintf('MBS bands -> base: %s | fixed: %d sites\n', ...
                    baseSummary, nFixed);
            else
                fprintf('MBS bands -> base: %s\n', baseSummary);
            end
            if params.verbose > 1
                for mIdx = 1:numMbs
                    if isBase(mIdx)
                        if mbsGenesBest(mIdx) >= 0.5
                            lbl = 'Coverage + Capacity';
                        else
                            lbl = 'Coverage only';
                        end
                        tag = '';
                    else
                        if fixedBand(mIdx) == 0
                            lbl = 'Coverage (fixed)';
                        else
                            lbl = 'Capacity (fixed)';
                        end
                        tag = ' [femto/fixed]';
                    end
                    fprintf('  MBS %d: %s%s\n', mIdx, lbl, tag);
                end
            end
        end

        if params.verbose > 1
            fprintf('Fitness values:\n');
            disp(fitness');
        end
    end
    
    % Create new population
    eliteIndividual = bestIndividual;
    newPopulation = [eliteIndividual; zeros(params.populationSize-1, size(params.bounds, 1))];
    crossoverCount = 0;
    mutationCount = 0;
    
    % Generate offspring
    for i = 2:params.populationSize
        % Parent selection
        parents = selectParents(population, fitness, 2);
        
        % Crossover
%         [child1, child2, crossoverFlag] = crossover(parents(1,:), parents(2,:), params.crossoverProb, params.bounds);
%         [child1, child2, crossoverFlag] = crossover_sbx(parents(1,:), parents(2,:), params.crossoverProb, params.bounds);
        [child1, child2, crossoverFlag] = crossover_blend(parents(1,:), parents(2,:), params.crossoverProb, params.bounds, params.numBS, bandControls);
        crossoverCount = crossoverCount + crossoverFlag;
        
        % Mutation
        [child, mutationFlags] = mutate(child1, params.mutationProb, params.bounds, params.mutationScale, gen, params, []);
        mutationCount = mutationCount + sum(mutationFlags);
        
        % Add to new population
        newPopulation(i,:) = child;
        
     end
    
    % Update operator statistics
    history.crossovers(gen) = crossoverCount;
    history.mutations(gen) = mutationCount;
    history.time.generation(gen) = toc(genTimer);
    
    if params.verbose > 0
        fprintf('Operators: %d crossovers, %d mutations\n', crossoverCount, mutationCount);
        fprintf('Generation time: %.1f seconds\n', history.time.generation(gen));
    end
    
    population = newPopulation;
    genData = [gen*ones(params.populationSize,1) newPopulation];
    % writetable(array2table(genData, 'VariableNames', headers), filename, 'WriteMode', 'append');
    % population
    
    % Early stopping check
    % if gen > 8 && std(history.bestFitness(gen-7:gen)) < 0.01
    %     if params.verbose > 0
    %         fprintf('\nEarly stopping: No improvement in last 8 generations\n');
    %     end
    %     break;
    % end
end

history.time.total = toc(totalTimer);
bestFitness = globalBestFitness;
bestIndividual = globalBestIndividual;
blockSize = 6;
fbsCount = blockSize * params.numBS;
bestCore = bestIndividual;
fbsBlock = bestCore(1:fbsCount);
if params.gaControlsFbsBand
    fbsFreqFlags = double(fbsBlock(6:blockSize:end) >= 0.5);
else
    fbsFreqFlags = zeros(1, params.numBS);
end
fbsAntennaEval = repmat(l(1), 1, params.numBS);
if numel(l) >= 2
    fbsAntennaEval(fbsFreqFlags >= 0.5) = l(2);
end

if numMbs > 0
    if params.gaControlsMbsCapacity
        mbsCapacityGenes = double(bestCore(fbsCount + (1:numMbs)) >= 0.5);
    else
        mbsCapacityGenes = zeros(1, numMbs);
    end
    if isempty(params.mbsBandPolicy)
        siteIsBaseMbsFinal = true(1, numMbs);
        siteFixedBandFinal = zeros(1, numMbs);
    else
        siteIsBaseMbsFinal = logical(reshape(params.mbsBandPolicy.siteIsBaseMbs, 1, []));
        siteFixedBandFinal = double(reshape(params.mbsBandPolicy.siteFixedBand, 1, []));
    end
    [mbsSlotMapFinal, mbsSlotBandsFinal] = build_mbs_slots_final( ...
        siteIsBaseMbsFinal, siteFixedBandFinal, mbsCapacityGenes);
    % Per-base-MBS capacity flags (1×numBaseMbs) for downstream consumers.
    mbsCapacityFlags = mbsCapacityGenes(siteIsBaseMbsFinal);
else
    mbsSlotMapFinal   = zeros(0, 3);
    mbsSlotBandsFinal = zeros(1, 0);
    mbsCapacityFlags  = zeros(1, 0);
end
bsBandIds = [fbsFreqFlags, mbsSlotBandsFinal];

    [~, ~, numUsers, transmittedPower, avg_rate_connected_bpsHz, fbsUsers, mbsUsers, ~, mbsCoverageUsers, mbsCapacityUsers] = SINREvaluation( ...
        fbsAntennaEval, fbsBlock(5:blockSize:end), fbsBlock(1:blockSize:end), fbsBlock(2:blockSize:end), fbsBlock(3:blockSize:end), params.numBS, ...
        fbsBlock(4:blockSize:end), mbs_y, mbs_x, mbs_height, mbs_power, ...
        0, params.spaceLimit(1), 0, params.spaceLimit(2), params.maxUsers, params.sinrThreshold, containsMbs, antennaObjectMbs, params.mbsCache, bsBandIds, mbsSlotMapFinal);

% Final controllable power (active FBS power + activated macro capacity
% carriers when the toggle is on, all in mW) -- mirrors the cost's power term
% in evaluatePopulation so the reported number matches what fed the fitness.
finalActiveFbsPower = sum(dbm_to_mw(fbsBlock(4:blockSize:end)) .* (fbsBlock(5:blockSize:end) >= 0.5));   % mW, off = 0
finalMacroCapPower = 0;
if numMbs > 0 && params.powerIncludesMacroCapacity
    finalMacroCapPower = sum(dbm_to_mw(mbs_power(siteIsBaseMbsFinal)) .* mbsCapacityFlags);
end
finalControlledPower      = finalActiveFbsPower + finalMacroCapPower;
finalNumActiveCapCarriers = sum(mbsCapacityFlags >= 0.5);

% Store raw physical metrics on history for callers to use
history.rawMetrics = struct( ...
    'numUsers',          numUsers, ...
    'fbsUsers',          fbsUsers, ...
    'mbsUsers',          mbsUsers, ...
    'mbsCoverageUsers',  mbsCoverageUsers, ...
    'mbsCapacityUsers',  mbsCapacityUsers, ...
    'transmittedPower',  transmittedPower, ...
    'controlledPower',           finalControlledPower, ...
    'numActiveCapacityCarriers', finalNumActiveCapCarriers, ...
    'avgRate',           avg_rate_connected_bpsHz, ...
    'fbsFreqFlags',      fbsFreqFlags, ...
    'mbsCapacityFlags',  mbsCapacityFlags);

if params.verbose > 0
    fprintf('\n=== Optimization Complete ===\n');
    fprintf('Total time: %.1f minutes\n', history.time.total/60);
    fprintf('Best Fitness: %.2f users\n', bestFitness);
    
    fprintf('The best individual performance: \n') 
    fprintf('Total Connected Users: %d\n', numUsers);
    fprintf(' - FBS-connected Users: %d\n', fbsUsers);
    fprintf(' - MBS-connected Users: %d (coverage: %d, capacity: %d)\n', ...
        mbsUsers, mbsCoverageUsers, mbsCapacityUsers);
    fprintf('Total Transmitted Power: %.2f mW\n', transmittedPower);
    fprintf('Avg. Sum Rate: %.2f bps/Hz\n', avg_rate_connected_bpsHz);

    
    fprintf('Final Parameters:\n');
    
    % Create parameter table for multiple BS
    numBS = params.numBS;
    paramNames = cell(6*numBS + numMbs, 1);
    for bs = 1:numBS
        base = (bs-1)*6;
        paramNames{base + 1} = sprintf('BS%d X (m)', bs);
        paramNames{base + 2} = sprintf('BS%d Y (m)', bs);
        paramNames{base + 3} = sprintf('BS%d Z (m)', bs);
        paramNames{base + 4} = sprintf('BS%d Power (dBm)', bs);
        paramNames{base + 5} = sprintf('BS%d Power Status', bs);
        paramNames{base + 6} = sprintf('BS%d fbsFreqFlag', bs);
    end
    for m = 1:numMbs
        paramNames{6*numBS + m} = sprintf('MBS%d CapacityOn', m);
    end

    disp(array2table(bestIndividual', ...
        'VariableNames', {'Value'}, ...
        'RowNames', paramNames));
    
    if params.enablePerformancePlotting
    % Enhanced visualization
    figure('Name', 'Optimization Results', 'Position', [100 100 1200 800]);
    
    % Fitness Progression
    subplot(2,2,1);
    hold on;
    
    % Ensure everything is a row vector
    gens = 1:gen;
    avg = history.avgFitness(1:gen)';
    stddev = history.stdFitness(1:gen)';
    best = history.bestFitness(1:gen)';
    
    % Shaded area for average ± std
    fill([gens, fliplr(gens)], ...
         [avg + stddev, fliplr(avg - stddev)], ...
         [1 0.7 0.7], ...
         'EdgeColor', 'none', ...
         'FaceAlpha', 0.3, ...
         'DisplayName', '±1 Std Dev');
    
    % Plot lines
    plot(gens, best, 'b-o', 'DisplayName', 'Best Fitness');
    plot(gens, avg,  'r--', 'LineWidth', 1.5, 'DisplayName', 'Average Fitness');

    legend('Location', 'best');
    xlabel('Generation');
    ylabel('Connected Users');
    title('Fitness Progression');
    grid on;

    % Operator Activity
    subplot(2,2,2);
    bar([history.crossovers(1:gen), history.mutations(1:gen)], 'stacked');
    legend('Crossovers', 'Mutations', 'Location', 'best');
    xlabel('Generation');
    ylabel('Operator Count');
    title('Genetic Operator Activity');
    grid on;
    
    % Spatial Distribution History
    subplot(2,2,3);
    hold on;
    colors = lines(numBS);
    for bs = 1:numBS
        colBase = (bs-1)*6;
        x = history.bestIndividuals(1:gen, colBase + 1);
        y = history.bestIndividuals(1:gen, colBase + 2);
        plot(x, y, 'o-', 'Color', colors(bs,:), 'DisplayName', sprintf('BS%d', bs));
    end
    xlabel('X Position (m)');
    ylabel('Y Position (m)');
    title('Base Station Position Evolution');
    legend('show');
    grid on;


    % Altitude Distribution
    subplot(2,2,4);
    altitudeData = zeros(gen, numBS);
    for bs = 1:numBS
        colBase = (bs-1)*6;
        altitudeData(:, bs) = history.bestIndividuals(1:gen, colBase + 3);
    end
    boxplot(altitudeData, ...
        'Labels', arrayfun(@(n)sprintf('BS%d',n), 1:numBS, 'UniformOutput', false));
    ylabel('Altitude (m)');
    title('Base Station Altitude Distribution');
    grid on;

    
    % trajectory plot 
    step = 6; 
    num_pairs = params.numBS;
    
    figure; 
    hold on; axis equal; grid on;
    title('Trajectories of Multiple XY Pairs');
    xlabel('X'); ylabel('Y');
    
    colors = lines(num_pairs);
    trajectory_handles = gobjects(num_pairs, 1);
    scatter(mbs_y,mbs_x, 'marker','x','MarkerEdgeColor','black', 'MarkerFaceColor','black')
    
    for k = 1:num_pairs
        col_x = (k-1)*step + 1;
        col_y = (k-1)*step + 2;
    
        x = history.bestIndividuals(:, col_x);
        y = history.bestIndividuals(:, col_y);
        xy = [x y];
    
        [unique_xy, ia, ~] = unique(xy, 'rows', 'stable');
        x_unique = unique_xy(:,1);
        y_unique = unique_xy(:,2);
    
        % Draw arrows with smaller arrowheads
        for i = 1:(size(unique_xy,1)-1)
            quiver(x_unique(i), y_unique(i), ...
                   x_unique(i+1) - x_unique(i), ...
                   y_unique(i+1) - y_unique(i), ...
                   0, 'Color', colors(k,:), 'LineWidth', 1.5, 'MaxHeadSize', 0.2);
        end
    
        % Scatter for legend handle
        trajectory_handles(k) = scatter(x_unique, y_unique, 50, colors(k,:), 'filled');
    
        % Offset for start text
        offset_x = 30; % Adjust as needed for your data scale
        offset_y = 30; % Adjust as needed for your data scale
    
        text(x_unique(1) + offset_x, y_unique(1) + offset_y, sprintf('Start %d', k), ...
            'FontSize', 15, 'FontWeight', 'bold', 'Color', colors(k,:), ...
            'VerticalAlignment', 'bottom', 'HorizontalAlignment', 'left');
    
        % Offset and size for point number labels
        for i = 1:length(x_unique)
            text(x_unique(i) + 10, y_unique(i) + 10, sprintf('%d', i), ...
                'FontSize', 13, 'Color', colors(k,:), ...
                'VerticalAlignment', 'bottom', 'HorizontalAlignment', 'right');
        end
    
        % Mark start and end points
        plot(x_unique(1), y_unique(1), 's', 'MarkerSize', 12, 'LineWidth', 2, 'Color', colors(k,:));
        plot(x_unique(end), y_unique(end), '*', 'MarkerSize', 12, 'LineWidth', 2, 'Color', colors(k,:));
    end
    
    % lgd = legend(trajectory_handles, {'FBS 1', 'FBS 2'}, 'Location', 'northwest');
    % set(lgd, 'FontSize', 14, 'FontWeight', 'bold', 'FontName', 'Arial');



    % power vs height plot
    figure;
    heights = history.bestIndividuals(1:gen, 3:6:end);
    powers  = history.bestIndividuals(1:gen, 4:6:end);
    generations = 1:gen;
    
    colors = lines(numBS);
    yyaxis left
    hold on;
    for bs = 1:numBS
        plot(generations, heights(:, bs), '-o', 'Color', colors(bs,:), 'DisplayName', sprintf('Height BS%d', bs));
    end
    ylabel('Height (m)');
    minHeight = min(heights(:));
    maxHeight = max(heights(:));
    ylim([minHeight-5, maxHeight+5]);
    
    yyaxis right
    for bs = 1:numBS
        plot(generations, powers(:, bs), '--', 'Color', colors(bs,:), 'DisplayName', sprintf('Power BS%d', bs));
    end
    ylabel('Transmitted Power (dBm)');
    minPower = min(powers(:));
    maxPower = max(powers(:));
    ylim([minPower-0.5, maxPower+0.5]);
    
    xlabel('Generation');
    title('Progression of Height and Power over Generations');
    legend('Location', 'bestoutside');
    grid on;

    % connected users per generation
    figure('Name', 'Connected Users per Generation', 'Position', [100 100 800 500]);
    plot(gens, history.bestConnectedUsers(1:gen), 'b-o', 'DisplayName', 'Best Connected Users');
    hold on;
    plot(gens, history.avgConnectedUsers(1:gen), 'r--', 'LineWidth', 1.5, 'DisplayName', 'Avg Connected Users');
    xlabel('Generation');
    ylabel('Connected Users');
    title('Connected Users Progression');
    legend('Location', 'best');
    grid on;

    end

end

if params.enableLogging
    logEntry = struct( ...
        'beta', params.fitnessWeights.beta, ...
        'gamma', params.fitnessWeights.gamma, ...
        'fbsWeight', params.fitnessWeights.fbsWeight, ...
        'fbsExponent', params.fitnessWeights.fbsExponent, ...
        'mutationProb', params.mutationProb, ...
        'crossoverProb', params.crossoverProb, ...
        'numFbs', params.numBS, ...
        'numMbs', numMbs, ...
        'finalXYZ', formatFinalLocations(bestIndividual, params.numBS), ...
        'powerStatus', formatPowerStatuses(bestIndividual, params.numBS), ...
        'totalPower', transmittedPower, ...
        'fbsPowers', formatFbsPowers(bestIndividual, params.numBS), ...
        'fbsFreqFlags', strjoin(string(fbsFreqFlags), ';'), ...
        'mbsCapacityFlags', strjoin(string(mbsCapacityFlags), ';'), ...
        'fbsConnected', fbsUsers, ...
        'mbsConnected', mbsUsers, ...
        'mbsCoverageConnected', mbsCoverageUsers, ...
        'mbsCapacityConnected', mbsCapacityUsers, ...
        'totalConnected', numUsers, ...
        'avgRate', avg_rate_connected_bpsHz);
    appendRunLog(params.logFile, logEntry);
end

end
function updateTrajectoryPlot(plotStruct, population, generation, bounds)
    ax = plotStruct.ax;
    if isempty(population)
        cla(ax);
        return;
    end

    cla(ax);
    hold(ax, 'on');
    x = population(:,1);
    y = population(:,2);
    z = population(:,3);
    status = population(:,5) >= 0.5;
    colorValues = generation * ones(size(x));

    if any(status)
        scatter3(ax, x(status), y(status), z(status), 60, colorValues(status), 'filled', ...
            'Marker', 'o', 'DisplayName', 'Active FBS');
    end
    if any(~status)
        scatter3(ax, x(~status), y(~status), z(~status), 60, colorValues(~status), ...
            'Marker', 'x', 'LineWidth', 1.5, 'DisplayName', 'Inactive FBS');
    end

    title(ax, sprintf('Population Trajectory (Gen %d)', generation));
    legend(ax, 'Location', 'best');
    axis(ax, 'tight');
    grid(ax, 'on');
    hold(ax, 'off');

    if size(bounds,1) >= 3
        xlim(ax, bounds(1,:));
        ylim(ax, bounds(2,:));
        zlim(ax, bounds(3,:));
    end
end

function finalXYZStr = formatFinalLocations(individual, numBS)
    triplets = strings(numBS, 1);
    for bs = 1:numBS
        idx = (bs-1)*6 + 1;
        coords = individual(idx:idx+2);
        triplets(bs) = sprintf('[%g,%g,%g]', coords);
    end
    finalXYZStr = strjoin(triplets, '; ');
end

function statusStr = formatPowerStatuses(individual, numBS)
    statuses = strings(numBS, 1);
    for bs = 1:numBS
        idx = (bs-1)*6 + 5;
        statuses(bs) = string(individual(idx));
    end
    statusStr = strjoin(statuses, '; ');
end

function powersStr = formatFbsPowers(individual, numBS)
    powers = strings(numBS, 1);
    for bs = 1:numBS
        idx = (bs-1)*6 + 4;
        powers(bs) = sprintf('%g', individual(idx));
    end
    powersStr = strjoin(powers, '; ');
end

function appendRunLog(filename, logEntry)
    logTable = struct2table(logEntry);
    if isfile(filename)
        writetable(logTable, filename, 'WriteMode', 'append', 'WriteVariableNames', false);
    else
        writetable(logTable, filename);
    end
end

function [slotMap, slotBands] = build_mbs_slots_final(siteIsBaseMbs, siteFixedBand, mbsGenes)
% Mirror of build_mbs_slots in evaluatePopulation.m. Kept local because both
% files need the same expansion and we don't want a third top-level helper
% just for this.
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
