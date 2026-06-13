
clc; clear; close all;
%% ==================== CHECK SPM ====================
% This will error if SPM is not installed
spm('defaults', 'FMRI');
spm_jobman('initcfg');
fprintf('\n');
fprintf('============================================================\n');
fprintf('  GRAPH THEORY ANALYSIS WITH SPM INTEGRATION\n');
fprintf('  SPM Version: %s\n', spm('version'));
fprintf('============================================================\n\n');
%% ==================== CONFIGURATION ====================
% Project directory
PROJECT_DIR = 'D:\fMRI_Study';
% Functional images directory pattern
% Example: PROJECT_DIR/subjects/sub-01/func/swrafMRI.nii
FUNC_PATTERN = fullfile(PROJECT_DIR, 'subjects', 'sub-%02d', 'func', 'swrafMRI.nii');
% Atlas file (e.g., AAL, Schaefer, or custom atlas)
ATLAS_FILE = fullfile(PROJECT_DIR, 'atlas', 'ROI_atlas.nii');
% ROI labels file (text file with ROI names, one per line)
ROI_LABELS_FILE = fullfile(PROJECT_DIR, 'atlas', 'ROI_labels.txt');
% Subject IDs
HCG_SUBJECTS = [1, 2, 3, 4, 5, 6, 7, 8];      % Healthy controls
GPG_SUBJECTS = [9, 10, 11, 12, 13, 14, 15, 16]; % Patients
% Confound files (motion parameters, CSF, WM signals)
% Set to '' if no confounds
CONFOUND_PATTERN = fullfile(PROJECT_DIR, 'subjects', 'sub-%02d', 'func', 'rp_afMRI.txt');
% TR (repetition time in seconds)
TR = 2.0;
% Bandpass filter (Hz), set to [] to skip
BANDPASS = [0.01, 0.1];
% Output directory
OUTPUT_DIR = fullfile(PROJECT_DIR, 'results', 'graph_theory');
% Threshold range
THRESHOLD_RANGE = 0.15:0.01:0.50;
%% ==================== LOAD ATLAS ====================
fprintf('[1] Loading atlas with SPM...\n');
if ~exist(ATLAS_FILE, 'file')
    error('Atlas file not found: %s\nPlease provide a valid atlas NIfTI file.', ATLAS_FILE);
end
% Use SPM to read atlas
atlasVol = spm_vol(ATLAS_FILE);
atlasData = spm_read_vols(atlasVol);
% Get unique ROI indices (excluding 0 = background)
roiIndices = unique(atlasData(:));
roiIndices(roiIndices == 0) = [];
nROIs = length(roiIndices);
fprintf('    Atlas loaded: %s\n', ATLAS_FILE);
fprintf('    Number of ROIs: %d\n', nROIs);
% Load ROI labels
if exist(ROI_LABELS_FILE, 'file')
    fid = fopen(ROI_LABELS_FILE, 'r');
    ROI_labels = textscan(fid, '%s', 'Delimiter', '\n');
    ROI_labels = ROI_labels{1};
    fclose(fid);
    
    if length(ROI_labels) ~= nROIs
        warning('Number of labels (%d) does not match number of ROIs (%d)', ...
            length(ROI_labels), nROIs);
        ROI_labels = cell(nROIs, 1);
        for i = 1:nROIs
            ROI_labels{i} = sprintf('ROI_%03d', roiIndices(i));
        end
    end
else
    ROI_labels = cell(nROIs, 1);
    for i = 1:nROIs
        ROI_labels{i} = sprintf('ROI_%03d', roiIndices(i));
    end
end
% Get ROI coordinates (center of mass)
ROI_coords = zeros(nROIs, 3);
for i = 1:nROIs
    [x, y, z] = ind2sub(size(atlasData), find(atlasData == roiIndices(i)));
    voxCoords = [mean(x), mean(y), mean(z), 1];
    mniCoords = atlasVol.mat * voxCoords';
    ROI_coords(i, :) = mniCoords(1:3)';
end
fprintf('    ROI coordinates computed (MNI space)\n\n');
%% ==================== EXTRACT TIMESERIES ====================
fprintf('[2] Extracting ROI timeseries using SPM...\n');
nHCG = length(HCG_SUBJECTS);
nGPG = length(GPG_SUBJECTS);
% Storage for timeseries
timeseries_HCG = cell(nHCG, 1);
timeseries_GPG = cell(nGPG, 1);
% Process HCG subjects
fprintf('    Processing HCG subjects:\n');
for s = 1:nHCG
    subID = HCG_SUBJECTS(s);
    funcFile = sprintf(FUNC_PATTERN, subID);
    
    fprintf('      Subject %d: %s\n', subID, funcFile);
    
    if ~exist(funcFile, 'file')
        warning('Functional file not found for subject %d', subID);
        continue;
    end
    
    % Load functional data with SPM
    funcVols = spm_vol(funcFile);
    nVolumes = length(funcVols);
    
    % Extract timeseries for each ROI
    ts = zeros(nVolumes, nROIs);
    
    for v = 1:nVolumes
        volData = spm_read_vols(funcVols(v));
        
        for r = 1:nROIs
            roiMask = (atlasData == roiIndices(r));
            roiVoxels = volData(roiMask);
            roiVoxels = roiVoxels(~isnan(roiVoxels) & roiVoxels ~= 0);
            
            if ~isempty(roiVoxels)
                ts(v, r) = mean(roiVoxels);
            end
        end
    end
    
    % Load and regress out confounds if available
    confoundFile = sprintf(CONFOUND_PATTERN, subID);
    if exist(confoundFile, 'file')
        confounds = load(confoundFile);
        
        % Add derivatives and squared terms
        confounds = [confounds, [zeros(1, size(confounds, 2)); diff(confounds)]];
        confounds = [confounds, confounds.^2];
        
        % Regress out confounds
        confounds = [ones(nVolumes, 1), confounds];
        beta = confounds \ ts;
        ts = ts - confounds * beta;
        
        fprintf('        Confounds regressed out\n');
    end
    
    % Bandpass filtering using SPM
    if ~isempty(BANDPASS)
        ts = spm_filter_timeseries(ts, TR, BANDPASS);
        fprintf('        Bandpass filtered [%.3f - %.3f Hz]\n', BANDPASS(1), BANDPASS(2));
    end
    
    % Z-score normalize
    ts = zscore(ts);
    
    timeseries_HCG{s} = ts;
end
% Process GPG subjects
fprintf('    Processing GPG subjects:\n');
for s = 1:nGPG
    subID = GPG_SUBJECTS(s);
    funcFile = sprintf(FUNC_PATTERN, subID);
    
    fprintf('      Subject %d: %s\n', subID, funcFile);
    
    if ~exist(funcFile, 'file')
        warning('Functional file not found for subject %d', subID);
        continue;
    end
    
    % Load functional data with SPM
    funcVols = spm_vol(funcFile);
    nVolumes = length(funcVols);
    
    % Extract timeseries for each ROI
    ts = zeros(nVolumes, nROIs);
    
    for v = 1:nVolumes
        volData = spm_read_vols(funcVols(v));
        
        for r = 1:nROIs
            roiMask = (atlasData == roiIndices(r));
            roiVoxels = volData(roiMask);
            roiVoxels = roiVoxels(~isnan(roiVoxels) & roiVoxels ~= 0);
            
            if ~isempty(roiVoxels)
                ts(v, r) = mean(roiVoxels);
            end
        end
    end
    
    % Load and regress out confounds
    confoundFile = sprintf(CONFOUND_PATTERN, subID);
    if exist(confoundFile, 'file')
        confounds = load(confoundFile);
        confounds = [confounds, [zeros(1, size(confounds, 2)); diff(confounds)]];
        confounds = [confounds, confounds.^2];
        confounds = [ones(nVolumes, 1), confounds];
        beta = confounds \ ts;
        ts = ts - confounds * beta;
    end
    
    % Bandpass filtering
    if ~isempty(BANDPASS)
        ts = spm_filter_timeseries(ts, TR, BANDPASS);
    end
    
    % Z-score normalize
    ts = zscore(ts);
    
    timeseries_GPG{s} = ts;
end
fprintf('\n');
%% ==================== COMPUTE CONNECTIVITY ====================
fprintf('[3] Computing connectivity matrices...\n');
FC_HCG = zeros(nROIs, nROIs, nHCG);
FC_GPG = zeros(nROIs, nROIs, nGPG);
% HCG connectivity
for s = 1:nHCG
    if isempty(timeseries_HCG{s})
        continue;
    end
    
    ts = timeseries_HCG{s};
    
    % Pearson correlation
    R = corrcoef(ts);
    
    % Fisher Z transform
    Z = atanh(R);
    Z(isinf(Z)) = 0;
    Z(isnan(Z)) = 0;
    
    % Ensure symmetry and zero diagonal
    Z = (Z + Z') / 2;
    Z(logical(eye(nROIs))) = 0;
    
    FC_HCG(:, :, s) = Z;
end
% GPG connectivity
for s = 1:nGPG
    if isempty(timeseries_GPG{s})
        continue;
    end
    
    ts = timeseries_GPG{s};
    
    R = corrcoef(ts);
    Z = atanh(R);
    Z(isinf(Z)) = 0;
    Z(isnan(Z)) = 0;
    Z = (Z + Z') / 2;
    Z(logical(eye(nROIs))) = 0;
    
    FC_GPG(:, :, s) = Z;
end
fprintf('    Connectivity matrices computed (Fisher Z)\n\n');
%% ==================== SAVE CONNECTIVITY FOR CONN IMPORT ====================
fprintf('[4] Saving connectivity matrices (CONN-compatible format)...\n');
if ~exist(OUTPUT_DIR, 'dir')
    mkdir(OUTPUT_DIR);
end
% Save in format compatible with CONN import
save(fullfile(OUTPUT_DIR, 'connectivity_matrices.mat'), ...
    'FC_HCG', 'FC_GPG', 'ROI_labels', 'ROI_coords', ...
    'HCG_SUBJECTS', 'GPG_SUBJECTS', 'nROIs', 'nHCG', 'nGPG');
fprintf('    Saved: connectivity_matrices.mat\n\n');
%% ==================== PREPROCESSING FOR GRAPH ANALYSIS ====================
fprintf('[5] Preprocessing for graph analysis...\n');
% Remove negative connections (optional, depends on your analysis)
for s = 1:nHCG
    M = FC_HCG(:,:,s);
    M(M < 0) = 0;
    FC_HCG(:,:,s) = M;
end
for s = 1:nGPG
    M = FC_GPG(:,:,s);
    M(M < 0) = 0;
    FC_GPG(:,:,s) = M;
end
fprintf('    Done.\n\n');
%% ==================== THRESHOLDING ====================
fprintf('[6] Proportional thresholding...\n');
nThresh = length(THRESHOLD_RANGE);
upperTriIdx = find(triu(ones(nROIs), 1));
nEdgesMax = length(upperTriIdx);
W_HCG = zeros(nROIs, nROIs, nThresh, nHCG);
W_GPG = zeros(nROIs, nROIs, nThresh, nGPG);
A_HCG = zeros(nROIs, nROIs, nThresh, nHCG);
A_GPG = zeros(nROIs, nROIs, nThresh, nGPG);
for s = 1:nHCG
    FC = FC_HCG(:,:,s);
    vals = FC(upperTriIdx);
    for t = 1:nThresh
        nKeep = max(1, round(THRESHOLD_RANGE(t) * nEdgesMax));
        sorted = sort(vals, 'descend');
        cutoff = sorted(min(nKeep, length(sorted)));
        W = FC;
        W(W < cutoff) = 0;
        W_HCG(:,:,t,s) = W;
        A_HCG(:,:,t,s) = double(W > 0);
    end
end
for s = 1:nGPG
    FC = FC_GPG(:,:,s);
    vals = FC(upperTriIdx);
    for t = 1:nThresh
        nKeep = max(1, round(THRESHOLD_RANGE(t) * nEdgesMax));
        sorted = sort(vals, 'descend');
        cutoff = sorted(min(nKeep, length(sorted)));
        W = FC;
        W(W < cutoff) = 0;
        W_GPG(:,:,t,s) = W;
        A_GPG(:,:,t,s) = double(W > 0);
    end
end
fprintf('    Done.\n\n');
%% ==================== GRAPH METRICS ====================
fprintf('[7] Computing graph metrics...\n');
metricNames = {'APL', 'BC', 'CC', 'Degree', 'GE', 'LE'};
metricLabels = {'Average Path Length', 'Betweenness Centrality', ...
    'Clustering Coefficient', 'Degree', 'Global Efficiency', 'Local Efficiency'};
nMetrics = length(metricNames);
nodalHCG = struct();
nodalGPG = struct();
globalHCG = struct();
globalGPG = struct();
for m = 1:nMetrics
    nodalHCG.(metricNames{m}) = zeros(nHCG, nROIs, nThresh);
    nodalGPG.(metricNames{m}) = zeros(nGPG, nROIs, nThresh);
    globalHCG.(metricNames{m}) = zeros(nHCG, nThresh);
    globalGPG.(metricNames{m}) = zeros(nGPG, nThresh);
end
fprintf('    HCG: ');
for s = 1:nHCG
    for t = 1:nThresh
        W = W_HCG(:,:,t,s);
        A = A_HCG(:,:,t,s);
        
        [nodalHCG.Degree(s,:,t), globalHCG.Degree(s,t)] = calcDegree(A);
        [nodalHCG.CC(s,:,t), globalHCG.CC(s,t)] = calcCC(W, A, nROIs);
        [nodalHCG.APL(s,:,t), globalHCG.APL(s,t), ...
         nodalHCG.GE(s,:,t), globalHCG.GE(s,t)] = calcPathMetrics(W, A, nROIs);
        [nodalHCG.LE(s,:,t), globalHCG.LE(s,t)] = calcLE(W, A, nROIs);
        [nodalHCG.BC(s,:,t), globalHCG.BC(s,t)] = calcBC(A, nROIs);
    end
    fprintf('%d ', s);
end
fprintf('\n');
fprintf('    GPG: ');
for s = 1:nGPG
    for t = 1:nThresh
        W = W_GPG(:,:,t,s);
        A = A_GPG(:,:,t,s);
        
        [nodalGPG.Degree(s,:,t), globalGPG.Degree(s,t)] = calcDegree(A);
        [nodalGPG.CC(s,:,t), globalGPG.CC(s,t)] = calcCC(W, A, nROIs);
        [nodalGPG.APL(s,:,t), globalGPG.APL(s,t), ...
         nodalGPG.GE(s,:,t), globalGPG.GE(s,t)] = calcPathMetrics(W, A, nROIs);
        [nodalGPG.LE(s,:,t), globalGPG.LE(s,t)] = calcLE(W, A, nROIs);
        [nodalGPG.BC(s,:,t), globalGPG.BC(s,t)] = calcBC(A, nROIs);
    end
    fprintf('%d ', s);
end
fprintf('\n\n');
%% ==================== AUC INTEGRATION ====================
fprintf('[8] AUC integration...\n');
intRange = THRESHOLD_RANGE(end) - THRESHOLD_RANGE(1);
aucNodalHCG = struct();
aucNodalGPG = struct();
aucGlobalHCG = struct();
aucGlobalGPG = struct();
for m = 1:nMetrics
    mn = metricNames{m};
    
    aucNodalHCG.(mn) = zeros(nHCG, nROIs);
    aucNodalGPG.(mn) = zeros(nGPG, nROIs);
    aucGlobalHCG.(mn) = zeros(nHCG, 1);
    aucGlobalGPG.(mn) = zeros(nGPG, 1);
    
    for s = 1:nHCG
        for roi = 1:nROIs
            curve = squeeze(nodalHCG.(mn)(s, roi, :));
            curve(isnan(curve) | isinf(curve)) = 0;
            aucNodalHCG.(mn)(s, roi) = trapz(THRESHOLD_RANGE, curve) / intRange;
        end
        curve = globalHCG.(mn)(s, :);
        curve(isnan(curve) | isinf(curve)) = 0;
        aucGlobalHCG.(mn)(s) = trapz(THRESHOLD_RANGE, curve) / intRange;
    end
    
    for s = 1:nGPG
        for roi = 1:nROIs
            curve = squeeze(nodalGPG.(mn)(s, roi, :));
            curve(isnan(curve) | isinf(curve)) = 0;
            aucNodalGPG.(mn)(s, roi) = trapz(THRESHOLD_RANGE, curve) / intRange;
        end
        curve = globalGPG.(mn)(s, :);
        curve(isnan(curve) | isinf(curve)) = 0;
        aucGlobalGPG.(mn)(s) = trapz(THRESHOLD_RANGE, curve) / intRange;
    end
end
fprintf('    Done.\n\n');
%% ==================== STATISTICAL ANALYSIS ====================
fprintf('[9] Statistical analysis...\n\n');
outputFile = fullfile(OUTPUT_DIR, 'graph_theory_results.txt');
fid = fopen(outputFile, 'w');
results = struct();
for m = 1:nMetrics
    mn = metricNames{m};
    label = metricLabels{m};
    
    fprintf('===========================================\n');
    fprintf('%s:\n\n', label);
    fprintf('%-22s %8s %8s %5s %10s %10s\n', 'ROI', 'beta', 'T', 'dof', 'p-unc', 'p-FDR');
    
    fprintf(fid, '===========================================\n');
    fprintf(fid, '%s:\n\n', label);
    fprintf(fid, '%-22s %8s %8s %5s %10s %10s\n', 'ROI', 'beta', 'T', 'dof', 'p-unc', 'p-FDR');
    
    % Network level
    hcgG = aucGlobalHCG.(mn);
    gpgG = aucGlobalGPG.(mn);
    hcgG = hcgG(~isnan(hcgG) & ~isinf(hcgG));
    gpgG = gpgG(~isnan(gpgG) & ~isinf(gpgG));
    
    if length(hcgG) >= 2 && length(gpgG) >= 2
        [~, p, ~, stat] = ttest2(gpgG, hcgG, 'Vartype', 'unequal');
        beta = mean(gpgG) - mean(hcgG);
        fprintf('%-22s %8.2f %8.2f %5d %10.6f\n', 'network', beta, stat.tstat, round(stat.df), p);
        fprintf(fid, '%-22s %8.2f %8.2f %5d %10.6f\n', 'network', beta, stat.tstat, round(stat.df), p);
    end
    
    % Nodal level
    beta = zeros(nROIs, 1);
    tVal = zeros(nROIs, 1);
    dfVal = zeros(nROIs, 1);
    pVal = ones(nROIs, 1);
    valid = false(nROIs, 1);
    
    for roi = 1:nROIs
        hcgN = aucNodalHCG.(mn)(:, roi);
        gpgN = aucNodalGPG.(mn)(:, roi);
        hcgN = hcgN(~isnan(hcgN) & ~isinf(hcgN));
        gpgN = gpgN(~isnan(gpgN) & ~isinf(gpgN));
        
        if length(hcgN) >= 2 && length(gpgN) >= 2
            [~, p, ~, stat] = ttest2(gpgN, hcgN, 'Vartype', 'unequal');
            beta(roi) = mean(gpgN) - mean(hcgN);
            tVal(roi) = stat.tstat;
            dfVal(roi) = round(stat.df);
            pVal(roi) = p;
            valid(roi) = true;
        end
    end
    
    % FDR
    validIdx = find(valid);
    pFDR = ones(nROIs, 1);
    if ~isempty(validIdx)
        [sortedP, sortI] = sort(pVal(validIdx));
        m_fdr = length(validIdx);
        pAdj = sortedP .* m_fdr ./ (1:m_fdr)';
        for i = m_fdr-1:-1:1
            pAdj(i) = min(pAdj(i), pAdj(i+1));
        end
        pAdj = min(pAdj, 1);
        pFDR(validIdx(sortI)) = pAdj;
    end
    
    % Sort and print
    [~, order] = sort(pVal);
    for i = 1:length(order)
        roi = order(i);
        if ~valid(roi)
            continue;
        end
        
        name = ROI_labels{roi};
        if length(name) > 20
            name = [name(1:17) '...'];
        end
        
        fprintf('%-22s %8.2f %8.2f %5d %10.6f %10.6f\n', ...
            name, beta(roi), tVal(roi), dfVal(roi), pVal(roi), pFDR(roi));
        fprintf(fid, '%-22s %8.2f %8.2f %5d %10.6f %10.6f\n', ...
            name, beta(roi), tVal(roi), dfVal(roi), pVal(roi), pFDR(roi));
    end
    
    fprintf('\n\n');
    fprintf(fid, '\n\n');
    
    results.(mn).beta = beta;
    results.(mn).t = tVal;
    results.(mn).df = dfVal;
    results.(mn).pUnc = pVal;
    results.(mn).pFDR = pFDR;
end
fclose(fid);
%% ==================== SAVE ALL RESULTS ====================
fprintf('[10] Saving all results...\n');
save(fullfile(OUTPUT_DIR, 'graph_analysis_complete.mat'), ...
    'results', 'aucNodalHCG', 'aucNodalGPG', 'aucGlobalHCG', 'aucGlobalGPG', ...
    'nodalHCG', 'nodalGPG', 'globalHCG', 'globalGPG', ...
    'FC_HCG', 'FC_GPG', 'timeseries_HCG', 'timeseries_GPG', ...
    'ROI_labels', 'ROI_coords', 'THRESHOLD_RANGE', ...
    'HCG_SUBJECTS', 'GPG_SUBJECTS', 'nHCG', 'nGPG', 'nROIs');
fprintf('    Results saved to: %s\n', OUTPUT_DIR);
fprintf('\n============================================================\n');
fprintf('  ANALYSIS COMPLETE\n');
fprintf('============================================================\n\n');
%% ==================== SPM HELPER FUNCTION ====================
function ts_filtered = spm_filter_timeseries(ts, TR, bandpass)
    % Bandpass filtering using SPM's approach
    [nVols, nROIs] = size(ts);
    
    % Create filter
    K.RT = TR;
    K.HParam = 1 / bandpass(1);  % High-pass cutoff
    K.row = 1:nVols;
    K = spm_filter(K);
    
    % Apply filter
    ts_filtered = zeros(size(ts));
    for r = 1:nROIs
        ts_filtered(:, r) = spm_filter(K, ts(:, r));
    end
    
    % Low-pass filter (simple moving average or Butterworth)
    if bandpass(2) < 1/(2*TR)  % Nyquist check
        fc = bandpass(2) / (1/(2*TR));  % Normalized frequency
        [b, a] = butter(2, fc, 'low');
        for r = 1:nROIs
            ts_filtered(:, r) = filtfilt(b, a, ts_filtered(:, r));
        end
    end
end
%% ==================== GRAPH METRIC FUNCTIONS ====================
function [nodeVal, globalVal] = calcDegree(A)
    nodeVal = sum(A, 2)';
    globalVal = mean(nodeVal);
end
function [nodeVal, globalVal] = calcCC(W, A, n)
    maxW = max(W(:));
    if maxW > 0
        Wn = W / maxW;
    else
        Wn = W;
    end
    Wc = Wn .^ (1/3);
    
    nodeVal = zeros(1, n);
    for i = 1:n
        k = sum(A(i,:));
        if k < 2
            continue;
        end
        nbrs = find(A(i,:));
        tri = 0;
        for j = 1:length(nbrs)
            for h = j+1:length(nbrs)
                if A(nbrs(j), nbrs(h)) > 0
                    tri = tri + Wc(i,nbrs(j)) * Wc(nbrs(j),nbrs(h)) * Wc(nbrs(h),i);
                end
            end
        end
        nodeVal(i) = 2 * tri / (k * (k-1));
    end
    globalVal = mean(nodeVal);
end
function [aplNode, aplGlobal, geNode, geGlobal] = calcPathMetrics(W, A, n)
    L = zeros(n);
    for i = 1:n
        for j = 1:n
            if A(i,j) > 0 && W(i,j) > 0
                L(i,j) = 1 / W(i,j);
            end
        end
    end
    
    D = inf(n);
    D(logical(eye(n))) = 0;
    
    for src = 1:n
        dist = inf(1, n);
        dist(src) = 0;
        visited = false(1, n);
        
        for iter = 1:n
            unvis = dist;
            unvis(visited) = inf;
            [dMin, u] = min(unvis);
            if isinf(dMin), break; end
            visited(u) = true;
            
            for v = 1:n
                if ~visited(v) && L(u,v) > 0
                    if dist(u) + L(u,v) < dist(v)
                        dist(v) = dist(u) + L(u,v);
                    end
                end
            end
        end
        D(src,:) = dist;
    end
    
    aplNode = zeros(1, n);
    geNode = zeros(1, n);
    for i = 1:n
        paths = D(i,:);
        validP = paths(~isinf(paths) & paths > 0);
        if ~isempty(validP)
            aplNode(i) = mean(validP);
        end
        
        invSum = 0;
        for j = 1:n
            if i ~= j && D(i,j) > 0 && ~isinf(D(i,j))
                invSum = invSum + 1/D(i,j);
            end
        end
        geNode(i) = invSum / (n-1);
    end
    
    allP = D(~eye(n));
    validAll = allP(~isinf(allP) & allP > 0);
    if ~isempty(validAll)
        aplGlobal = mean(validAll);
    else
        aplGlobal = 0;
    end
    geGlobal = mean(geNode);
end
function [nodeVal, globalVal] = calcLE(W, A, n)
    nodeVal = zeros(1, n);
    
    for i = 1:n
        nbrs = find(A(i,:));
        k = length(nbrs);
        if k < 2
            continue;
        end
        
        Ws = W(nbrs, nbrs);
        As = A(nbrs, nbrs);
        
        Ls = zeros(k);
        for ii = 1:k
            for jj = 1:k
                if As(ii,jj) > 0 && Ws(ii,jj) > 0
                    Ls(ii,jj) = 1 / Ws(ii,jj);
                end
            end
        end
        
        Ds = inf(k);
        Ds(logical(eye(k))) = 0;
        for src = 1:k
            dist = inf(1, k);
            dist(src) = 0;
            visited = false(1, k);
            for iter = 1:k
                unvis = dist;
                unvis(visited) = inf;
                [dMin, u] = min(unvis);
                if isinf(dMin), break; end
                visited(u) = true;
                for v = 1:k
                    if ~visited(v) && Ls(u,v) > 0
                        if dist(u) + Ls(u,v) < dist(v)
                            dist(v) = dist(u) + Ls(u,v);
                        end
                    end
                end
            end
            Ds(src,:) = dist;
        end
        
        effSum = 0;
        for ii = 1:k
            for jj = 1:k
                if ii ~= jj && Ds(ii,jj) > 0 && ~isinf(Ds(ii,jj))
                    effSum = effSum + 1/Ds(ii,jj);
                end
            end
        end
        nodeVal(i) = effSum / (k * (k-1));
    end
    
    globalVal = mean(nodeVal);
end
function [nodeVal, globalVal] = calcBC(A, n)
    L = double(A > 0);
    
    D = inf(n);
    D(logical(eye(n))) = 0;
    for src = 1:n
        dist = inf(1, n);
        dist(src) = 0;
        visited = false(1, n);
        for iter = 1:n
            unvis = dist;
            unvis(visited) = inf;
            [dMin, u] = min(unvis);
            if isinf(dMin), break; end
            visited(u) = true;
            for v = 1:n
                if ~visited(v) && L(u,v) > 0
                    if dist(u) + 1 < dist(v)
                        dist(v) = dist(u) + 1;
                    end
                end
            end
        end
        D(src,:) = dist;
    end
    
    nodeVal = zeros(1, n);
    for s = 1:n
        for t = 1:n
            if s == t || isinf(D(s,t))
                continue;
            end
            for k = 1:n
                if k == s || k == t
                    continue;
                end
                if abs(D(s,k) + D(k,t) - D(s,t)) < 1e-9
                    nodeVal(k) = nodeVal(k) + 1;
                end
            end
        end
    end
    
    nodeVal = nodeVal / 2;
    normFactor = (n-1) * (n-2);
    if normFactor > 0
        nodeVal = nodeVal / normFactor;
    end
    
    globalVal = mean(nodeVal);
end