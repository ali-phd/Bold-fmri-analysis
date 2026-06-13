clc; clear; close all;
%% Configuration
fprintf('============================================================\n');
fprintf(' Seed-to-Voxel gPPI Analysis\n');
fprintf(' Seed: Medial Frontal Cortex | Motor Task fMRI\n');
fprintf(' HCG vs Glioblastoma (GPG)\n');
fprintf('============================================================\n\n');
% Paths
spm_path = '/path/to/spm12';
root_dir = '/path/to/Project';
addpath(spm_path);
spm('defaults', 'FMRI');
spm_jobman('initcfg');
% Directories
data_dir    = fullfile(root_dir, 'data');
HC_dir      = fullfile(data_dir, 'HCG');
GBM_dir     = fullfile(data_dir, 'GPG');
results_dir = fullfile(root_dir, 'results', 'Seed_to_Voxel');
roi_glm_dir = fullfile(root_dir, 'results', 'ROI_to_ROI', 'GLM_firstlevel');
create_output_directories(results_dir);
% Acquisition parameters
TR            = 2.0;
n_vols_task   = 200;
block_dur_sec = 20;
rest_dur_sec  = 20;
n_blocks      = 12;
conditions    = {'RightHand', 'LeftHand', 'Bimanual'};
n_conds       = length(conditions);
% Statistical thresholds
vox_thresh = 0.05;
cluster_k  = 5;
% Seed definition: Medial Frontal Cortex
seed_def.name       = 'MedFC';
seed_def.full_name  = 'Frontal Medial Cortex';
seed_def.MNI_center = [-4, 36, 24];
seed_def.radius_mm  = 12;
% Atlas regions with Harvard-Oxford coordinates and radii
% Format: {name, full_name, MNI_center, radius_mm}
atlas_regions = {
    'MedFC',    'Frontal Medial Cortex',                              [-4,  36,  24], 12;
    'FP_r',     'Frontal Pole Right',                                 [28,  60,   0], 24;
    'FP_l',     'Frontal Pole Left',                                  [-28, 60,   0], 23;
    'PC',       'Cingulate Gyrus, posterior division',                [0,  -30,  28], 17;
    'PaCiG_r',  'Paracingulate Gyrus Right',                          [8,   42,  20], 14;
    'PaCiG_l',  'Paracingulate Gyrus Left',                           [-8,  42,  20], 13;
    'AG_r',     'Angular Gyrus Right',                                [50, -56,  30], 21;
    'SFG_r',    'Superior Frontal Gyrus Right',                       [22,  24,  52], 21;
    'SFG_l',    'Superior Frontal Gyrus Left',                        [-22, 24,  52], 19;
    'Precuneous', 'Precuneous Cortex',                                [0,  -60,  30], 20;
    'SubCalC',  'Subcallosal Cortex',                                 [0,   20, -12], 13;
    'AC',       'Cingulate Gyrus, anterior division',                 [0,   28,  18], 17;
    'pMTG_r',   'Middle Temporal Gyrus, posterior division Right',    [60, -30,  -6], 13;
    'aMTG_r',   'Middle Temporal Gyrus, anterior division Right',     [56,  -4, -22],  9;
    'pPaHC_r',  'Parahippocampal Gyrus, posterior division Right',    [24, -32, -16],  8;
    'Hippocampus_l', 'Hippocampus Left',                              [-26,-22, -14], 11;
    'Hippocampus_r', 'Hippocampus Right',                             [26, -22, -14], 10;
    'Ver45',    'Vermis 4 5',                                         [0,  -52, -20], 10;
    'pITG_r',   'Inferior Temporal Gyrus, posterior division Right',  [54, -40, -20], 13;
    'Accumbens_r', 'Accumbens Right',                                 [10,  12,  -6],  5;
    'Caudate_l',   'Caudate Left',                                    [-12, 14,   6],  8;
};
n_atlas = size(atlas_regions, 1);
% Subject configuration
n_subjects   = 25;
HC_subjects  = arrayfun(@(x) sprintf('HCG_%03d', x), 1:n_subjects, 'UniformOutput', false);
GBM_subjects = arrayfun(@(x) sprintf('GPG_%03d', x), 1:n_subjects, 'UniformOutput', false);
group_info(1).name  = 'HCG';
group_info(1).dir   = HC_dir;
group_info(1).subjs = HC_subjects;
group_info(2).name  = 'GPG';
group_info(2).dir   = GBM_dir;
group_info(2).subjs = GBM_subjects;
fprintf('[CONFIG] Seed: %s at [%d %d %d] r=%dmm\n', ...
    seed_def.name, seed_def.MNI_center, seed_def.radius_mm);
fprintf('[CONFIG] Atlas regions: %d\n\n', n_atlas);
%% Section 1: Build Seed and Atlas Masks
fprintf('--- Section 1: Building Masks ---\n');
% Load reference volume
ref_func = spm_select('FPList', fullfile(HC_dir, HC_subjects{1}, 'func'), '^swar.*\.nii$');
if isempty(ref_func)
    error('Reference functional image not found. Check path: %s', fullfile(HC_dir, HC_subjects{1}, 'func'));
end
Vref_all = spm_vol(ref_func);
Vref     = Vref_all(1);
dims_ref = Vref.dim;
M_ref    = Vref.mat;
% Create MNI coordinate grid
[Xg, Yg, Zg] = ndgrid(1:dims_ref(1), 1:dims_ref(2), 1:dims_ref(3));
n_vox_total = numel(Xg);
vox_coords  = [Xg(:), Yg(:), Zg(:), ones(n_vox_total, 1)]';
mni_coords  = (M_ref * vox_coords)';
mni_coords  = mni_coords(:, 1:3);
% Build seed mask
seed_dists    = sqrt(sum((mni_coords - seed_def.MNI_center).^2, 2));
seed_mask_vec = seed_dists <= seed_def.radius_mm;
seed_mask_3D  = reshape(seed_mask_vec, dims_ref);
n_seed_vox    = sum(seed_mask_vec);
fprintf('  Seed voxels: %d\n', n_seed_vox);
% Save seed mask
seed_mask_file = fullfile(results_dir, 'seed_masks', 'MedFC_seed_mask.nii');
save_nifti_mask(Vref, seed_mask_file, seed_mask_3D, ...
    sprintf('MedFC seed: [%d %d %d] r=%dmm', seed_def.MNI_center, seed_def.radius_mm));
% Build atlas masks and compute sizes
atlas_masks = false(n_vox_total, n_atlas);
atlas_sizes = zeros(n_atlas, 1);
for i = 1:n_atlas
    center = atlas_regions{i, 3};
    radius = atlas_regions{i, 4};
    dists  = sqrt(sum((mni_coords - center).^2, 2));
    atlas_masks(:, i) = dists <= radius;
    atlas_sizes(i) = sum(atlas_masks(:, i));
end
% Create brain mask
n_mean_vols = min(10, length(Vref_all));
vol_sum = zeros(dims_ref);
for v = 1:n_mean_vols
    vol_sum = vol_sum + spm_read_vols(Vref_all(v));
end
mean_vol = vol_sum / n_mean_vols;
brain_mask = mean_vol > (0.3 * mean(mean_vol(mean_vol > 0)));
vox_brain  = find(brain_mask);
n_vox_brain = length(vox_brain);
fprintf('  Brain voxels: %d\n', n_vox_brain);
fprintf('[OK] Masks ready.\n\n');
%% Section 2: Extract Seed Time Series and Compute gPPI Maps
fprintf('--- Section 2: gPPI Analysis ---\n');
hrf = spm_hrf(TR);
zmap_files_HCG = {};
zmap_files_GPG = {};
for g = 1:2
    gname = group_info(g).name;
    gdir  = group_info(g).dir;
    subjs = group_info(g).subjs;
    
    fprintf('\n[GROUP: %s]\n', gname);
    
    for s = 1:n_subjects
        subj_id  = subjs{s};
        subj_dir = fullfile(gdir, subj_id);
        func_dir = fullfile(subj_dir, 'func');
        glm_dir  = fullfile(roi_glm_dir, gname, subj_id);
        ts_dir   = fullfile(results_dir, 'seed_timeseries', gname);
        map_dir  = fullfile(results_dir, 'gPPI_maps', gname);
        
        fprintf('  Processing: %s ... ', subj_id);
        
        % Load functional data
        func_files = load_functional_data(glm_dir, func_dir);
        if isempty(func_files)
            fprintf('SKIP (no data)\n');
            continue;
        end
        
        V_func = spm_vol(func_files);
        n_t = length(V_func);
        
        % Read 4D data
        data_4D = zeros([dims_ref, n_t], 'single');
        for t = 1:n_t
            data_4D(:,:,:,t) = single(spm_read_vols(V_func(t)));
        end
        data_2D = reshape(data_4D, [], n_t);
        
        % Extract seed time series
        ts_seed = extract_seed_timeseries(data_2D, seed_mask_vec, TR);
        if isempty(ts_seed)
            fprintf('SKIP (seed extraction failed)\n');
            continue;
        end
        
        % Save seed time series
        save(fullfile(ts_dir, sprintf('seed_TS_%s.mat', subj_id)), 'ts_seed');
        
        % Load motion parameters
        motion_params = load_motion_params(func_dir, n_t);
        
        % Load or create task design
        [X_task, SPM_data] = load_task_design(glm_dir, n_t, TR, n_conds, n_blocks, ...
            block_dur_sec, rest_dur_sec, hrf);
        
        % Create gPPI regressors
        ts_neural = deconvolve_hrf(ts_seed, hrf, n_t);
        PPI_regs = create_ppi_regressors(ts_neural, SPM_data, n_t, TR, n_conds, ...
            n_blocks, block_dur_sec, rest_dur_sec, hrf);
        
        % Build full design matrix
        X_full = build_design_matrix(n_t, ts_seed, X_task, PPI_regs, motion_params);
        
        % Compute gPPI maps
        [t_map, z_map] = compute_gppi_maps(data_2D, X_full, vox_brain, n_t, n_conds, dims_ref);
        
        % Save maps
        t_file = fullfile(map_dir, sprintf('tmap_gPPI_%s.nii', subj_id));
        z_file = fullfile(map_dir, sprintf('zmap_gPPI_%s.nii', subj_id));
        
        save_nifti_volume(Vref, t_file, t_map, sprintf('gPPI t-map: %s', subj_id));
        save_nifti_volume(Vref, z_file, z_map, sprintf('gPPI z-map: %s', subj_id));
        
        if g == 1
            zmap_files_HCG{end+1} = z_file;
        else
            zmap_files_GPG{end+1} = z_file;
        end
        
        fprintf('OK (max|t|=%.2f)\n', max(abs(t_map(:))));
        
        clear data_4D data_2D;
    end
end
fprintf('\nZ-maps: HCG=%d, GPG=%d\n', length(zmap_files_HCG), length(zmap_files_GPG));
%% Section 3: Second-Level SPM Analysis
fprintf('\n--- Section 3: Second-Level Analysis ---\n');
% Within-group analyses
for g = 1:2
    gname = group_info(g).name;
    if g == 1
        zfiles = zmap_files_HCG;
    else
        zfiles = zmap_files_GPG;
    end
    
    if length(zfiles) < 5
        fprintf('  [%s] Insufficient subjects. Skipping.\n', gname);
        continue;
    end
    
    sl_dir = fullfile(results_dir, 'second_level', sprintf('within_%s', gname));
    fprintf('  Within-group %s (%d subjects)... ', gname, length(zfiles));
    
    run_within_group_spm(sl_dir, zfiles, vox_thresh, cluster_k, seed_def.name, gname);
    fprintf('OK\n');
end
% Between-group analysis
if length(zmap_files_HCG) >= 5 && length(zmap_files_GPG) >= 5
    sl_between = fullfile(results_dir, 'second_level', 'between_HCG_GPG');
    fprintf('  Between-group HCG vs GPG... ');
    
    run_between_group_spm(sl_between, zmap_files_HCG, zmap_files_GPG, vox_thresh, cluster_k);
    fprintf('OK\n');
end
%% Section 4: Atlas-Based Voxel Counting (Table 4-9 Format)
fprintf('\n--- Section 4: Atlas Voxel Count ---\n');
df_within = n_subjects - 1;
t_crit = tinv(1 - vox_thresh, df_within);
for g = 1:2
    gname = group_info(g).name;
    sl_dir = fullfile(results_dir, 'second_level', sprintf('within_%s', gname));
    
    % Load threshold map
    thresh_map = load_threshold_map(sl_dir, dims_ref, ...
        (g==1)*zmap_files_HCG + (g==2)*zmap_files_GPG, t_crit);
    
    if g == 1
        zfiles = zmap_files_HCG;
    else
        zfiles = zmap_files_GPG;
    end
    thresh_map = load_threshold_map(sl_dir, dims_ref, zfiles, t_crit);
    
    suprathresh_vec = thresh_map(:);
    total_voxels = sum(suprathresh_vec);
    
    % Print header
    fprintf('\n');
    fprintf('============================================================\n');
    fprintf(' %s Group Results\n', gname);
    fprintf(' Total suprathreshold voxels: %d\n', total_voxels);
    fprintf('============================================================\n\n');
    
    % Count and display results
    results = compute_atlas_counts(suprathresh_vec, atlas_masks, atlas_sizes, ...
        atlas_regions, total_voxels);
    
    display_results(results);
    
    % Save results
    save_results_table(results, fullfile(results_dir, 'tables', sprintf('voxel_counts_%s.mat', gname)));
end
%% Section 5: Visualization
fprintf('\n--- Section 5: Visualization ---\n');
create_visualizations(results_dir, group_info, dims_ref, zmap_files_HCG, zmap_files_GPG);
fprintf('\n============================================================\n');
fprintf(' Analysis Complete\n');
fprintf(' Results: %s\n', results_dir);
fprintf('============================================================\n');
%% ========================================================================
% HELPER FUNCTIONS
%% ========================================================================
function create_output_directories(results_dir)
    subdirs = {'seed_masks', 'seed_timeseries', 'seed_timeseries/HCG', ...
        'seed_timeseries/GPG', 'gPPI_maps', 'gPPI_maps/HCG', 'gPPI_maps/GPG', ...
        'second_level', 'second_level/within_HCG', 'second_level/within_GPG', ...
        'second_level/between_HCG_GPG', 'figures', 'tables'};
    
    for i = 1:length(subdirs)
        d = fullfile(results_dir, subdirs{i});
        if ~exist(d, 'dir')
            mkdir(d);
        end
    end
end
function save_nifti_mask(Vref, filepath, data_3D, description)
    V = Vref;
    V.fname = filepath;
    V.dt = [spm_type('uint8') 0];
    V.n = [1 1];
    V.descrip = description;
    spm_write_vol(V, uint8(data_3D));
end
function save_nifti_volume(Vref, filepath, data_3D, description)
    V = Vref;
    V.fname = filepath;
    V.dt = [spm_type('float32') 0];
    V.n = [1 1];
    V.descrip = description;
    spm_write_vol(V, single(data_3D));
end
function func_files = load_functional_data(glm_dir, func_dir)
    func_files = spm_select('FPList', glm_dir, '^Res_.*\.nii$');
    if isempty(func_files)
        func_files = spm_select('FPList', func_dir, '^swar.*task.*\.nii$');
    end
    if isempty(func_files)
        func_files = spm_select('FPList', func_dir, '^swar.*\.nii$');
    end
end
function ts_seed = extract_seed_timeseries(data_2D, seed_mask_vec, TR)
    seed_data = data_2D(seed_mask_vec, :);
    seed_var = var(seed_data, [], 2);
    valid_vox = seed_var > prctile(seed_var, 10);
    
    if sum(valid_vox) < 3
        ts_seed = [];
        return;
    end
    
    seed_valid = seed_data(valid_vox, :);
    
    % SNR-weighted average
    snr_weights = mean(abs(seed_valid), 2) ./ (std(seed_valid, [], 2) + eps);
    snr_weights = snr_weights / sum(snr_weights);
    ts_seed_raw = (snr_weights' * seed_valid)';
    
    % Demean and filter
    ts_seed_raw = ts_seed_raw - mean(ts_seed_raw);
    
    fs = 1 / TR;
    Wn = [0.01, 0.08] / (fs / 2);
    Wn(1) = max(Wn(1), 0.001);
    Wn(2) = min(Wn(2), 0.999);
    
    [b, a] = butter(3, Wn, 'bandpass');
    ts_seed = filtfilt(b, a, ts_seed_raw);
end
function motion_params = load_motion_params(func_dir, n_t)
    rp_file = spm_select('FPList', func_dir, '^rp_.*\.txt$');
    if ~isempty(rp_file)
        motion_params = load(rp_file);
        if size(motion_params, 1) > n_t
            motion_params = motion_params(1:n_t, :);
        elseif size(motion_params, 1) < n_t
            motion_params = [motion_params; zeros(n_t - size(motion_params, 1), 6)];
        end
    else
        motion_params = zeros(n_t, 6);
    end
end
function [X_task, SPM_data] = load_task_design(glm_dir, n_t, TR, n_conds, n_blocks, ...
    block_dur, rest_dur, hrf)
    
    SPM_data = [];
    spm_file = fullfile(glm_dir, 'SPM.mat');
    
    if exist(spm_file, 'file')
        loaded = load(spm_file, 'SPM');
        SPM_data = loaded.SPM;
        X_design = SPM_data.xX.X;
        X_task = X_design(:, 1:min(n_conds, size(X_design, 2)));
        
        if size(X_task, 1) ~= n_t
            X_task = adjust_matrix_rows(X_task, n_t);
        end
    else
        X_task = build_task_design(n_t, TR, n_conds, n_blocks, block_dur, rest_dur, hrf);
    end
end
function X_task = build_task_design(n_t, TR, n_conds, n_blocks, block_dur, rest_dur, hrf)
    X_task = zeros(n_t, n_conds);
    
    for c = 1:n_conds
        boxcar = zeros(n_t, 1);
        for b = 1:n_blocks
            offset = (c - 1) * n_blocks * (block_dur + rest_dur);
            t_start = round((offset + (b - 1) * (block_dur + rest_dur) + rest_dur) / TR) + 1;
            t_end = round((offset + (b - 1) * (block_dur + rest_dur) + rest_dur + block_dur) / TR);
            
            t_start = max(1, t_start);
            t_end = min(n_t, t_end);
            
            if t_start <= n_t && t_end >= 1
                boxcar(t_start:t_end) = 1;
            end
        end
        convolved = conv(boxcar, hrf);
        X_task(:, c) = convolved(1:n_t);
    end
end
function X = adjust_matrix_rows(X, n_t)
    if size(X, 1) > n_t
        X = X(1:n_t, :);
    elseif size(X, 1) < n_t
        X = [X; zeros(n_t - size(X, 1), size(X, 2))];
    end
end
function ts_neural = deconvolve_hrf(ts_bold, hrf, n_t)
    HRF_F = fft(hrf, n_t);
    TS_F = fft(ts_bold(:));
    lambda = 0.01 * max(abs(HRF_F).^2);
    ts_neural = real(ifft(TS_F .* conj(HRF_F) ./ (abs(HRF_F).^2 + lambda)));
end
function PPI_regs = create_ppi_regressors(ts_neural, SPM_data, n_t, TR, n_conds, ...
    n_blocks, block_dur, rest_dur, hrf)
    
    PPI_regs = zeros(n_t, n_conds);
    
    for c = 1:n_conds
        if ~isempty(SPM_data) && isfield(SPM_data, 'Sess') && ...
                ~isempty(SPM_data.Sess) && length(SPM_data.Sess(1).U) >= c
            U = SPM_data.Sess(1).U(c);
            boxcar = make_boxcar(U.ons, U.dur, n_t, TR);
        else
            onsets = [];
            for b = 1:n_blocks
                offset = (c - 1) * n_blocks * (block_dur + rest_dur);
                t_on = offset + (b - 1) * (block_dur + rest_dur) + rest_dur;
                if t_on < n_t * TR
                    onsets(end + 1) = t_on;
                end
            end
            boxcar = make_boxcar(onsets, repmat(block_dur, 1, length(onsets)), n_t, TR);
        end
        
        ppi_raw = ts_neural .* boxcar;
        ppi_conv = conv(ppi_raw, hrf);
        PPI_regs(:, c) = ppi_conv(1:n_t);
    end
end
function boxcar = make_boxcar(onsets, durations, n_t, TR)
    boxcar = zeros(n_t, 1);
    for i = 1:length(onsets)
        t_start = max(1, round(onsets(i) / TR) + 1);
        t_end = min(n_t, round((onsets(i) + durations(i)) / TR));
        if t_start <= n_t && t_end >= 1
            boxcar(t_start:t_end) = 1;
        end
    end
end
function X = build_design_matrix(n_t, ts_seed, X_task, PPI_regs, motion_params)
    n_conds = size(X_task, 2);
    
    % Motion derivatives and squares
    motion_d1 = [zeros(1, 6); diff(motion_params)];
    motion_sq = motion_params.^2;
    motion_d1sq = motion_d1.^2;
    
    % Trend regressor
    linear_trend = ((1:n_t)' - mean(1:n_t)) / std(1:n_t);
    
    X = [ones(n_t, 1), ...      % Intercept
         linear_trend, ...       % Linear trend
         ts_seed, ...            % Seed time series
         X_task, ...             % Task regressors
         PPI_regs, ...           % PPI interaction terms
         motion_params, ...      % Motion (6)
         motion_d1, ...          % Motion derivatives (6)
         motion_sq, ...          % Motion squared (6)
         motion_d1sq];           % Motion derivatives squared (6)
end
function [t_vol, z_vol] = compute_gppi_maps(data_2D, X, vox_brain, n_t, n_conds, dims_ref)
    % PPI column indices: intercept(1) + trend(1) + seed(1) + task(n_conds) + PPI starts
    ppi_start = 3 + n_conds + 1;
    ppi_end = ppi_start + n_conds - 1;
    
    % Get brain data
    brain_data = data_2D(vox_brain, :);
    brain_data = brain_data - mean(brain_data, 2);
    
    % Demean design matrix (keep intercept)
    X_dm = X - mean(X);
    X_dm(:, 1) = 1;
    
    % Regularized OLS
    lambda = 1e-6 * trace(X_dm' * X_dm) / size(X_dm, 2);
    XtX_inv = inv(X_dm' * X_dm + lambda * eye(size(X_dm, 2)));
    Betas = XtX_inv * (X_dm' * brain_data');
    
    % gPPI connectivity
    if ppi_end <= size(Betas, 1)
        ppi_betas = Betas(ppi_start:ppi_end, :);
        connectivity = mean(ppi_betas, 1)';
    else
        connectivity = zeros(length(vox_brain), 1);
    end
    
    % Compute t-statistics
    Y_hat = X_dm * Betas;
    residuals = brain_data - Y_hat';
    df = max(n_t - size(X_dm, 2), 1);
    sigma2 = sum(residuals.^2, 2) / df;
    
    c = zeros(size(Betas, 1), 1);
    if ppi_end <= size(Betas, 1)
        c(ppi_start:ppi_end) = 1 / n_conds;
    end
    
    var_c = (c' * XtX_inv * c) * sigma2;
    t_vals = connectivity ./ (sqrt(var_c) + eps);
    
    % Fisher z-transform
    r_vals = t_vals ./ sqrt(t_vals.^2 + df);
    r_vals = max(min(r_vals, 0.9999), -0.9999);
    z_vals = atanh(r_vals);
    
    % Reconstruct volumes
    t_vol = zeros(dims_ref, 'single');
    z_vol = zeros(dims_ref, 'single');
    t_vol(vox_brain) = single(t_vals);
    z_vol(vox_brain) = single(z_vals);
end
function run_within_group_spm(sl_dir, zfiles, vox_thresh, cluster_k, seed_name, gname)
    clear matlabbatch;
    
    matlabbatch{1}.spm.stats.factorial_design.dir = {sl_dir};
    matlabbatch{1}.spm.stats.factorial_design.des.t1.scans = zfiles';
    matlabbatch{1}.spm.stats.factorial_design.cov = struct('c', {}, 'cname', {}, 'iCFI', {}, 'iCC', {});
    matlabbatch{1}.spm.stats.factorial_design.multi_cov = struct('files', {}, 'iCFI', {}, 'iCC', {});
    matlabbatch{1}.spm.stats.factorial_design.masking.tm.tm_none = 1;
    matlabbatch{1}.spm.stats.factorial_design.masking.im = 1;
    matlabbatch{1}.spm.stats.factorial_design.masking.em = {''};
    matlabbatch{1}.spm.stats.factorial_design.globalc.g_omit = 1;
    matlabbatch{1}.spm.stats.factorial_design.globalm.gmsca.gmsca_no = 1;
    matlabbatch{1}.spm.stats.factorial_design.globalm.glonorm = 1;
    
    matlabbatch{2}.spm.stats.fmri_est.spmmat = {fullfile(sl_dir, 'SPM.mat')};
    matlabbatch{2}.spm.stats.fmri_est.write_residuals = 0;
    matlabbatch{2}.spm.stats.fmri_est.method.Classical = 1;
    
    matlabbatch{3}.spm.stats.con.spmmat = {fullfile(sl_dir, 'SPM.mat')};
    matlabbatch{3}.spm.stats.con.consess{1}.tcon.name = sprintf('%s: %s > 0', gname, seed_name);
    matlabbatch{3}.spm.stats.con.consess{1}.tcon.weights = 1;
    matlabbatch{3}.spm.stats.con.consess{1}.tcon.sessrep = 'none';
    matlabbatch{3}.spm.stats.con.consess{2}.tcon.name = sprintf('%s: %s < 0', gname, seed_name);
    matlabbatch{3}.spm.stats.con.consess{2}.tcon.weights = -1;
    matlabbatch{3}.spm.stats.con.consess{2}.tcon.sessrep = 'none';
    matlabbatch{3}.spm.stats.con.delete = 0;
    
    matlabbatch{4}.spm.stats.results.spmmat = {fullfile(sl_dir, 'SPM.mat')};
    matlabbatch{4}.spm.stats.results.conspec(1).titlestr = '';
    matlabbatch{4}.spm.stats.results.conspec(1).contrasts = 1;
    matlabbatch{4}.spm.stats.results.conspec(1).threshdesc = 'none';
    matlabbatch{4}.spm.stats.results.conspec(1).thresh = vox_thresh;
    matlabbatch{4}.spm.stats.results.conspec(1).extent = cluster_k;
    matlabbatch{4}.spm.stats.results.conspec(1).conjunction = 1;
    matlabbatch{4}.spm.stats.results.conspec(1).mask.none = 1;
    matlabbatch{4}.spm.stats.results.units = 1;
    matlabbatch{4}.spm.stats.results.export{1}.ps = true;
    
    try
        spm_jobman('run', matlabbatch);
    catch ME
        warning('SPM job failed: %s', ME.message);
    end
end
function run_between_group_spm(sl_dir, zfiles_hcg, zfiles_gpg, vox_thresh, cluster_k)
    clear matlabbatch;
    
    matlabbatch{1}.spm.stats.factorial_design.dir = {sl_dir};
    matlabbatch{1}.spm.stats.factorial_design.des.t2.scans1 = zfiles_hcg';
    matlabbatch{1}.spm.stats.factorial_design.des.t2.scans2 = zfiles_gpg';
    matlabbatch{1}.spm.stats.factorial_design.des.t2.dept = 0;
    matlabbatch{1}.spm.stats.factorial_design.des.t2.variance = 1;
    matlabbatch{1}.spm.stats.factorial_design.des.t2.gmsca = 0;
    matlabbatch{1}.spm.stats.factorial_design.des.t2.ancova = 0;
    matlabbatch{1}.spm.stats.factorial_design.cov = struct('c', {}, 'cname', {}, 'iCFI', {}, 'iCC', {});
    matlabbatch{1}.spm.stats.factorial_design.multi_cov = struct('files', {}, 'iCFI', {}, 'iCC', {});
    matlabbatch{1}.spm.stats.factorial_design.masking.tm.tm_none = 1;
    matlabbatch{1}.spm.stats.factorial_design.masking.im = 1;
    matlabbatch{1}.spm.stats.factorial_design.masking.em = {''};
    matlabbatch{1}.spm.stats.factorial_design.globalc.g_omit = 1;
    matlabbatch{1}.spm.stats.factorial_design.globalm.gmsca.gmsca_no = 1;
    matlabbatch{1}.spm.stats.factorial_design.globalm.glonorm = 1;
    
    matlabbatch{2}.spm.stats.fmri_est.spmmat = {fullfile(sl_dir, 'SPM.mat')};
    matlabbatch{2}.spm.stats.fmri_est.write_residuals = 0;
    matlabbatch{2}.spm.stats.fmri_est.method.Classical = 1;
    
    matlabbatch{3}.spm.stats.con.spmmat = {fullfile(sl_dir, 'SPM.mat')};
    matlabbatch{3}.spm.stats.con.consess{1}.tcon.name = 'HCG > GPG';
    matlabbatch{3}.spm.stats.con.consess{1}.tcon.weights = [1 -1];
    matlabbatch{3}.spm.stats.con.consess{1}.tcon.sessrep = 'none';
    matlabbatch{3}.spm.stats.con.consess{2}.tcon.name = 'GPG > HCG';
    matlabbatch{3}.spm.stats.con.consess{2}.tcon.weights = [-1 1];
    matlabbatch{3}.spm.stats.con.consess{2}.tcon.sessrep = 'none';
    matlabbatch{3}.spm.stats.con.delete = 0;
    
    matlabbatch{4}.spm.stats.results.spmmat = {fullfile(sl_dir, 'SPM.mat')};
    matlabbatch{4}.spm.stats.results.conspec(1).titlestr = '';
    matlabbatch{4}.spm.stats.results.conspec(1).contrasts = Inf;
    matlabbatch{4}.spm.stats.results.conspec(1).threshdesc = 'none';
    matlabbatch{4}.spm.stats.results.conspec(1).thresh = vox_thresh;
    matlabbatch{4}.spm.stats.results.conspec(1).extent = cluster_k;
    matlabbatch{4}.spm.stats.results.conspec(1).conjunction = 1;
    matlabbatch{4}.spm.stats.results.conspec(1).mask.none = 1;
    matlabbatch{4}.spm.stats.results.units = 1;
    matlabbatch{4}.spm.stats.results.export{1}.ps = true;
    
    try
        spm_jobman('run', matlabbatch);
    catch ME
        warning('SPM job failed: %s', ME.message);
    end
end
function thresh_map = load_threshold_map(sl_dir, dims_ref, zfiles, t_crit)
    tmap_file = fullfile(sl_dir, 'spmT_0001.nii');
    
    if exist(tmap_file, 'file')
        V = spm_vol(tmap_file);
        t_map = spm_read_vols(V);
        thresh_map = t_map > t_crit;
    else
        mean_z = zeros(dims_ref, 'single');
        n_loaded = 0;
        
        for i = 1:length(zfiles)
            if exist(zfiles{i}, 'file')
                V = spm_vol(zfiles{i});
                mean_z = mean_z + single(spm_read_vols(V));
                n_loaded = n_loaded + 1;
            end
        end
        
        if n_loaded > 0
            mean_z = mean_z / n_loaded;
        end
        
        thresh_map = abs(mean_z) > 1.645;
    end
end
function results = compute_atlas_counts(suprathresh_vec, atlas_masks, atlas_sizes, ...
    atlas_regions, total_voxels)
    
    n_atlas = size(atlas_masks, 2);
    results = struct('name', {}, 'full_name', {}, 'n_voxels', {}, ...
        'pct_total', {}, 'pct_atlas', {});
    
    for i = 1:n_atlas
        n_overlap = sum(suprathresh_vec & atlas_masks(:, i));
        
        if n_overlap > 0
            results(end + 1).name = atlas_regions{i, 1};
            results(end).full_name = atlas_regions{i, 2};
            results(end).n_voxels = n_overlap;
            results(end).pct_total = round(100 * n_overlap / (total_voxels + eps));
            results(end).pct_atlas = round(100 * n_overlap / (atlas_sizes(i) + eps));
        end
    end
    
    % Sort by voxel count (descending)
    if ~isempty(results)
        [~, idx] = sort([results.n_voxels], 'descend');
        results = results(idx);
    end
end
function display_results(results)
    for i = 1:length(results)
        fprintf('%d voxels (%d%%) covering %d%% of atlas.%s (%s)\n', ...
            results(i).n_voxels, ...
            results(i).pct_total, ...
            results(i).pct_atlas, ...
            results(i).name, ...
            results(i).full_name);
    end
end
function save_results_table(results, filepath)
    save(filepath, 'results');
end
function create_visualizations(results_dir, group_info, dims_ref, zmap_files_HCG, zmap_files_GPG)
    % Figure 1: Mean z-maps comparison
    fig1 = figure('Name', 'gPPI Maps', 'Color', 'white', 'Position', [50 50 1400 500]);
    
    for g = 1:2
        if g == 1
            zfiles = zmap_files_HCG;
            gname = 'HCG';
        else
            zfiles = zmap_files_GPG;
            gname = 'GPG';
        end
        
        mean_z = zeros(dims_ref, 'single');
        n_loaded = 0;
        
        for i = 1:length(zfiles)
            if exist(zfiles{i}, 'file')
                V = spm_vol(zfiles{i});
                mean_z = mean_z + single(spm_read_vols(V));
                n_loaded = n_loaded + 1;
            end
        end
        
        if n_loaded > 0
            mean_z = mean_z / n_loaded;
        end
        
        if g == 1
            mean_hcg = mean_z;
        else
            mean_gpg = mean_z;
        end
        
        subplot(1, 3, g);
        mid_slice = squeeze(mean_z(:, :, round(dims_ref(3) / 2)))';
        imagesc(mid_slice, [-0.5 0.5]);
        colormap(jet);
        colorbar;
        axis image off;
        title(sprintf('%s: Mean FC', gname), 'FontWeight', 'bold');
    end
    
    % Difference map
    subplot(1, 3, 3);
    if exist('mean_hcg', 'var') && exist('mean_gpg', 'var')
        diff_map = mean_gpg - mean_hcg;
        mid_slice = squeeze(diff_map(:, :, round(dims_ref(3) / 2)))';
        imagesc(mid_slice, [-0.3 0.3]);
        colorbar;
        axis image off;
        title('GPG - HCG', 'FontWeight', 'bold');
    end
    
    sgtitle('Seed-to-Voxel gPPI: MedFC Seed', 'FontWeight', 'bold');
    saveas(fig1, fullfile(results_dir, 'figures', 'gPPI_comparison.png'));
    
    close(fig1);
    fprintf('  Figures saved.\n');
end
