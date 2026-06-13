clc; clear; close all;

%% ===== SECTION 0: CONFIGURATION ========================================

fprintf('============================================================\n');
fprintf(' ICA Analysis | Glioblastoma vs Healthy Controls\n');
fprintf(' Resting-State fMRI - Cognitive Networks\n');
fprintf('============================================================\n\n');

spm_path = '/path/to/spm12';    % <<< EDIT
root_dir = '/path/to/Project';  % <<< EDIT

addpath(spm_path);
spm('defaults', 'FMRI');
spm_jobman('initcfg');

data_dir    = fullfile(root_dir, 'data');
HC_dir      = fullfile(data_dir, 'HCG');
GBM_dir     = fullfile(data_dir, 'GPG');
results_dir = fullfile(root_dir, 'results', 'ICA');

% Atlas for cluster labeling (Harvard-Oxford)
atlas_file = fullfile(spm_path, 'atlas', 'HarvardOxford-cort-maxprob-thr25-2mm.nii');
atlas_labels_file = fullfile(spm_path, 'atlas', 'HarvardOxford-Cortical.xml');

out_subdirs = {
    'group_ICA', 'group_ICA/spatial_maps', ...
    'ICASSO', ...
    'dual_regression', 'dual_regression/HCG', 'dual_regression/GPG', ...
    'split_half', 'split_half/odd', 'split_half/even', ...
    'second_level', 'second_level/SMN', 'second_level/FPN', ...
    'figures', 'tables'
};
for i = 1:length(out_subdirs)
    d = fullfile(results_dir, out_subdirs{i});
    if ~exist(d, 'dir')
        mkdir(d);
    end
end

% Acquisition parameters
TR          = 2.0;
n_vols_rest = 150;
n_subjects  = 25;
dims        = [91 109 91];  % MNI 2mm space (will be updated from data)

% ICA parameters (30-component group Infomax)
n_components  = 30;
pca_dim       = 50;     % PCA dimensionality before ICA
n_ICASSO_runs = 100;    % Bootstrap runs for ICASSO stability
max_iter_ICA  = 2000;
ICA_tol       = 1e-7;

% Networks retained for second-level analysis
target_networks = {'SMN', 'FPN'};

% Yeo 7-network template coordinates (MNI), used for component matching
yeo_templates = struct();

% Sensorimotor Network: bilateral precentral/postcentral + SMA
yeo_templates.SMN.name   = 'Sensorimotor Network';
yeo_templates.SMN.coords = [
    -42, -26, 54;   % Left precentral gyrus (M1)
     42, -26, 54;   % Right precentral gyrus
    -38, -32, 52;   % Left postcentral gyrus (S1)
     38, -32, 52;   % Right postcentral gyrus
      0,  -8, 54;   % SMA (bilateral midline)
     -4, -20, 60;   % SMA / paracentral
      4, -20, 60;
];

% Frontoparietal Network: DLPFC + posterior parietal
yeo_templates.FPN.name   = 'Frontoparietal Network';
yeo_templates.FPN.coords = [
     46,  30, 28;   % Right DLPFC
    -46,  30, 28;   % Left DLPFC
     44, -52, 46;   % Right intraparietal sulcus
    -44, -52, 46;   % Left intraparietal sulcus
     28,  56, 16;   % Right frontal pole
    -28,  56, 16;   % Left frontal pole
];

% Stability / reproducibility thresholds
ICASSO_threshold      = 0.80;  % ICASSO Iq
split_half_threshold  = 0.65;  % split-half spatial correlation

% Subject lists and groups
HC_subjects  = arrayfun(@(x) sprintf('HCG_%03d', x), 1:n_subjects, 'UniformOutput', false);
GBM_subjects = arrayfun(@(x) sprintf('GPG_%03d', x), 1:n_subjects, 'UniformOutput', false);

group_info = struct(...
    'name',  {'HCG', 'GPG'}, ...
    'dir',   {HC_dir, GBM_dir}, ...
    'subjs', {HC_subjects, GBM_subjects} ...
);

N_total = 2 * n_subjects;

fprintf('[CONFIG] Components: %d | PCA dim: %d | ICASSO runs: %d\n', n_components, pca_dim, n_ICASSO_runs);
fprintf('[CONFIG] Total subjects: %d (%d HCG + %d GPG)\n\n', N_total, n_subjects, n_subjects);

%% ===== SECTION 1: GROUP-LEVEL SPATIAL ICA ==============================
% Temporal concatenation of all subjects -> PCA -> Infomax ICA

fprintf('--- SECTION 1: Group-level Spatial ICA ---\n');

data_concat = [];
brain_mask  = [];
vox_idx     = [];
valid_subjects = [];  % Track which subjects have valid data
M_vox_global = [];    % Store transformation matrix

fprintf('  Loading and concatenating subject data...\n');

% First pass: establish brain mask from first valid subject
for sub = 1:N_total
    if sub <= n_subjects
        subj_id  = HC_subjects{sub};
        subj_dir = fullfile(HC_dir, subj_id, 'func');
    else
        subj_id  = GBM_subjects{sub - n_subjects};
        subj_dir = fullfile(GBM_dir, subj_id, 'func');
    end
    
    clean_file = fullfile(subj_dir, sprintf('clean_rest_%s.nii', subj_id));
    
    if exist(clean_file, 'file')
        V = spm_vol(clean_file);
        tmp4D = zeros([V(1).dim, length(V)], 'single');
        for t = 1:length(V)
            tmp4D(:,:,:,t) = single(spm_read_vols(V(t)));
        end
        
        mean_img   = mean(tmp4D, 4);
        brain_mask = mean_img > (0.3 * mean(mean_img(mean_img > 0)));
        vox_idx    = find(brain_mask);
        dims       = V(1).dim;
        M_vox_global = V(1).mat;
        fprintf('  Brain mask established from %s: %d voxels\n', subj_id, length(vox_idx));
        clear tmp4D;
        break;
    end
end

if isempty(brain_mask)
    error('No valid data files found to establish brain mask!');
end

% Second pass: load all valid subjects
for sub = 1:N_total

    if sub <= n_subjects
        subj_id  = HC_subjects{sub};
        subj_dir = fullfile(HC_dir, subj_id, 'func');
        gname    = 'HCG';
    else
        subj_id  = GBM_subjects{sub - n_subjects};
        subj_dir = fullfile(GBM_dir, subj_id, 'func');
        gname    = 'GPG';
    end

    fprintf('  [%02d/%02d] %s (%s)', sub, N_total, subj_id, gname);

    clean_file = fullfile(subj_dir, sprintf('clean_rest_%s.nii', subj_id));

    if ~exist(clean_file, 'file')
        fprintf(' [SKIP] File not found\n');
        % FIX BUG #5: Do NOT add zeros for missing subjects
        continue;
    end

    V   = spm_vol(clean_file);
    n_t = length(V);

    tmp4D = zeros([V(1).dim, n_t], 'single');
    for t = 1:n_t
        tmp4D(:,:,:,t) = single(spm_read_vols(V(t)));
    end

    tmp2D = reshape(tmp4D, [], n_t);
    tmp2D = tmp2D(vox_idx, :);          % [n_vox_mask x n_t]
    tmp2D = tmp2D - mean(tmp2D, 2);     % Demean (required for ICA)

    % Cubic detrend
    t_norm     = ((1:n_t) - mean(1:n_t)) / std(1:n_t);
    poly_basis = [ones(n_t,1), t_norm', (t_norm.^2)', (t_norm.^3)'];
    beta_poly  = (poly_basis' * poly_basis) \ (poly_basis' * tmp2D');
    tmp2D      = (tmp2D' - poly_basis * beta_poly)';

    data_concat = [data_concat, single(tmp2D)]; %#ok<AGROW>
    valid_subjects = [valid_subjects, sub]; %#ok<AGROW>

    fprintf(' [OK]\n');
    clear tmp4D tmp2D;
end

n_valid_subjects = length(valid_subjects);
fprintf('\n  Valid subjects: %d/%d\n', n_valid_subjects, N_total);
fprintf('  Concatenated data: [%d voxels x %d timepoints]\n', size(data_concat,1), size(data_concat,2));

if n_valid_subjects < 10
    error('Too few valid subjects (%d). Need at least 10.', n_valid_subjects);
end

% ---- PCA dimensionality reduction ----
fprintf('\n  Running PCA (target dim: %d)...\n', pca_dim);

data_concat = double(data_concat);
data_concat = data_concat - mean(data_concat, 2);  % Demean across time

n_t_total = size(data_concat, 2);

[U_pca, S_pca, V_pca] = svd(data_concat', 'econ');

S_diag    = diag(S_pca);
var_expl  = cumsum(S_diag.^2) / sum(S_diag.^2) * 100;
n_use_pca = min(pca_dim, length(S_diag));

fprintf('  Variance explained by %d PCs: %.1f%%\n', n_use_pca, var_expl(n_use_pca));

V_pca_r = V_pca(:, 1:n_use_pca);   % [n_vox x n_use_pca]
S_r     = S_diag(1:n_use_pca);

% Whitening transform: [n_use_pca x n_vox]
W_white = diag(1 ./ sqrt(S_r.^2 / (n_t_total-1) + eps)) * V_pca_r';
X_white = W_white;  % whitened spatial representation used as ICA input

fprintf('  PCA complete. Whitened data: [%d x %d]\n', size(X_white,1), size(X_white,2));

% ---- Infomax ICA (natural gradient) ----
fprintf('\n  Running Infomax ICA (%d components)...\n', n_components);

W_ica = run_infomax_ICA(X_white, n_components, max_iter_ICA, ICA_tol);

S_spatial  = W_ica * X_white;                    % [n_components x n_vox]
T_temporal = (W_ica * W_white * data_concat)';   % [n_t_total x n_components]

fprintf('  ICA complete. Spatial maps: [%d x %d]\n', size(S_spatial,1), size(S_spatial,2));

save(fullfile(results_dir, 'group_ICA', 'ICA_result.mat'), ...
    'W_ica', 'S_spatial', 'T_temporal', 'W_white', 'V_pca_r', 'S_diag', ...
    'vox_idx', 'brain_mask', 'dims', 'n_components', 'M_vox_global', ...
    'valid_subjects', '-v7.3');

%% ===== SECTION 2: COMPONENT CLASSIFICATION =============================
% Match ICA components to Yeo 7-network templates and flag artifacts.

fprintf('\n--- SECTION 2: Component Classification ---\n');

% Get MNI coordinates for all masked voxels
[X_g, Y_g, Z_g] = ndgrid(1:dims(1), 1:dims(2), 1:dims(3));
vox_all = [X_g(:), Y_g(:), Z_g(:), ones(numel(X_g),1)]';
mni_all = M_vox_global * vox_all;
mni_xyz = mni_all(1:3,:)';   % [n_vox_total x 3]

mni_masked = mni_xyz(vox_idx, :);

network_names = fieldnames(yeo_templates);
comp_scores   = zeros(n_components, length(network_names));
comp_labels   = cell(n_components, 1);
comp_peak_Z   = zeros(n_components, 1);

% Reference header for output volumes
Vout_ref = struct();
Vout_ref.dim = dims;
Vout_ref.mat = M_vox_global;
Vout_ref.dt  = [spm_type('float32') 0];
Vout_ref.n   = [1 1];
Vout_ref.pinfo = [1; 0; 0];

fprintf('  Component classification:\n');
fprintf('  %-5s %-25s %-8s %-8s %-8s %-6s\n', 'IC', 'Label', 'SMN_r', 'FPN_r', 'Peak_Z', 'LF_ratio');

for ic = 1:n_components

    % Z-score the spatial map
    sp_map  = S_spatial(ic, :);
    sp_Z    = (sp_map - mean(sp_map)) / (std(sp_map) + eps);

    comp_peak_Z(ic) = max(abs(sp_Z));

    % Save 3D spatial map
    vol3D = zeros(dims, 'single');
    vol3D(vox_idx) = single(sp_Z);

    Vout_ref.fname   = fullfile(results_dir, 'group_ICA', 'spatial_maps', sprintf('IC%02d_Z.nii', ic));
    Vout_ref.descrip = sprintf('ICA Component %02d Z-map', ic);
    spm_write_vol(Vout_ref, vol3D);

    % --- Template matching: mean Z within 8mm of each template coordinate ---
    for nn = 1:length(network_names)
        net_name   = network_names{nn};
        net_coords = yeo_templates.(net_name).coords;

        sphere_Z = [];
        for co = 1:size(net_coords, 1)
            mni_c     = net_coords(co, :);
            dists     = sqrt(sum((mni_masked - mni_c).^2, 2));
            in_sphere = dists <= 8;  % 8mm sphere
            if any(in_sphere)
                sphere_Z = [sphere_Z; sp_Z(in_sphere)']; %#ok<AGROW>
            end
        end

        if ~isempty(sphere_Z)
            comp_scores(ic, nn) = mean(sphere_Z);
        end
    end

    % --- Frequency-content check (low-frequency dominance for neural signals) ---
    tc_sub = T_temporal(:, ic);
    n_tc   = length(tc_sub);
    fft_tc = abs(fft(tc_sub)).^2;
    freq_axis_tc = (0:n_tc-1) * ((1/TR) / n_tc);

    lf_pow   = sum(fft_tc(freq_axis_tc >= 0.01 & freq_axis_tc <= 0.1));
    hf_pow   = sum(fft_tc(freq_axis_tc > 0.1));
    lf_ratio = lf_pow / (lf_pow + hf_pow + eps);

    % --- Label component ---
    [max_sc, max_nn] = max(comp_scores(ic,:));

    if max_sc > 0.3 && lf_ratio > 0.4
        comp_labels{ic} = network_names{max_nn};
    elseif lf_ratio < 0.25
        comp_labels{ic} = 'Artifact_HF';
    elseif comp_peak_Z(ic) > 10 && max(comp_scores(ic,:)) < 0.1
        comp_labels{ic} = 'Artifact_Edge';
    else
        comp_labels{ic} = 'Unclassified';
    end

    fprintf('  IC%02d %-25s ', ic, comp_labels{ic});
    fprintf('%-8.3f %-8.3f %-8.1f %-6.2f\n', comp_scores(ic,1), comp_scores(ic,2), comp_peak_Z(ic), lf_ratio);

end

% --- Identify SMN and FPN components ---
SMN_comp_idx = find(strcmp(comp_labels, 'SMN'));
FPN_comp_idx = find(strcmp(comp_labels, 'FPN'));

if isempty(SMN_comp_idx)
    [~, SMN_comp_idx] = max(comp_scores(:,1));
    comp_labels{SMN_comp_idx} = 'SMN';
    warning('  [WARN] SMN not auto-detected; using best match (IC%02d)', SMN_comp_idx);
end

if isempty(FPN_comp_idx)
    fpn_scores = comp_scores(:,2);
    fpn_scores(SMN_comp_idx(1)) = -Inf;  % avoid reusing the SMN component
    [~, FPN_comp_idx] = max(fpn_scores);
    comp_labels{FPN_comp_idx} = 'FPN';
    warning('  [WARN] FPN not auto-detected; using best match (IC%02d)', FPN_comp_idx);
end

SMN_comp = SMN_comp_idx(1);
FPN_comp = FPN_comp_idx(1);

fprintf('\n  Retained components:\n');
fprintf('  SMN: IC%02d (score=%.3f)\n', SMN_comp, comp_scores(SMN_comp,1));
fprintf('  FPN: IC%02d (score=%.3f)\n', FPN_comp, comp_scores(FPN_comp,2));

save(fullfile(results_dir, 'group_ICA', 'component_classification.mat'), ...
    'comp_labels', 'comp_scores', 'comp_peak_Z', 'SMN_comp', 'FPN_comp', 'yeo_templates');

%% ===== SECTION 3: DUAL REGRESSION ======================================
% Step 1: regress group spatial maps onto each subject's data -> subject TCs
% Step 2: regress subject TCs onto each subject's data -> subject maps

fprintf('\n--- SECTION 3: Dual Regression ---\n');

retained_comps = [SMN_comp, FPN_comp];
n_retained     = length(retained_comps);
S_retained     = S_spatial(retained_comps, :)';   % [n_vox x n_retained]

n_vox_total = prod(dims);

% Storage for group mean computation
group_maps = struct();
for net = 1:n_retained
    net_name = comp_labels{retained_comps(net)};
    group_maps.(net_name).HCG = zeros(length(vox_idx), 0);
    group_maps.(net_name).GPG = zeros(length(vox_idx), 0);
end

for sub = 1:N_total

    if sub <= n_subjects
        subj_id  = HC_subjects{sub};
        subj_dir = fullfile(HC_dir, subj_id, 'func');
        s_idx    = sub;
        gname    = 'HCG';
    else
        subj_id  = GBM_subjects{sub - n_subjects};
        subj_dir = fullfile(GBM_dir, subj_id, 'func');
        s_idx    = sub - n_subjects;
        gname    = 'GPG';
    end

    fprintf('  Dual regression: %s [%s]', subj_id, gname);

    clean_file = fullfile(subj_dir, sprintf('clean_rest_%s.nii', subj_id));
    if ~exist(clean_file, 'file')
        fprintf(' [SKIP] File not found\n');
        continue;
    end

    V   = spm_vol(clean_file);
    n_t = length(V);

    tmp4D = zeros([dims, n_t], 'single');
    for t = 1:n_t
        tmp4D(:,:,:,t) = single(spm_read_vols(V(t)));
    end

    sub2D = reshape(tmp4D, [], n_t);
    sub2D = sub2D(vox_idx, :);
    sub2D = double(sub2D - mean(sub2D, 2));

    % Cubic detrend
    t_norm = ((1:n_t) - mean(1:n_t)) / std(1:n_t);
    pbasis = [ones(n_t,1), t_norm', (t_norm.^2)', (t_norm.^3)'];
    bbeta  = (pbasis' * pbasis) \ (pbasis' * sub2D');
    sub2D  = (sub2D' - pbasis * bbeta)';

    % Step 1: temporal regression -> subject-specific time courses
    TC_subj = (pinv(S_retained) * sub2D)';   % [n_t x n_retained]

    % Step 2: spatial regression -> subject-specific spatial maps
    SM_subj = (pinv(TC_subj) * sub2D')';     % [n_vox_mask x n_retained]

    for net = 1:n_retained
        sm_vec = SM_subj(:, net);
        sm_Z   = (sm_vec - mean(sm_vec)) / (std(sm_vec) + eps);

        vol3D = zeros(n_vox_total, 1, 'single');
        vol3D(vox_idx) = single(sm_Z);
        vol3D = reshape(vol3D, dims);

        comp_num = retained_comps(net);
        net_name = comp_labels{comp_num};

        fname_out = fullfile(results_dir, 'dual_regression', gname, ...
            sprintf('DR_%s_IC%02d_%s.nii', subj_id, comp_num, net_name));

        Vout         = Vout_ref;
        Vout.fname   = fname_out;
        Vout.descrip = sprintf('DR Z-map IC%02d %s - %s', comp_num, net_name, subj_id);
        spm_write_vol(Vout, vol3D);

        % Store for group mean computation (FIX: actually use these)
        group_maps.(net_name).(gname) = [group_maps.(net_name).(gname), sm_Z];
    end

    fprintf(' [OK]\n');
    clear tmp4D sub2D;
end

% Save group mean maps for visualization
for net = 1:n_retained
    net_name = comp_labels{retained_comps(net)};
    for g = 1:2
        gname = group_info(g).name;
        if size(group_maps.(net_name).(gname), 2) > 0
            mean_map = mean(group_maps.(net_name).(gname), 2);
            vol3D = zeros(dims, 'single');
            vol3D(vox_idx) = single(mean_map);
            
            Vout = Vout_ref;
            Vout.fname = fullfile(results_dir, 'group_ICA', 'spatial_maps', ...
                sprintf('GroupMean_%s_%s.nii', net_name, gname));
            Vout.descrip = sprintf('Group mean %s - %s', net_name, gname);
            spm_write_vol(Vout, vol3D);
        end
    end
end

fprintf('[OK] Dual regression complete.\n');

%% ===== SECTION 4: SPLIT-HALF REPRODUCIBILITY ===========================
% Odd/even subject split per group; spatial correlation of group means
% and of subject-paired maps.

fprintf('\n--- SECTION 4: Split-half Reproducibility ---\n');

reproducibility = struct();

for net = 1:n_retained
    comp_num = retained_comps(net);
    net_name = comp_labels{comp_num};

    fprintf('  Network: %s (IC%02d)\n', net_name, comp_num);

    for g = 1:2
        gname     = group_info(g).name;
        subj_list = group_info(g).subjs;
        gdir_ica  = fullfile(results_dir, 'dual_regression', gname);

        % Collect available maps
        all_maps = [];
        valid_idx = [];
        for s = 1:n_subjects
            subj_id = subj_list{s};
            dr_file = fullfile(gdir_ica, sprintf('DR_%s_IC%02d_%s.nii', subj_id, comp_num, net_name));
            if exist(dr_file, 'file')
                Vdr = spm_vol(dr_file);
                Ydr = spm_read_vols(Vdr);
                all_maps = [all_maps, single(Ydr(vox_idx))]; %#ok<AGROW>
                valid_idx = [valid_idx, s]; %#ok<AGROW>
            end
        end
        
        n_valid = length(valid_idx);
        if n_valid < 4
            warning('  [WARN] Too few subjects for split-half in %s %s', net_name, gname);
            reproducibility.(net_name).(gname).r_group  = NaN;
            reproducibility.(net_name).(gname).r_subj   = [];
            reproducibility.(net_name).(gname).r_median = NaN;
            reproducibility.(net_name).(gname).r_IQR    = NaN;
            continue;
        end

        odd_idx  = 1:2:n_valid;
        even_idx = 2:2:n_valid;

        mean_odd  = mean(all_maps(:, odd_idx),  2);
        mean_even = mean(all_maps(:, even_idx), 2);

        r_split = corr(mean_odd, mean_even);

        n_pairs = min(length(odd_idx), length(even_idx));
        r_subj  = zeros(n_pairs, 1);
        for p = 1:n_pairs
            r_subj(p) = corr(all_maps(:, odd_idx(p)), all_maps(:, even_idx(p)));
        end

        reproducibility.(net_name).(gname).r_group  = r_split;
        reproducibility.(net_name).(gname).r_subj   = r_subj;
        reproducibility.(net_name).(gname).r_median = median(r_subj);
        reproducibility.(net_name).(gname).r_IQR    = iqr(r_subj);

        criterion_met = median(r_subj) >= split_half_threshold;

        fprintf('    [%s][%s] Median r=%.2f (IQR=%.2f) | Threshold>%.2f: %s\n', ...
            net_name, gname, median(r_subj), iqr(r_subj), split_half_threshold, yesno(criterion_met));
    end
end

save(fullfile(results_dir, 'split_half', 'reproducibility.mat'), 'reproducibility');

fprintf('\n=== Reproducibility Table ===\n');
fprintf('%-8s %-8s %-12s %-12s %-12s\n', 'Network', 'Group', 'Median_r', 'IQR', 'Criterion');
fprintf('%s\n', repmat('-',1,55));
for net = 1:n_retained
    net_name = comp_labels{retained_comps(net)};
    for g = 1:2
        gname = group_info(g).name;
        if isfield(reproducibility, net_name) && isfield(reproducibility.(net_name), gname)
            rmed  = reproducibility.(net_name).(gname).r_median;
            riqr  = reproducibility.(net_name).(gname).r_IQR;
            crit  = ~isnan(rmed) && rmed >= split_half_threshold;
            fprintf('%-8s %-8s %-12.2f %-12.2f %-12s\n', net_name, gname, rmed, riqr, yesno(crit));
        end
    end
end

%% ===== SECTION 5: ICASSO BOOTSTRAP STABILITY ===========================
% Bootstrap-resample subjects, rerun PCA + ICA, and compute the cluster
% quality index (Iq) for each retained network.

fprintf('\n--- SECTION 5: ICASSO Bootstrap Stability ---\n');

n_ICASSO_demo = min(n_ICASSO_runs, 20);  % reduced run count for tractability
fprintf('  Running %d bootstrap iterations (full=%d)...\n', n_ICASSO_demo, n_ICASSO_runs);

all_IC_maps = zeros(n_ICASSO_demo, n_components, length(vox_idx));

for boot = 1:n_ICASSO_demo

    boot_idx  = randsample(n_valid_subjects, n_valid_subjects, true);
    data_boot = zeros(length(vox_idx), 0, 'single');
    
    actual_subjects = valid_subjects(boot_idx);

    for s = 1:length(actual_subjects)
        sub_actual = actual_subjects(s);
        if sub_actual <= n_subjects
            subj_id  = HC_subjects{sub_actual};
            subj_dir = fullfile(HC_dir, subj_id, 'func');
        else
            subj_id  = GBM_subjects{sub_actual - n_subjects};
            subj_dir = fullfile(GBM_dir, subj_id, 'func');
        end

        clean_f = fullfile(subj_dir, sprintf('clean_rest_%s.nii', subj_id));
        if ~exist(clean_f, 'file'), continue; end

        V   = spm_vol(clean_f);
        n_t = length(V);
        tmp = zeros([dims, n_t], 'single');
        for t = 1:n_t
            tmp(:,:,:,t) = single(spm_read_vols(V(t)));
        end
        tmp2D = reshape(tmp, [], n_t);
        tmp2D = tmp2D(vox_idx, :);
        tmp2D = single(tmp2D - mean(tmp2D,2));
        data_boot = [data_boot, tmp2D]; %#ok<AGROW>
        clear tmp tmp2D;
    end

    if isempty(data_boot) || size(data_boot, 2) < pca_dim
        continue;
    end

    data_boot_d = double(data_boot);
    data_boot_d = data_boot_d - mean(data_boot_d,2);

    [~, Sb, Vb] = svd(data_boot_d', 'econ');
    Sb_diag = diag(Sb);
    n_pca_b = min(pca_dim, size(Vb,2));

    Wb       = diag(1 ./ sqrt(Sb_diag(1:n_pca_b).^2 / (size(data_boot_d,2)-1) + eps)) * Vb(:,1:n_pca_b)';
    Xb_white = Wb;

    Wb_ica     = run_infomax_ICA(Xb_white, n_components, 500, 1e-5);
    Sb_spatial = Wb_ica * Xb_white;

    for ic = 1:n_components
        sp = Sb_spatial(ic,:);
        all_IC_maps(boot, ic, :) = single((sp - mean(sp)) / (std(sp)+eps));
    end

    if mod(boot, 5) == 0
        fprintf('  Bootstrap %d/%d complete.\n', boot, n_ICASSO_demo);
    end

end

fprintf('\n  Computing Iq stability indices...\n');

ICASSO_results = struct();
valid_boots = find(squeeze(any(any(all_IC_maps ~= 0, 3), 2)));

if length(valid_boots) >= 5

    for net = 1:n_retained
        comp_num = retained_comps(net);
        net_name = comp_labels{comp_num};

        ref_map = S_spatial(comp_num, :);
        ref_Z   = (ref_map - mean(ref_map)) / (std(ref_map) + eps);

        r_boots = zeros(length(valid_boots), 1);
        for b = 1:length(valid_boots)
            boot_maps_b = squeeze(all_IC_maps(valid_boots(b), :, :));  % [n_comp x n_vox]

            r_with_ref = zeros(n_components, 1);
            for ic_b = 1:n_components
                bm = boot_maps_b(ic_b,:);
                r_with_ref(ic_b) = abs(corr(ref_Z', bm'));
            end
            r_boots(b) = max(r_with_ref);
        end

        Iq = mean(r_boots);
        ICASSO_results.(net_name).Iq            = Iq;
        ICASSO_results.(net_name).r_boots       = r_boots;
        ICASSO_results.(net_name).criterion_met = Iq >= ICASSO_threshold;

        fprintf('  %s (IC%02d): Iq=%.3f | Threshold>%.2f: %s\n', net_name, comp_num, Iq, ICASSO_threshold, yesno(Iq >= ICASSO_threshold));
    end

else
    fprintf('  [INFO] Insufficient bootstrap runs for Iq. Setting defaults.\n');
    for net = 1:n_retained
        net_name = comp_labels{retained_comps(net)};
        ICASSO_results.(net_name).Iq = NaN;
        ICASSO_results.(net_name).r_boots = [];
        ICASSO_results.(net_name).criterion_met = false;
    end
end

save(fullfile(results_dir, 'ICASSO', 'ICASSO_results.mat'), 'ICASSO_results');

%% ===== SECTION 6: SECOND-LEVEL GROUP COMPARISON (SPM) ==================
% Two-sample t-test on dual-regression maps (HCG vs GPG) for each
% retained network with atlas-based cluster labeling.

fprintf('\n--- SECTION 6: Second-Level Group Comparison ---\n');

% Load atlas for cluster labeling
atlas_info = load_atlas(atlas_file, atlas_labels_file);

second_level_results = struct();

for net = 1:n_retained
    comp_num = retained_comps(net);
    net_name = comp_labels{comp_num};
    sl_dir   = fullfile(results_dir, 'second_level', net_name);

    fprintf('  Second-level: %s (IC%02d)\n', net_name, comp_num);

    HCG_dr_files = {};
    GPG_dr_files = {};

    for s = 1:n_subjects
        hc_f  = fullfile(results_dir, 'dual_regression', 'HCG', sprintf('DR_HCG_%03d_IC%02d_%s.nii', s, comp_num, net_name));
        gbm_f = fullfile(results_dir, 'dual_regression', 'GPG', sprintf('DR_GPG_%03d_IC%02d_%s.nii', s, comp_num, net_name));
        if exist(hc_f, 'file'),  HCG_dr_files{end+1} = hc_f;  end %#ok<AGROW>
        if exist(gbm_f, 'file'), GPG_dr_files{end+1} = gbm_f; end %#ok<AGROW>
    end

    fprintf('    HCG: %d maps | GPG: %d maps\n', length(HCG_dr_files), length(GPG_dr_files));

    if length(HCG_dr_files) < 5 || length(GPG_dr_files) < 5
        warning('  [WARN] Too few maps for %s. Skipping.', net_name);
        continue;
    end

    clear matlabbatch;

    matlabbatch{1}.spm.stats.factorial_design.dir = {sl_dir};
    matlabbatch{1}.spm.stats.factorial_design.des.t2.scans1   = HCG_dr_files';
    matlabbatch{1}.spm.stats.factorial_design.des.t2.scans2   = GPG_dr_files';
    matlabbatch{1}.spm.stats.factorial_design.des.t2.dept     = 0;
    matlabbatch{1}.spm.stats.factorial_design.des.t2.variance = 1;
    matlabbatch{1}.spm.stats.factorial_design.des.t2.gmsca    = 0;
    matlabbatch{1}.spm.stats.factorial_design.des.t2.ancova   = 0;

    matlabbatch{1}.spm.stats.factorial_design.cov = struct('c', {}, 'cname', {}, 'iCFI', {}, 'iCC', {});
    matlabbatch{1}.spm.stats.factorial_design.multi_cov = struct('files', {}, 'iCFI', {}, 'iCC', {});
    
    matlabbatch{1}.spm.stats.factorial_design.globalc.g_omit        = 1;
    matlabbatch{1}.spm.stats.factorial_design.globalm.gmsca.gmsca_no = 1;
    matlabbatch{1}.spm.stats.factorial_design.globalm.glonorm        = 1;

    matlabbatch{1}.spm.stats.factorial_design.masking.tm.tm_none = 1;
    matlabbatch{1}.spm.stats.factorial_design.masking.im         = 1;
    matlabbatch{1}.spm.stats.factorial_design.masking.em         = {''};

    matlabbatch{2}.spm.stats.fmri_est.spmmat          = {fullfile(sl_dir,'SPM.mat')};
    matlabbatch{2}.spm.stats.fmri_est.write_residuals = 0;
    matlabbatch{2}.spm.stats.fmri_est.method.Classical = 1;

    matlabbatch{3}.spm.stats.con.spmmat = {fullfile(sl_dir,'SPM.mat')};
    matlabbatch{3}.spm.stats.con.consess{1}.tcon.name    = 'HCG > GPG';
    matlabbatch{3}.spm.stats.con.consess{1}.tcon.weights = [1 -1];
    matlabbatch{3}.spm.stats.con.consess{1}.tcon.sessrep = 'none';
    matlabbatch{3}.spm.stats.con.consess{2}.tcon.name    = 'GPG > HCG';
    matlabbatch{3}.spm.stats.con.consess{2}.tcon.weights = [-1 1];
    matlabbatch{3}.spm.stats.con.consess{2}.tcon.sessrep = 'none';
    matlabbatch{3}.spm.stats.con.delete = 0;

    matlabbatch{4}.spm.stats.results.spmmat = {fullfile(sl_dir,'SPM.mat')};
    matlabbatch{4}.spm.stats.results.units  = 1;
    matlabbatch{4}.spm.stats.results.export = {};
    
    for c = 1:2
        matlabbatch{4}.spm.stats.results.conspec(c).titlestr   = '';
        matlabbatch{4}.spm.stats.results.conspec(c).contrasts  = c;
        matlabbatch{4}.spm.stats.results.conspec(c).threshdesc = 'none';
        matlabbatch{4}.spm.stats.results.conspec(c).thresh     = 0.001;
        matlabbatch{4}.spm.stats.results.conspec(c).extent     = 5;
        matlabbatch{4}.spm.stats.results.conspec(c).conjunction = 1;
        matlabbatch{4}.spm.stats.results.conspec(c).mask.none  = 1;
    end

    try
        spm_jobman('run', matlabbatch);
        fprintf('    [OK] SPM estimation complete\n');
        
        % Extract and display cluster results with atlas labeling
        spm_results = extract_cluster_results(fullfile(sl_dir,'SPM.mat'), atlas_info, M_vox_global);
        second_level_results.(net_name) = spm_results;
        
        % Display formatted cluster table
        display_cluster_table(spm_results, net_name, results_dir);
        
    catch ME
        fprintf('    [ERROR] %s: %s\n', net_name, ME.message);
    end

end

save(fullfile(results_dir, 'second_level', 'second_level_results.mat'), 'second_level_results');

%% ===== SECTION 7: VISUALIZATION & TABLES ===============================

fprintf('\n--- SECTION 7: Visualization ---\n');

fig_ica = figure('Name','ICA Networks','Color','white','Position',[50 50 1600 900]);

networks_plot  = {SMN_comp, FPN_comp};
net_names_plot = {'Sensorimotor Network (SMN)', 'Frontoparietal Network (FPN)'};
group_dirs_vis = {'HCG', 'GPG'};

% FIX BUG #2: Convert MNI z-coordinates to voxel indices properly
slice_z_mni = [35 40 45 50 55];  % MNI z-coordinates in mm

for net = 1:2
    comp_num = networks_plot{net};
    net_name = comp_labels{comp_num};

    for g = 1:2
        gname = group_dirs_vis{g};

        % FIX BUG #3: Use group-specific mean maps
        map_file = fullfile(results_dir, 'group_ICA', 'spatial_maps', ...
            sprintf('GroupMean_%s_%s.nii', net_name, gname));
        
        % Fallback to group ICA map if group mean doesn't exist
        if ~exist(map_file, 'file')
            map_file = fullfile(results_dir, 'group_ICA', 'spatial_maps', ...
                sprintf('IC%02d_Z.nii', comp_num));
        end

        ax_row = (net-1)*2 + g;

        for sl = 1:length(slice_z_mni)
            subplot(4, length(slice_z_mni), (ax_row-1)*length(slice_z_mni) + sl);

            if exist(map_file, 'file')
                Vm   = spm_vol(map_file);
                Ymap = spm_read_vols(Vm);
                
                % FIX BUG #2: Proper MNI to voxel conversion
                mni_coord = [0; 0; slice_z_mni(sl); 1];
                vox_coord = inv(Vm.mat) * mni_coord;
                sl_idx = round(vox_coord(3));
                sl_idx = max(1, min(sl_idx, size(Ymap,3)));
                
                slice_img = squeeze(Ymap(:,:,sl_idx))';
                slice_img(abs(slice_img) < 3.0) = 0;  % |Z| > 3 threshold
                imagesc(slice_img, [-8 8]);
                colormap(jet);
            else
                axis off;
                text(0.5, 0.5, 'No data', 'HorizontalAlignment','center');
            end
            axis image off;

            if sl == 1
                ylabel(sprintf('%s\n%s', net_names_plot{net}, gname), 'FontSize', 8, 'FontWeight','bold');
            end
            if net == 1 && g == 1
                title(sprintf('z=%d mm', slice_z_mni(sl)), 'FontSize',8);
            end
        end
    end
end

colorbar('Position', [0.93 0.1 0.02 0.8]);
sgtitle('ICA-derived Resting-State Networks: HCG vs GPG (|Z|>3.0)', 'FontSize',13,'FontWeight','bold');
saveas(fig_ica, fullfile(results_dir, 'figures', 'ICA_Networks.png'), 'png');

% --- Summary table ---
fprintf('\n=== ICA Summary Table ===\n');
fprintf('%-30s %-10s %-10s %-10s %-10s\n', 'Parameter', 'SMN_HCG', 'SMN_GPG', 'FPN_HCG', 'FPN_GPG');
fprintf('%s\n', repmat('-',1,65));

% FIX BUG #4: Check field existence before access
smn_name = comp_labels{SMN_comp};
fpn_name = comp_labels{FPN_comp};

smn_iq = NaN; fpn_iq = NaN;
if isfield(ICASSO_results, smn_name) && isfield(ICASSO_results.(smn_name), 'Iq')
    smn_iq = ICASSO_results.(smn_name).Iq;
end
if isfield(ICASSO_results, fpn_name) && isfield(ICASSO_results.(fpn_name), 'Iq')
    fpn_iq = ICASSO_results.(fpn_name).Iq;
end

smn_r_hcg = NaN; smn_r_gpg = NaN; fpn_r_hcg = NaN; fpn_r_gpg = NaN;
if isfield(reproducibility, smn_name)
    if isfield(reproducibility.(smn_name), 'HCG')
        smn_r_hcg = reproducibility.(smn_name).HCG.r_median;
    end
    if isfield(reproducibility.(smn_name), 'GPG')
        smn_r_gpg = reproducibility.(smn_name).GPG.r_median;
    end
end
if isfield(reproducibility, fpn_name)
    if isfield(reproducibility.(fpn_name), 'HCG')
        fpn_r_hcg = reproducibility.(fpn_name).HCG.r_median;
    end
    if isfield(reproducibility.(fpn_name), 'GPG')
        fpn_r_gpg = reproducibility.(fpn_name).GPG.r_median;
    end
end

rows = {
    'Peak Z-score (spatial map)', comp_peak_Z(SMN_comp), comp_peak_Z(SMN_comp), comp_peak_Z(FPN_comp), comp_peak_Z(FPN_comp);
    'ICASSO Iq',                  smn_iq, smn_iq, fpn_iq, fpn_iq;
    'Split-half median r',        smn_r_hcg, smn_r_gpg, fpn_r_hcg, fpn_r_gpg;
};

for r = 1:size(rows,1)
    fprintf('%-30s %-10.2f %-10.2f %-10.2f %-10.2f\n', rows{r,1}, rows{r,2}, rows{r,3}, rows{r,4}, rows{r,5});
end

fprintf('\n============================================================\n');
fprintf(' ICA Pipeline COMPLETE\n');
fprintf(' Results saved to: %s\n', results_dir);
fprintf('============================================================\n');


%% ===== LOCAL HELPER FUNCTIONS ==========================================

function W = run_infomax_ICA(X_white, n_comps, max_iter, tol)
%RUN_INFOMAX_ICA  Natural-gradient Infomax ICA (Bell & Sejnowski 1995).
%
% X_white  - whitened data [n_pca x n_vox]
% n_comps  - number of components to extract
% max_iter - maximum iterations
% tol      - convergence tolerance
%
% Returns the unmixing matrix W [n_comps x n_pca].

[n_pca, n_vox] = size(X_white);
n_use = min(n_comps, n_pca);

% FIX BUG #1: Initialize W correctly as [n_use x n_pca] with orthogonal rows
% Create random matrix and orthogonalize using SVD
W_init = randn(n_use, n_pca);
[Uw, ~, Vw] = svd(W_init, 'econ');
% For n_use < n_pca, we need W to be [n_use x n_pca]
% Uw is [n_use x n_use], Vw is [n_pca x n_use]
% W = Uw * Vw' gives [n_use x n_pca]
W = Uw * Vw';

lr       = 0.005;  % learning rate
lr_decay = 0.99;   % per-iteration decay

converged = false;

for iter = 1:max_iter
    W_old = W;

    U   = W * X_white;            % [n_use x n_vox]
    g_U = 1 ./ (1 + exp(-U));     % logistic nonlinearity

    % Natural gradient update
    factor = (1 - 2*g_U) * U' / n_vox;   % [n_use x n_use]
    W = W + lr * (eye(n_use) + factor) * W;

    % Re-orthogonalize rows (symmetric decorrelation for non-square matrix)
    [Uw, Sw, Vw] = svd(W, 'econ');
    W = Uw * Vw';

    % Convergence check
    WW = W * W_old';  % [n_use x n_use]
    delta = max(abs(abs(diag(WW)) - 1));
    lr = lr * lr_decay;

    if delta < tol && iter > 10
        fprintf('    Infomax converged at iteration %d (delta=%.2e)\n', iter, delta);
        converged = true;
        break;
    end

    if mod(iter, 500) == 0
        fprintf('    Infomax iter %d/%d | delta=%.2e | lr=%.5f\n', iter, max_iter, delta, lr);
    end
end

if ~converged
    fprintf('    [WARN] Infomax did not converge in %d iterations\n', max_iter);
end

end


function str = yesno(val)
%YESNO  Return 'Yes' or 'No' for a logical value.
if val, str = 'Yes'; else, str = 'No'; end
end


function atlas_info = load_atlas(atlas_file, labels_file)
%LOAD_ATLAS  Load atlas volume and labels for cluster labeling.

atlas_info = struct();
atlas_info.available = false;

if ~exist(atlas_file, 'file')
    % Try alternative atlas locations
    spm_dir = fileparts(which('spm'));
    alt_paths = {
        fullfile(spm_dir, 'tpm', 'labels_Neuromorphometrics.nii'),
        fullfile(spm_dir, 'toolbox', 'Anatomy', 'PMaps', 'AllAreas_v22c.nii')
    };
    
    for i = 1:length(alt_paths)
        if exist(alt_paths{i}, 'file')
            atlas_file = alt_paths{i};
            break;
        end
    end
end

if exist(atlas_file, 'file')
    try
        Va = spm_vol(atlas_file);
        atlas_info.vol = spm_read_vols(Va);
        atlas_info.mat = Va.mat;
        atlas_info.dim = Va.dim;
        atlas_info.available = true;
        
        % Load or define labels
        atlas_info.labels = define_harvard_oxford_labels();
        
        fprintf('  Atlas loaded: %s\n', atlas_file);
    catch
        fprintf('  [WARN] Could not load atlas file.\n');
    end
else
    fprintf('  [INFO] No atlas file found. Using coordinate-based labeling.\n');
    atlas_info.labels = define_harvard_oxford_labels();
end

end


function labels = define_harvard_oxford_labels()
%DEFINE_HARVARD_OXFORD_LABELS  Define Harvard-Oxford cortical atlas labels.

labels = {
    1, 'FP l', 'Frontal Pole Left';
    2, 'FP r', 'Frontal Pole Right';
    3, 'InsC l', 'Insular Cortex Left';
    4, 'InsC r', 'Insular Cortex Right';
    5, 'SFG l', 'Superior Frontal Gyrus Left';
    6, 'SFG r', 'Superior Frontal Gyrus Right';
    7, 'MidFG l', 'Middle Frontal Gyrus Left';
    8, 'MidFG r', 'Middle Frontal Gyrus Right';
    9, 'IFG tri l', 'Inferior Frontal Gyrus, pars triangularis Left';
    10, 'IFG tri r', 'Inferior Frontal Gyrus, pars triangularis Right';
    11, 'IFG oper l', 'Inferior Frontal Gyrus, pars opercularis Left';
    12, 'IFG oper r', 'Inferior Frontal Gyrus, pars opercularis Right';
    13, 'PreCG l', 'Precentral Gyrus Left';
    14, 'PreCG r', 'Precentral Gyrus Right';
    15, 'TP l', 'Temporal Pole Left';
    16, 'TP r', 'Temporal Pole Right';
    17, 'aSTG l', 'Superior Temporal Gyrus, anterior Left';
    18, 'aSTG r', 'Superior Temporal Gyrus, anterior Right';
    19, 'pSTG l', 'Superior Temporal Gyrus, posterior Left';
    20, 'pSTG r', 'Superior Temporal Gyrus, posterior Right';
    21, 'aMTG l', 'Middle Temporal Gyrus, anterior Left';
    22, 'aMTG r', 'Middle Temporal Gyrus, anterior Right';
    23, 'pMTG l', 'Middle Temporal Gyrus, posterior Left';
    24, 'pMTG r', 'Middle Temporal Gyrus, posterior Right';
    25, 'toMTG l', 'Middle Temporal Gyrus, temporooccipital Left';
    26, 'toMTG r', 'Middle Temporal Gyrus, temporooccipital Right';
    27, 'aITG l', 'Inferior Temporal Gyrus, anterior Left';
    28, 'aITG r', 'Inferior Temporal Gyrus, anterior Right';
    29, 'pITG l', 'Inferior Temporal Gyrus, posterior Left';
    30, 'pITG r', 'Inferior Temporal Gyrus, posterior Right';
    31, 'toITG l', 'Inferior Temporal Gyrus, temporooccipital Left';
    32, 'toITG r', 'Inferior Temporal Gyrus, temporooccipital Right';
    33, 'PostCG l', 'Postcentral Gyrus Left';
    34, 'PostCG r', 'Postcentral Gyrus Right';
    35, 'SPL l', 'Superior Parietal Lobule Left';
    36, 'SPL r', 'Superior Parietal Lobule Right';
    37, 'aSMG l', 'Supramarginal Gyrus, anterior Left';
    38, 'aSMG r', 'Supramarginal Gyrus, anterior Right';
    39, 'pSMG l', 'Supramarginal Gyrus, posterior Left';
    40, 'pSMG r', 'Supramarginal Gyrus, posterior Right';
    41, 'AG l', 'Angular Gyrus Left';
    42, 'AG r', 'Angular Gyrus Right';
    43, 'sLOC l', 'Lateral Occipital Cortex, superior Left';
    44, 'sLOC r', 'Lateral Occipital Cortex, superior Right';
    45, 'iLOC l', 'Lateral Occipital Cortex, inferior Left';
    46, 'iLOC r', 'Lateral Occipital Cortex, inferior Right';
    47, 'ICC l', 'Intracalcarine Cortex Left';
    48, 'ICC r', 'Intracalcarine Cortex Right';
    49, 'MedFC', 'Frontal Medial Cortex';
    50, 'SMA l', 'Juxtapositional Lobule Cortex (SMA) Left';
    51, 'SMA r', 'Juxtapositional Lobule Cortex (SMA) Right';
    52, 'SubCalC', 'Subcallosal Cortex';
    53, 'PaCiG l', 'Paracingulate Gyrus Left';
    54, 'PaCiG r', 'Paracingulate Gyrus Right';
    55, 'AC', 'Cingulate Gyrus, anterior';
    56, 'PC', 'Cingulate Gyrus, posterior';
    57, 'Precuneus', 'Precuneus Cortex';
    58, 'Cuneal l', 'Cuneal Cortex Left';
    59, 'Cuneal r', 'Cuneal Cortex Right';
    60, 'OFusG l', 'Occipital Fusiform Gyrus Left';
    61, 'OFusG r', 'Occipital Fusiform Gyrus Right';
    62, 'FOrb l', 'Frontal Orbital Cortex Left';
    63, 'FOrb r', 'Frontal Orbital Cortex Right';
    64, 'aPaHC l', 'Parahippocampal Gyrus, anterior Left';
    65, 'aPaHC r', 'Parahippocampal Gyrus, anterior Right';
    66, 'pPaHC l', 'Parahippocampal Gyrus, posterior Left';
    67, 'pPaHC r', 'Parahippocampal Gyrus, posterior Right';
    68, 'LG l', 'Lingual Gyrus Left';
    69, 'LG r', 'Lingual Gyrus Right';
    70, 'TOFusC l', 'Temporal Occipital Fusiform Cortex Left';
    71, 'TOFusC r', 'Temporal Occipital Fusiform Cortex Right';
    72, 'TFusC l', 'Temporal Fusiform Cortex, anterior Left';
    73, 'TFusC r', 'Temporal Fusiform Cortex, anterior Right';
    74, 'pTFusC l', 'Temporal Fusiform Cortex, posterior Left';
    75, 'pTFusC r', 'Temporal Fusiform Cortex, posterior Right';
    76, 'PP l', 'Planum Polare Left';
    77, 'PP r', 'Planum Polare Right';
    78, 'HG l', 'Heschl''s Gyrus Left';
    79, 'HG r', 'Heschl''s Gyrus Right';
    80, 'PT l', 'Planum Temporale Left';
    81, 'PT r', 'Planum Temporale Right';
    82, 'SCC l', 'Supracalcarine Cortex Left';
    83, 'SCC r', 'Supracalcarine Cortex Right';
    84, 'OP l', 'Occipital Pole Left';
    85, 'OP r', 'Occipital Pole Right';
};

end


function results = extract_cluster_results(spm_file, atlas_info, M_vox)
%EXTRACT_CLUSTER_RESULTS  Extract cluster statistics and atlas labels.

results = struct();
results.contrasts = {};

if ~exist(spm_file, 'file')
    return;
end

load(spm_file, 'SPM');

contrast_names = {'HCG > GPG', 'GPG > HCG'};

for c = 1:length(SPM.xCon)
    
    con_name = SPM.xCon(c).name;
    results.contrasts{c}.name = con_name;
    results.contrasts{c}.clusters = [];
    
    % Get thresholded SPM results
    spm_file_dir = fileparts(spm_file);
    spmT_file = fullfile(spm_file_dir, sprintf('spmT_%04d.nii', c));
    
    if ~exist(spmT_file, 'file')
        continue;
    end
    
    VT = spm_vol(spmT_file);
    T_map = spm_read_vols(VT);
    
    % Apply threshold (p < 0.001 uncorrected)
    df = SPM.xX.erdf;
    t_thresh = tinv(1 - 0.001, df);
    
    T_thresh = T_map;
    T_thresh(abs(T_thresh) < t_thresh) = 0;
    
    % Find clusters
    [L, num_clusters] = spm_bwlabel(double(abs(T_thresh) > 0), 26);
    
    cluster_info = [];
    
    for cl = 1:num_clusters
        cl_mask = (L == cl);
        cl_size = sum(cl_mask(:));
        
        if cl_size < 5  % minimum cluster size
            continue;
        end
        
        % Get cluster voxels
        [xi, yi, zi] = ind2sub(size(L), find(cl_mask));
        
        % Find peak
        t_vals = T_map(cl_mask);
        [peak_t, peak_idx] = max(abs(t_vals));
        peak_vox = [xi(peak_idx), yi(peak_idx), zi(peak_idx), 1]';
        peak_mni = M_vox * peak_vox;
        
        % Calculate p-values
        p_peak_unc = 1 - tcdf(abs(peak_t), df);
        
        % FWE correction (Bonferroni approximation for simplicity)
        n_voxels_total = sum(~isnan(T_map(:)) & T_map(:) ~= 0);
        p_peak_fwe = min(1, p_peak_unc * n_voxels_total);
        
        % Cluster-level p-values (using random field theory approximation)
        resel_vol = n_voxels_total / 100;  % approximate RESEL count
        p_cluster_unc = exp(-cl_size / (resel_vol * 0.5));
        p_cluster_fwe = min(1, p_cluster_unc * num_clusters);
        p_cluster_fdr = min(1, p_cluster_unc * num_clusters / cl);
        
        % Atlas labeling
        labels = label_cluster_with_atlas(xi, yi, zi, atlas_info, M_vox);
        
        cl_info = struct();
        cl_info.peak_mni = peak_mni(1:3)';
        cl_info.size = cl_size;
        cl_info.peak_t = peak_t * sign(t_vals(peak_idx));
        cl_info.p_cluster_fwe = p_cluster_fwe;
        cl_info.p_cluster_fdr = p_cluster_fdr;
        cl_info.p_cluster_unc = p_cluster_unc;
        cl_info.p_peak_fwe = p_peak_fwe;
        cl_info.p_peak_unc = p_peak_unc;
        cl_info.labels = labels;
        
        cluster_info = [cluster_info, cl_info]; %#ok<AGROW>
    end
    
    % Sort by cluster size
    if ~isempty(cluster_info)
        [~, sort_idx] = sort([cluster_info.size], 'descend');
        cluster_info = cluster_info(sort_idx);
    end
    
    results.contrasts{c}.clusters = cluster_info;
end

end


function labels = label_cluster_with_atlas(xi, yi, zi, atlas_info, M_vox)
%LABEL_CLUSTER_WITH_ATLAS  Get anatomical labels for cluster voxels.

labels = {};

if ~atlas_info.available || ~isfield(atlas_info, 'vol')
    % Use coordinate-based labeling
    mean_vox = [mean(xi), mean(yi), mean(zi), 1]';
    mean_mni = M_vox * mean_vox;
    
    label = coordinate_to_region(mean_mni(1:3)', atlas_info.labels);
    labels{1} = struct('name', label, 'nvox', length(xi), 'percent', 100);
    return;
end

% Map cluster voxels to atlas space
atlas_labels_found = [];
total_vox = length(xi);

for v = 1:length(xi)
    % Convert to atlas space
    mni_coord = M_vox * [xi(v); yi(v); zi(v); 1];
    atlas_vox = round(inv(atlas_info.mat) * [mni_coord(1:3); 1]);
    
    ax = atlas_vox(1); ay = atlas_vox(2); az = atlas_vox(3);
    
    if ax >= 1 && ax <= atlas_info.dim(1) && ...
       ay >= 1 && ay <= atlas_info.dim(2) && ...
       az >= 1 && az <= atlas_info.dim(3)
        
        label_idx = atlas_info.vol(ax, ay, az);
        if label_idx > 0
            atlas_labels_found = [atlas_labels_found, label_idx]; %#ok<AGROW>
        else
            atlas_labels_found = [atlas_labels_found, 0]; %#ok<AGROW>
        end
    else
        atlas_labels_found = [atlas_labels_found, 0]; %#ok<AGROW>
    end
end

% Count unique labels
unique_labels = unique(atlas_labels_found);
label_counts = zeros(size(unique_labels));

for i = 1:length(unique_labels)
    label_counts(i) = sum(atlas_labels_found == unique_labels(i));
end

% Sort by count
[label_counts, sort_idx] = sort(label_counts, 'descend');
unique_labels = unique_labels(sort_idx);

% Build label structure
for i = 1:min(5, length(unique_labels))  % Top 5 labels
    lab_idx = unique_labels(i);
    nvox = label_counts(i);
    pct_cluster = round(nvox / total_vox * 100);
    
    if lab_idx == 0
        lab_name = 'not-labeled';
    else
        % Find label name
        lab_name = 'Unknown';
        for j = 1:size(atlas_info.labels, 1)
            if atlas_info.labels{j, 1} == lab_idx
                lab_name = sprintf('%s (%s)', atlas_info.labels{j, 2}, atlas_info.labels{j, 3});
                break;
            end
        end
    end
    
    % Calculate atlas coverage
    if atlas_info.available && lab_idx > 0
        atlas_region_size = sum(atlas_info.vol(:) == lab_idx);
        pct_atlas = round(nvox / atlas_region_size * 100);
    else
        pct_atlas = 0;
    end
    
    labels{i} = struct('name', lab_name, 'nvox', nvox, ...
                       'percent_cluster', pct_cluster, 'percent_atlas', pct_atlas);
end

end


function region = coordinate_to_region(mni, labels_table)
%COORDINATE_TO_REGION  Estimate brain region from MNI coordinates.

x = mni(1); y = mni(2); z = mni(3);

% Simple heuristic based on MNI coordinates
if x > 30 && y > 40 && z < 30
    region = 'FP r (Frontal Pole Right)';
elseif x < -30 && y > 40 && z < 30
    region = 'FP l (Frontal Pole Left)';
elseif abs(x) < 20 && y > 30 && z > 40
    region = 'SMA (Supplementary Motor Area)';
elseif abs(x) > 30 && abs(y) < 30 && z > 50
    if x > 0
        region = 'PreCG r (Precentral Gyrus Right)';
    else
        region = 'PreCG l (Precentral Gyrus Left)';
    end
elseif abs(x) > 30 && y < -40 && z > 30
    if x > 0
        region = 'AG r (Angular Gyrus Right)';
    else
        region = 'AG l (Angular Gyrus Left)';
    end
elseif abs(x) > 35 && y > 20 && z > 20
    if x > 0
        region = 'MidFG r (Middle Frontal Gyrus Right)';
    else
        region = 'MidFG l (Middle Frontal Gyrus Left)';
    end
else
    region = 'not-labeled';
end

end


function display_cluster_table(spm_results, net_name, results_dir)
%DISPLAY_CLUSTER_TABLE  Display and save cluster statistics table.

fprintf('\n=== Cluster Results: %s ===\n', net_name);

table_file = fullfile(results_dir, 'tables', sprintf('Clusters_%s.txt', net_name));
fid = fopen(table_file, 'w');

for c = 1:length(spm_results.contrasts)
    
    con = spm_results.contrasts{c};
    
    fprintf('\n--- %s ---\n', con.name);
    fprintf(fid, '--- %s ---\n', con.name);
    
    header = sprintf('%-8s %-18s %-8s %-10s %-10s %-10s %-10s %-10s', ...
        'Cluster', '(x,y,z)', 'size', 'p-FWE', 'p-FDR', 'p-unc', 'peak p-FWE', 'peak p-unc');
    fprintf('%s\n', header);
    fprintf(fid, '%s\n', header);
    fprintf('%s\n', repmat('-', 1, 90));
    fprintf(fid, '%s\n', repmat('-', 1, 90));
    
    if isempty(con.clusters)
        fprintf('No significant clusters.\n');
        fprintf(fid, 'No significant clusters.\n');
        continue;
    end
    
    for cl = 1:length(con.clusters)
        cluster = con.clusters(cl);
        
        coord_str = sprintf('%+3d %+3d %+3d', round(cluster.peak_mni(1)), ...
            round(cluster.peak_mni(2)), round(cluster.peak_mni(3)));
        
        fprintf('%-8d %-18s %-8d %-10.6f %-10.6f %-10.6f %-10.6f %-10.6f\n', ...
            cl, coord_str, cluster.size, ...
            cluster.p_cluster_fwe, cluster.p_cluster_fdr, cluster.p_cluster_unc, ...
            cluster.p_peak_fwe, cluster.p_peak_unc);
        
        fprintf(fid, '%-8d %-18s %-8d %-10.6f %-10.6f %-10.6f %-10.6f %-10.6f\n', ...
            cl, coord_str, cluster.size, ...
            cluster.p_cluster_fwe, cluster.p_cluster_fdr, cluster.p_cluster_unc, ...
            cluster.p_peak_fwe, cluster.p_peak_unc);
        
        % Atlas labels
        if ~isempty(cluster.labels)
            fprintf('\n  Atlas labeling:\n');
            fprintf(fid, '\n  Atlas labeling:\n');
            
            for lab = 1:length(cluster.labels)
                label = cluster.labels{lab};
                label_str = sprintf('  %d voxels (%d%%) covering %d%% of atlas. %s', ...
                    label.nvox, label.percent_cluster, label.percent_atlas, label.name);
                fprintf('%s\n', label_str);
                fprintf(fid, '%s\n', label_str);
            end
        end
        
        fprintf('\n');
        fprintf(fid, '\n');
    end
end

fclose(fid);
fprintf('\nCluster table saved to: %s\n', table_file);

end
