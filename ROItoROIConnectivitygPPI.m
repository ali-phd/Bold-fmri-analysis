clc; clear; close all;
%% ===== SECTION 0: CONFIGURATION & ROI DEFINITION =======================
fprintf('============================================================\n');
fprintf(' ROI-to-ROI gPPI Analysis\n');
fprintf(' Motor Task fMRI: HCG vs Glioblastoma (GPG)\n');
fprintf('============================================================\n\n');
% ===== USER CONFIGURATION - EDIT THESE PATHS =====
spm_path = '/path/to/spm12';    % <<< EDIT: Path to SPM12
root_dir = '/path/to/Project';  % <<< EDIT: Path to project folder
% Initialize SPM
addpath(spm_path);
spm('defaults','FMRI');
spm_jobman('initcfg');
data_dir    = fullfile(root_dir, 'data');
HC_dir      = fullfile(data_dir, 'HCG');
GBM_dir     = fullfile(data_dir, 'GPG');
results_dir = fullfile(root_dir, 'results', 'ROI_to_ROI');
% Create output directories
out_subdirs = {
    'GLM_firstlevel', 'GLM_firstlevel/HCG', 'GLM_firstlevel/GPG', ...
    'ROI_masks', ...
    'ROI_timeseries', 'ROI_timeseries/HCG', 'ROI_timeseries/GPG', ...
    'gPPI_matrices', 'gPPI_matrices/HCG', 'gPPI_matrices/GPG', ...
    'second_level', ...
    'split_half', ...
    'figures', 'tables'
};
for i = 1:length(out_subdirs)
    if ~exist(fullfile(results_dir, out_subdirs{i}), 'dir')
        mkdir(fullfile(results_dir, out_subdirs{i}));
    end
end
% Acquisition parameters
TR          = 2.0;
n_vols_task = 200;
n_slices    = 32;
vox_size    = [2 2 2];
% ==========================================================================
% BUG FIX #1: Task timing - INTERLEAVED block design
% Original: sequential (R,R,R...L,L,L...B,B,B) exceeded scan duration
% Fixed: interleaved (R,L,B,R,L,B...) - all conditions have valid onsets
% ==========================================================================
block_dur_sec  = 20;   % task block duration (s)
rest_dur_sec   = 20;   % rest block duration (s)
n_blocks_total = 9;    % Total blocks: 9 * 40s = 360s < 400s
n_blocks_per_cond = 3; % 3 blocks per condition
conditions = {'RightHand', 'LeftHand', 'Bimanual'};
n_conds    = length(conditions);
% Behavioral covariates
n_behav_covariates = 3;
% Statistical thresholds
vox_thresh_gPPI = 0.05;
cluster_FWE     = 0.05;
FDR_thresh      = 0.05;
% ----- 33 ROI definition -----
ROI_labels = {
    'OccipPole_L',      'OccipPole_R', ...
    'Cereb1_L',         'Cereb1_R', ...
    'Cereb2_L',         'Cereb2_R', ...
    'Cereb3_L',         'Cereb3_R', ...
    'Cereb7_L',         'Cereb7_R', ...
    'Cereb8_L',         'Cereb8_R', ...
    'Cereb9_L',         'Cereb9_R', ...
    'Cereb10_L',        'Cereb10_R', ...
    'Caudate_L',        'Caudate_R', ...
    'Putamen_L',        'Putamen_R', ...
    'Thalamus_L',       'Thalamus_R', ...
    'SensoriMotor_Sup_L',  'SensoriMotor_Lat_L',  'SensoriMotor_Lat_R', ...
    'FrontoPar_PPC_L',  'FrontoPar_PPC_R', ...
    'MedFC_L',          'MedFC_R', ...
    'PaCiG_L',          'PaCiG_R', ...
    'FrontalPole_L',    'FrontalPole_R'
};
% MNI coordinates
ROI_coords_MNI = [
    -18, -96, -12;   18, -96, -12;   % OccipPole L/R
    -10, -54, -20;   10, -54, -20;   % Cereb1 L/R
    -10, -60, -30;   10, -60, -30;   % Cereb2 L/R
    -14, -62, -36;   14, -62, -36;   % Cereb3 L/R
    -24, -64, -28;   24, -64, -28;   % Cereb7 L/R
    -28, -66, -32;   28, -66, -32;   % Cereb8 L/R
    -14, -58, -48;   14, -58, -48;   % Cereb9 L/R
     -8, -50, -36;    8, -50, -36;   % Cereb10 L/R
    -14,  16,   2;   14,  16,   2;   % Caudate L/R
    -26,  -4,   2;   26,  -4,   2;   % Putamen L/R
    -14, -16,   8;   14, -16,   8;   % Thalamus L/R
     -6, -26,  66;  -42, -26,  54;   42, -26,  54;   % SensoriMotor
    -46, -58,  46;   46, -58,  46;   % FrontoPar_PPC L/R
     -8,  24,  44;    8,  24,  44;   % MedFC L/R
    -10,  32,  26;   10,  32,  26;   % PaCiG L/R
    -28,  60,   0;   28,  60,   0;   % FrontalPole L/R
];
ROI_radius = 6;
n_ROIs = size(ROI_coords_MNI, 1);
assert(length(ROI_labels) == n_ROIs, ...
    'ROI_labels count (%d) must match ROI_coords_MNI rows (%d)', length(ROI_labels), n_ROIs);
% Define network categories for each ROI
ROI_network = cell(n_ROIs, 1);
ROI_network(1:2) = {'OCCIPITAL_POLE'};
ROI_network(3:16) = {'CEREBELLUM'};
ROI_network(17:22) = {'SUBCORTICAL'};
ROI_network(23:25) = {'SENSORIMOTOR'};
ROI_network(26:27) = {'FRONTOPARIETAL'};
ROI_network(28:29) = {'MEDIAL_FRONTAL'};
ROI_network(30:31) = {'PARACINGULATE'};
ROI_network(32:33) = {'FRONTAL_POLE'};
fprintf('[CONFIG] ROIs: %d | Radius: %dmm | TR: %.1fs\n', n_ROIs, ROI_radius, TR);
fprintf('[CONFIG] Task conditions: %s\n', strjoin(conditions, ', '));
fprintf('[CONFIG] Block design: INTERLEAVED (R-L-B-R-L-B...)\n');
fprintf('[CONFIG] Blocks per condition: %d\n\n', n_blocks_per_cond);
% Subject lists
n_subjects   = 25;
HC_subjects  = arrayfun(@(x) sprintf('HCG_%03d',x), 1:n_subjects,'UniformOutput',false);
GBM_subjects = arrayfun(@(x) sprintf('GPG_%03d',x), 1:n_subjects,'UniformOutput',false);
group_info = struct(...
    'name',  {'HCG',    'GPG'}, ...
    'dir',   {HC_dir,   GBM_dir}, ...
    'subjs', {HC_subjects, GBM_subjects} ...
);
%% ===== SECTION 1: FIRST-LEVEL gPPI MODEL (SPM) =========================
fprintf('--- SECTION 1: First-Level gPPI Model ---\n');
for g = 1:2
    gname     = group_info(g).name;
    gdir      = group_info(g).dir;
    subj_list = group_info(g).subjs;
    fprintf('\n[GROUP: %s]\n', gname);
    for s = 1:n_subjects
        subj_id  = subj_list{s};
        subj_dir = fullfile(gdir, subj_id);
        func_dir = fullfile(subj_dir, 'func');
        anat_dir = fullfile(subj_dir, 'anat');
        glm_dir  = fullfile(results_dir, 'GLM_firstlevel', gname, subj_id);
        
        if ~exist(glm_dir, 'dir')
            mkdir(glm_dir);
        end
        fprintf('  First-level gPPI: %s\n', subj_id);
        % --- Preprocessed task functional files ---
        task_files = cellstr(spm_select('ExtFPList', func_dir, '^swar.*task.*\.nii$', 1:n_vols_task));
        if isempty(task_files{1})
            task_files = cellstr(spm_select('ExtFPList', func_dir, '^swar.*motor.*\.nii$', 1:n_vols_task));
        end
        if isempty(task_files{1})
            task_files = cellstr(spm_select('ExtFPList', func_dir, '^swar.*\.nii$', 1:n_vols_task));
        end
        if isempty(task_files{1})
            warning('  [WARN] No task files for %s. Skipping.', subj_id);
            continue;
        end
        n_task_vols = length(task_files);
        fprintf('    Task volumes: %d\n', n_task_vols);
        % --- Behavioral data ---
        behav_file = fullfile(subj_dir, 'behavior', sprintf('behavior_%s.mat', subj_id));
        if exist(behav_file, 'file')
            behav = load(behav_file);
        else
            warning('    [WARN] Behavioral file not found. Using placeholder.');
            behav = create_placeholder_behavior(gname, n_blocks_per_cond, n_conds);
        end
        % --- Motion parameters ---
        rp_file = spm_select('FPList', func_dir, '^rp_.*task.*\.txt$');
        if isempty(rp_file)
            rp_file = spm_select('FPList', func_dir, '^rp_.*\.txt$');
        end
        if ~isempty(rp_file)
            motion_p = load(rp_file);
            if size(motion_p,1) > n_task_vols
                motion_p = motion_p(1:n_task_vols,:);
            end
        else
            warning('    [WARN] No motion parameters for %s', subj_id);
            motion_p = zeros(n_task_vols, 6);
        end
        % ==================================================================
        % BUG FIX #1: INTERLEAVED task onsets
        % Conditions cycle: R-L-B-R-L-B-R-L-B
        % ==================================================================
        onsets_all    = cell(n_conds, 1);
        durations_all = cell(n_conds, 1);
        for cond = 1:n_conds
            onsets_all{cond} = [];
            durations_all{cond} = [];
        end
        for blk = 1:n_blocks_total
            cond = mod(blk-1, n_conds) + 1;
            block_onset = rest_dur_sec + (blk-1) * (block_dur_sec + rest_dur_sec);
            
            if block_onset + block_dur_sec <= n_task_vols * TR
                onsets_all{cond}(end+1) = block_onset;
                durations_all{cond}(end+1) = block_dur_sec;
            end
        end
        % Verify all conditions have onsets
        for cond = 1:n_conds
            fprintf('    %s: %d blocks at [%s] sec\n', conditions{cond}, ...
                length(onsets_all{cond}), num2str(onsets_all{cond}));
        end
        % --- aCompCor regressors ---
        WM_file  = spm_select('FPList', anat_dir, '^c2.*\.nii$');
        CSF_file = spm_select('FPList', anat_dir, '^c3.*\.nii$');
        V_task = spm_vol(task_files{1});
        dims_task = V_task(1).dim;
        task4D = zeros([dims_task, n_task_vols], 'single');
        for t = 1:n_task_vols
            task4D(:,:,:,t) = single(spm_read_vols(spm_vol(task_files{t})));
        end
        aCompCor_WM  = extract_aCompCor_task(WM_file,  task4D, dims_task, n_task_vols, 5, V_task(1));
        aCompCor_CSF = extract_aCompCor_task(CSF_file, task4D, dims_task, n_task_vols, 5, V_task(1));
        clear task4D;
        save(fullfile(glm_dir, 'aCompCor_regressors.mat'), 'aCompCor_WM', 'aCompCor_CSF');
        % --- Motion: 24-parameter model ---
        motion_d1   = [zeros(1,6); diff(motion_p)];
        motion_sq   = motion_p.^2;
        motion_d1sq = motion_d1.^2;
        % --- Behavioral regressors ---
        behav_regressors = build_behavioral_regressors(behav, n_task_vols, TR, ...
            n_blocks_per_cond, n_conds, block_dur_sec, rest_dur_sec, n_blocks_total);
        % --- Scrubbing (FD > 0.5mm) ---
        FD = sum(abs(motion_d1), 2);
        scrub_idx = find(FD > 0.5);
        pct_scrubbed = 100 * length(scrub_idx) / n_task_vols;
        fprintf('    Scrubbed volumes: %d (%.1f%%)\n', length(scrub_idx), pct_scrubbed);
        if pct_scrubbed > 40
            warning('    [WARN] >40%% volumes scrubbed for %s!', subj_id);
        end
        R_nuisance = [motion_p, motion_d1, motion_sq, motion_d1sq, aCompCor_WM, aCompCor_CSF, behav_regressors];
        if ~isempty(scrub_idx)
            scrub_regs = zeros(n_task_vols, length(scrub_idx));
            for sv = 1:length(scrub_idx)
                scrub_regs(scrub_idx(sv), sv) = 1;
            end
            R_nuisance = [R_nuisance, scrub_regs];
        end
        R_file = fullfile(glm_dir, 'multiple_regressors.txt');
        dlmwrite(R_file, R_nuisance, 'delimiter', '\t', 'precision', 8);
        % ---- Build SPM First-Level Batch ----
        clear matlabbatch;
        matlabbatch{1}.spm.stats.fmri_spec.dir              = {glm_dir};
        matlabbatch{1}.spm.stats.fmri_spec.timing.units     = 'secs';
        matlabbatch{1}.spm.stats.fmri_spec.timing.RT        = TR;
        matlabbatch{1}.spm.stats.fmri_spec.timing.fmri_t    = 16;
        matlabbatch{1}.spm.stats.fmri_spec.timing.fmri_t0   = 8;
        matlabbatch{1}.spm.stats.fmri_spec.sess.scans       = task_files;
        matlabbatch{1}.spm.stats.fmri_spec.sess.multi_reg   = {R_file};
        matlabbatch{1}.spm.stats.fmri_spec.sess.hpf         = 128;
        matlabbatch{1}.spm.stats.fmri_spec.fact             = struct('name',{},'levels',{});
        matlabbatch{1}.spm.stats.fmri_spec.bases.hrf.derivs = [0 0];
        matlabbatch{1}.spm.stats.fmri_spec.volt             = 1;
        matlabbatch{1}.spm.stats.fmri_spec.global           = 'None';
        matlabbatch{1}.spm.stats.fmri_spec.mthresh          = 0.8;
        matlabbatch{1}.spm.stats.fmri_spec.mask             = {''};
        matlabbatch{1}.spm.stats.fmri_spec.cvi              = 'AR(1)';
        for cond = 1:n_conds
            if isempty(onsets_all{cond}), continue; end
            matlabbatch{1}.spm.stats.fmri_spec.sess.cond(cond).name     = conditions{cond};
            matlabbatch{1}.spm.stats.fmri_spec.sess.cond(cond).onset    = onsets_all{cond};
            matlabbatch{1}.spm.stats.fmri_spec.sess.cond(cond).duration = durations_all{cond};
            matlabbatch{1}.spm.stats.fmri_spec.sess.cond(cond).tmod     = 0;
            matlabbatch{1}.spm.stats.fmri_spec.sess.cond(cond).pmod     = struct('name',{},'param',{},'poly',{});
            matlabbatch{1}.spm.stats.fmri_spec.sess.cond(cond).orth     = 1;
        end
        % Model estimation
        matlabbatch{2}.spm.stats.fmri_est.spmmat           = {fullfile(glm_dir,'SPM.mat')};
        matlabbatch{2}.spm.stats.fmri_est.write_residuals  = 0;
        matlabbatch{2}.spm.stats.fmri_est.method.Classical = 1;
        % Contrasts
        matlabbatch{3}.spm.stats.con.spmmat = {fullfile(glm_dir,'SPM.mat')};
        matlabbatch{3}.spm.stats.con.consess{1}.tcon.name    = 'MotorTask > Rest';
        matlabbatch{3}.spm.stats.con.consess{1}.tcon.weights = ones(1,n_conds)/n_conds;
        matlabbatch{3}.spm.stats.con.consess{1}.tcon.sessrep = 'none';
        matlabbatch{3}.spm.stats.con.consess{2}.tcon.name    = 'RightHand > Rest';
        matlabbatch{3}.spm.stats.con.consess{2}.tcon.weights = [1 0 0];
        matlabbatch{3}.spm.stats.con.consess{2}.tcon.sessrep = 'none';
        matlabbatch{3}.spm.stats.con.consess{3}.tcon.name    = 'LeftHand > Rest';
        matlabbatch{3}.spm.stats.con.consess{3}.tcon.weights = [0 1 0];
        matlabbatch{3}.spm.stats.con.consess{3}.tcon.sessrep = 'none';
        matlabbatch{3}.spm.stats.con.consess{4}.tcon.name    = 'Bimanual > Rest';
        matlabbatch{3}.spm.stats.con.consess{4}.tcon.weights = [0 0 1];
        matlabbatch{3}.spm.stats.con.consess{4}.tcon.sessrep = 'none';
        matlabbatch{3}.spm.stats.con.delete = 0;
        try
            spm_jobman('run', matlabbatch);
            fprintf('    [OK] First-level GLM + contrasts: %s\n', subj_id);
        catch ME
            fprintf('    [ERROR] %s: %s\n', subj_id, ME.message);
        end
    end % subjects
end % groups
%% ===== SECTION 2: ROI SPHERICAL MASK CONSTRUCTION ======================
fprintf('\n--- SECTION 2: ROI Mask Construction ---\n');
ref_func = spm_select('FPList', fullfile(HC_dir, HC_subjects{1}, 'func'), '^swar.*\.nii$');
if isempty(ref_func)
    error('Reference functional file not found. Check data paths.');
end
Vref_all = spm_vol(ref_func);
Vref     = Vref_all(1);
dims_ref = Vref.dim;
M_ref    = Vref.mat;
[Xg, Yg, Zg] = ndgrid(1:dims_ref(1), 1:dims_ref(2), 1:dims_ref(3));
vox_coords_h = [Xg(:), Yg(:), Zg(:), ones(numel(Xg),1)]';
mni_coords   = M_ref * vox_coords_h;
mni_xyz      = mni_coords(1:3,:)';
n_vox_total  = size(mni_xyz, 1);
ROI_masks    = false(n_vox_total, n_ROIs);
ROI_n_voxels = zeros(n_ROIs, 1);
fprintf('  Building %d ROI sphere masks (radius=%dmm):\n', n_ROIs, ROI_radius);
for roi = 1:n_ROIs
    center = ROI_coords_MNI(roi,:);
    dists  = sqrt(sum((mni_xyz - center).^2, 2));
    ROI_masks(:, roi) = dists <= ROI_radius;
    ROI_n_voxels(roi) = sum(ROI_masks(:,roi));
    fprintf('  ROI %02d %-25s: %4d voxels at [%+4d %+4d %+4d]\n', ...
        roi, ROI_labels{roi}, ROI_n_voxels(roi), center(1), center(2), center(3));
    roi_vol = zeros(dims_ref, 'uint8');
    roi_vol(ROI_masks(:,roi)) = 1;
    Vmask         = Vref;
    Vmask.fname   = fullfile(results_dir, 'ROI_masks', sprintf('ROI_%02d_%s.nii', roi, ROI_labels{roi}));
    Vmask.dt      = [spm_type('uint8') 0];
    Vmask.n       = [1 1];
    Vmask.descrip = sprintf('ROI mask: %s', ROI_labels{roi});
    spm_write_vol(Vmask, roi_vol);
end
save(fullfile(results_dir, 'ROI_masks', 'all_ROI_masks.mat'), ...
    'ROI_masks', 'ROI_labels', 'ROI_coords_MNI', 'ROI_n_voxels', 'ROI_radius');
fprintf('[OK] ROI masks saved.\n');
%% ===== SECTION 3: ROI TIME SERIES + gPPI CONNECTIVITY ==================
% BUG FIX #2: Using ORIGINAL preprocessed data, NOT residuals
% BUG FIX #3: Added intercept to gPPI regression
% BUG FIX #7: Adjusted bandpass filter for task fMRI (0.008-0.15 Hz)
fprintf('\n--- SECTION 3: ROI Time Series Extraction & gPPI ---\n');
gPPI_FC_HCG = zeros(n_ROIs, n_ROIs, n_subjects, 'single');
gPPI_FC_GPG = zeros(n_ROIs, n_ROIs, n_subjects, 'single');
for g = 1:2
    gname     = group_info(g).name;
    gdir      = group_info(g).dir;
    subj_list = group_info(g).subjs;
    fprintf('\n[GROUP: %s]\n', gname);
    for s = 1:n_subjects
        subj_id  = subj_list{s};
        subj_dir = fullfile(gdir, subj_id);
        func_dir = fullfile(subj_dir, 'func');
        glm_dir  = fullfile(results_dir, 'GLM_firstlevel', gname, subj_id);
        ts_dir   = fullfile(results_dir, 'ROI_timeseries', gname);
        fprintf('  ROI extraction: %s\n', subj_id);
        % ==================================================================
        % BUG FIX #2: Use ORIGINAL preprocessed functional data
        % NOT residuals (Res_*.nii) - residuals have task variance removed
        % ==================================================================
        func_files = spm_select('ExtFPList', func_dir, '^swar.*\.nii$', 1:n_vols_task);
        if isempty(func_files)
            warning('  [WARN] No functional files for %s. Skipping.', subj_id);
            continue;
        end
        V_func = spm_vol(func_files);
        n_t    = length(V_func);
        func4D = zeros([dims_ref, n_t], 'single');
        for t = 1:n_t
            func4D(:,:,:,t) = single(spm_read_vols(V_func(t)));
        end
        func2D = reshape(func4D, [], n_t);
        % ==================================================================
        % BUG FIX #7: Bandpass filter adjusted for task fMRI
        % Changed from 0.01-0.08 Hz to 0.008-0.15 Hz to preserve task signal
        % ==================================================================
        fs_local = 1/TR;
        Wn_bp = [0.008 0.15] / (fs_local/2);
        if Wn_bp(2) >= 1, Wn_bp(2) = 0.99; end
        [b_bp, a_bp] = butter(3, Wn_bp, 'bandpass');
        % --- SNR-weighted ROI time series ---
        ROI_TS = zeros(n_ROIs, n_t, 'single');
        for roi = 1:n_ROIs
            roi_vox_in = find(ROI_masks(:, roi));
            if isempty(roi_vox_in)
                warning('  [WARN] Empty ROI %d (%s)', roi, ROI_labels{roi});
                continue;
            end
            roi_data = func2D(roi_vox_in, :);
            % Drop low-variance voxels
            roi_var   = var(roi_data, [], 2);
            valid_vox = roi_var > prctile(roi_var, 10);
            roi_data  = roi_data(valid_vox, :);
            if isempty(roi_data)
                warning('  [WARN] All voxels invalid in ROI %d', roi);
                continue;
            end
            snr_w   = mean(abs(roi_data),2) ./ (std(roi_data,[],2) + eps);
            snr_w   = snr_w / (sum(snr_w) + eps);
            ts_mean = snr_w' * roi_data;
            ts_mean = ts_mean - mean(ts_mean);
            ROI_TS(roi,:) = single(filtfilt(b_bp, a_bp, double(ts_mean)));
        end
        save(fullfile(ts_dir, sprintf('ROI_TS_%s.mat', subj_id)), 'ROI_TS', 'ROI_labels', 'n_t', 'TR');
        % --- gPPI connectivity matrix ---
        spm_mat_file = fullfile(glm_dir, 'SPM.mat');
        FC_matrix    = zeros(n_ROIs, n_ROIs, 'single');
        if exist(spm_mat_file, 'file')
            load(spm_mat_file, 'SPM');
            X_design = SPM.xX.X;
            X_task   = X_design(:, 1:n_conds);
            hrf = spm_hrf(TR);
            for roi_seed = 1:n_ROIs
                ts_seed   = double(ROI_TS(roi_seed,:))';
                ts_seed   = ts_seed - mean(ts_seed);
                ts_neural = deconvolve_hrf(ts_seed, hrf, n_t);
                % PPI regressors
                PPI_terms = zeros(n_t, n_conds);
                for cond = 1:n_conds
                    if isfield(SPM,'Sess') && length(SPM.Sess) >= 1 && cond <= length(SPM.Sess(1).U)
                        cond_data = SPM.Sess(1).U(cond);
                        task_box  = make_boxcar(cond_data.ons, cond_data.dur, n_t, TR);
                    else
                        task_box = X_task(:, cond);
                    end
                    ppi_raw  = ts_neural .* task_box;
                    ppi_conv = conv(ppi_raw, hrf);
                    PPI_terms(:,cond) = ppi_conv(1:n_t);
                end
                % ==============================================================
                % BUG FIX #3: gPPI design WITH INTERCEPT
                % Original: X_gPPI = [ts_seed, X_task, PPI_terms]
                % Fixed:    X_gPPI = [ones(n_t,1), ts_seed, X_task, PPI_terms]
                % ==============================================================
                X_gPPI = [ones(n_t, 1), ts_seed, X_task, PPI_terms];
                X_gPPI(:, 2:end) = X_gPPI(:, 2:end) - mean(X_gPPI(:, 2:end));
                for roi_target = 1:n_ROIs
                    if roi_target == roi_seed
                        continue;
                    end
                    ts_target = double(ROI_TS(roi_target,:))';
                    ts_target = ts_target - mean(ts_target);
                    beta_gPPI = (X_gPPI' * X_gPPI) \ (X_gPPI' * ts_target);
                    % PPI betas: intercept(1) + seed(1) + task(n_conds) + PPI(n_conds)
                    ppi_col_start = 2 + n_conds + 1;
                    ppi_col_end   = 2 + n_conds + n_conds;
                    gPPI_beta = mean(beta_gPPI(ppi_col_start:ppi_col_end));
                    r_approx = max(min(tanh(gPPI_beta), 0.9999), -0.9999);
                    FC_matrix(roi_seed, roi_target) = single(atanh(r_approx));
                end
            end
        else
            warning('  [WARN] SPM.mat not found. Using Pearson correlation.');
            FC_raw = corr(double(ROI_TS'));
            FC_raw(eye(n_ROIs)==1) = 0;
            FC_matrix = single(atanh(max(min(FC_raw, 0.9999), -0.9999)));
        end
        % Symmetrize
        FC_matrix = (FC_matrix + FC_matrix') / 2;
        FC_matrix(eye(n_ROIs)==1) = 0;
        if g == 1
            gPPI_FC_HCG(:,:,s) = FC_matrix;
        else
            gPPI_FC_GPG(:,:,s) = FC_matrix;
        end
        fc_dir = fullfile(results_dir, 'gPPI_matrices', gname);
        save(fullfile(fc_dir, sprintf('gPPI_FC_%s.mat', subj_id)), 'FC_matrix', 'ROI_labels', 'n_ROIs');
        mean_FC = mean(abs(FC_matrix(triu(true(n_ROIs),1))));
        fprintf('    [OK] %s | Mean |FC| = %.4f\n', subj_id, mean_FC);
        clear func4D func2D;
    end % subjects
end % groups
save(fullfile(results_dir, 'gPPI_matrices', 'gPPI_FC_all.mat'), ...
    'gPPI_FC_HCG', 'gPPI_FC_GPG', 'ROI_labels', 'n_ROIs', 'ROI_coords_MNI');
fprintf('\n[OK] ROI time series extraction and gPPI computation complete.\n');
%% ===== SECTION 4: STATISTICAL ANALYSIS =================================
% BUG FIX #4: FDR function now properly uses q threshold
fprintf('\n--- SECTION 4: Statistical Analysis ---\n');
n_pairs   = n_ROIs * (n_ROIs - 1) / 2;
upper_idx = find(triu(ones(n_ROIs), 1));
% --- Within-group statistics ---
stats_within = struct();
for g = 1:2
    gname = group_info(g).name;
    if g == 1, FC_group = gPPI_FC_HCG; else, FC_group = gPPI_FC_GPG; end
    t_mat = zeros(n_ROIs, n_ROIs);
    p_mat = ones(n_ROIs, n_ROIs);
    F_mat = zeros(n_ROIs, n_ROIs);
    for i = 1:n_ROIs
        for j = i+1:n_ROIs
            vals = squeeze(FC_group(i,j,:));
            [~, p, ~, tstat] = ttest(vals);
            t_val = tstat.tstat;
            t_mat(i,j) = t_val; t_mat(j,i) = t_val;
            p_mat(i,j) = p;     p_mat(j,i) = p;
            F_mat(i,j) = t_val^2; F_mat(j,i) = t_val^2;
        end
    end
    % ==================================================================
    % BUG FIX #4: Proper FDR correction using q threshold
    % ==================================================================
    [p_fdr_vec, sig_vec] = fdr_bh(p_mat(upper_idx), FDR_thresh);
    p_fdr = ones(n_ROIs, n_ROIs);
    p_fdr(upper_idx) = p_fdr_vec;
    p_fdr = min(p_fdr, p_fdr');
    stats_within.(gname).t_mat    = t_mat;
    stats_within.(gname).F_mat    = F_mat;
    stats_within.(gname).p_mat    = p_mat;
    stats_within.(gname).p_fdr    = p_fdr;
    stats_within.(gname).sig_mask = p_fdr < FDR_thresh;
    n_sig = sum(stats_within.(gname).sig_mask(upper_idx));
    fprintf('  [%s] Significant connections (FDR<%.2f): %d / %d\n', gname, FDR_thresh, n_sig, n_pairs);
end
% --- Between-group (HCG vs GPG) ---
t_between = zeros(n_ROIs, n_ROIs);
p_between = ones(n_ROIs, n_ROIs);
d_between = zeros(n_ROIs, n_ROIs);
for i = 1:n_ROIs
    for j = i+1:n_ROIs
        hcg_vals = squeeze(gPPI_FC_HCG(i,j,:));
        gpg_vals = squeeze(gPPI_FC_GPG(i,j,:));
        [~, p, ~, tstat] = ttest2(hcg_vals, gpg_vals, 'Vartype','unequal');
        t_val = tstat.tstat;
        pooled_std = sqrt((var(hcg_vals) + var(gpg_vals))/2);
        d_val = (mean(hcg_vals) - mean(gpg_vals)) / (pooled_std + eps);
        t_between(i,j) = t_val; t_between(j,i) = t_val;
        p_between(i,j) = p;     p_between(j,i) = p;
        d_between(i,j) = d_val; d_between(j,i) = d_val;
    end
end
[p_fdr_bet_vec, ~] = fdr_bh(p_between(upper_idx), FDR_thresh);
p_fdr_between = ones(n_ROIs, n_ROIs);
p_fdr_between(upper_idx) = p_fdr_bet_vec;
p_fdr_between = min(p_fdr_between, p_fdr_between');
n_sig_between = sum(p_fdr_between(upper_idx) < FDR_thresh);
fprintf('  Between-group significant (FDR<%.2f): %d / %d\n', FDR_thresh, n_sig_between, n_pairs);
stats_results = struct(...
    'within',          stats_within, ...
    'between_t',       t_between, ...
    'between_p',       p_between, ...
    'between_p_fdr',   p_fdr_between, ...
    'between_cohen_d', d_between, ...
    'ROI_labels',      {ROI_labels}, ...
    'n_ROIs',          n_ROIs ...
);
save(fullfile(results_dir, 'tables', 'stats_results.mat'), 'stats_results');
%% ===== SECTION 5: SECOND-LEVEL SPM ANALYSIS ============================
fprintf('\n--- SECTION 5: Second-Level SPM Group Analysis ---\n');
HCG_con_files = {};
GPG_con_files = {};
for s = 1:n_subjects
    hc_con  = fullfile(results_dir, 'GLM_firstlevel', 'HCG', HC_subjects{s},  'con_0001.nii');
    gbm_con = fullfile(results_dir, 'GLM_firstlevel', 'GPG', GBM_subjects{s}, 'con_0001.nii');
    if exist(hc_con, 'file'),  HCG_con_files{end+1} = hc_con;  end
    if exist(gbm_con,'file'),  GPG_con_files{end+1} = gbm_con; end
end
fprintf('  HCG contrast images: %d\n', length(HCG_con_files));
fprintf('  GPG contrast images: %d\n', length(GPG_con_files));
% --- Within-group one-sample t-tests ---
for g = 1:2
    gname = group_info(g).name;
    if g == 1, con_files = HCG_con_files; else, con_files = GPG_con_files; end
    if length(con_files) < 5, continue; end
    sl_dir = fullfile(results_dir, 'second_level', sprintf('within_%s', gname));
    if ~exist(sl_dir, 'dir'), mkdir(sl_dir); end
    clear matlabbatch;
    matlabbatch{1}.spm.stats.factorial_design.dir = {sl_dir};
    matlabbatch{1}.spm.stats.factorial_design.des.t1.scans = con_files';
    matlabbatch{1}.spm.stats.factorial_design.cov = struct('c',{},'cname',{},'iCFI',{},'iCC',{});
    matlabbatch{1}.spm.stats.factorial_design.multi_cov = struct('files',{},'iCFI',{},'iCC',{});
    matlabbatch{1}.spm.stats.factorial_design.masking.tm.tm_none = 1;
    matlabbatch{1}.spm.stats.factorial_design.masking.im = 1;
    matlabbatch{1}.spm.stats.factorial_design.masking.em = {''};
    matlabbatch{1}.spm.stats.factorial_design.globalc.g_omit = 1;
    matlabbatch{1}.spm.stats.factorial_design.globalm.gmsca.gmsca_no = 1;
    matlabbatch{1}.spm.stats.factorial_design.globalm.glonorm = 1;
    matlabbatch{2}.spm.stats.fmri_est.spmmat           = {fullfile(sl_dir,'SPM.mat')};
    matlabbatch{2}.spm.stats.fmri_est.write_residuals  = 0;
    matlabbatch{2}.spm.stats.fmri_est.method.Classical = 1;
    matlabbatch{3}.spm.stats.con.spmmat = {fullfile(sl_dir,'SPM.mat')};
    matlabbatch{3}.spm.stats.con.consess{1}.tcon.name    = sprintf('%s: Motor>Rest', gname);
    matlabbatch{3}.spm.stats.con.consess{1}.tcon.weights = 1;
    matlabbatch{3}.spm.stats.con.consess{1}.tcon.sessrep = 'none';
    matlabbatch{3}.spm.stats.con.delete = 0;
    matlabbatch{4}.spm.stats.results.spmmat = {fullfile(sl_dir,'SPM.mat')};
    matlabbatch{4}.spm.stats.results.conspec(1).contrasts   = 1;
    matlabbatch{4}.spm.stats.results.conspec(1).threshdesc  = 'none';
    matlabbatch{4}.spm.stats.results.conspec(1).thresh      = vox_thresh_gPPI;
    matlabbatch{4}.spm.stats.results.conspec(1).extent      = 5;
    matlabbatch{4}.spm.stats.results.conspec(1).conjunction = 1;
    matlabbatch{4}.spm.stats.results.conspec(1).mask.none   = 1;
    matlabbatch{4}.spm.stats.results.units  = 1;
    matlabbatch{4}.spm.stats.results.export = {};
    try
        spm_jobman('run', matlabbatch);
        fprintf('  [OK] Within-group SPM: %s\n', gname);
    catch ME
        fprintf('  [ERROR] %s: %s\n', gname, ME.message);
    end
end
% --- Between-group two-sample t-test ---
sl_between_dir = fullfile(results_dir, 'second_level', 'between_HCG_vs_GPG');
if ~exist(sl_between_dir, 'dir'), mkdir(sl_between_dir); end
if length(HCG_con_files) >= 5 && length(GPG_con_files) >= 5
    clear matlabbatch;
    matlabbatch{1}.spm.stats.factorial_design.dir = {sl_between_dir};
    matlabbatch{1}.spm.stats.factorial_design.des.t2.scans1   = HCG_con_files';
    matlabbatch{1}.spm.stats.factorial_design.des.t2.scans2   = GPG_con_files';
    matlabbatch{1}.spm.stats.factorial_design.des.t2.dept     = 0;
    matlabbatch{1}.spm.stats.factorial_design.des.t2.variance = 1;
    matlabbatch{1}.spm.stats.factorial_design.des.t2.gmsca    = 0;
    matlabbatch{1}.spm.stats.factorial_design.des.t2.ancova   = 0;
    matlabbatch{1}.spm.stats.factorial_design.cov = struct('c',{},'cname',{},'iCFI',{},'iCC',{});
    matlabbatch{1}.spm.stats.factorial_design.multi_cov = struct('files',{},'iCFI',{},'iCC',{});
    matlabbatch{1}.spm.stats.factorial_design.masking.tm.tm_none = 1;
    matlabbatch{1}.spm.stats.factorial_design.masking.im = 1;
    matlabbatch{1}.spm.stats.factorial_design.masking.em = {''};
    matlabbatch{1}.spm.stats.factorial_design.globalc.g_omit = 1;
    matlabbatch{1}.spm.stats.factorial_design.globalm.gmsca.gmsca_no = 1;
    matlabbatch{1}.spm.stats.factorial_design.globalm.glonorm = 1;
    matlabbatch{2}.spm.stats.fmri_est.spmmat           = {fullfile(sl_between_dir,'SPM.mat')};
    matlabbatch{2}.spm.stats.fmri_est.write_residuals  = 0;
    matlabbatch{2}.spm.stats.fmri_est.method.Classical = 1;
    matlabbatch{3}.spm.stats.con.spmmat = {fullfile(sl_between_dir,'SPM.mat')};
    matlabbatch{3}.spm.stats.con.consess{1}.tcon.name    = 'HCG > GPG (Motor)';
    matlabbatch{3}.spm.stats.con.consess{1}.tcon.weights = [1 -1];
    matlabbatch{3}.spm.stats.con.consess{1}.tcon.sessrep = 'none';
    matlabbatch{3}.spm.stats.con.consess{2}.tcon.name    = 'GPG > HCG (Motor)';
    matlabbatch{3}.spm.stats.con.consess{2}.tcon.weights = [-1 1];
    matlabbatch{3}.spm.stats.con.consess{2}.tcon.sessrep = 'none';
    matlabbatch{3}.spm.stats.con.delete = 0;
    matlabbatch{4}.spm.stats.results.spmmat = {fullfile(sl_between_dir,'SPM.mat')};
    for c = 1:2
        matlabbatch{4}.spm.stats.results.conspec(c).contrasts   = c;
        matlabbatch{4}.spm.stats.results.conspec(c).threshdesc  = 'none';
        matlabbatch{4}.spm.stats.results.conspec(c).thresh      = vox_thresh_gPPI;
        matlabbatch{4}.spm.stats.results.conspec(c).extent      = 5;
        matlabbatch{4}.spm.stats.results.conspec(c).conjunction = 1;
        matlabbatch{4}.spm.stats.results.conspec(c).mask.none   = 1;
    end
    matlabbatch{4}.spm.stats.results.units  = 1;
    matlabbatch{4}.spm.stats.results.export = {};
    try
        spm_jobman('run', matlabbatch);
        fprintf('[OK] Between-group SPM analysis complete.\n');
    catch ME
        fprintf('[ERROR] Between-group SPM: %s\n', ME.message);
    end
end
%% ===== SECTION 6: SPLIT-HALF RELIABILITY ===============================
% BUG FIX #5: Correct ICC(2,1) formula from Shrout & Fleiss (1979)
fprintf('\n--- SECTION 6: Split-half Reliability ---\n');
odd_idx  = 1:2:n_subjects;
even_idx = 2:2:n_subjects;
icc_results = struct();
for g = 1:2
    gname = group_info(g).name;
    if g == 1, FC_group = gPPI_FC_HCG; else, FC_group = gPPI_FC_GPG; end
    FC_odd  = mean(FC_group(:,:, odd_idx),  3);
    FC_even = mean(FC_group(:,:, even_idx), 3);
    odd_vec  = FC_odd(upper_idx);
    even_vec = FC_even(upper_idx);
    icc_val = compute_ICC(odd_vec, even_vec);
    icc_results.(gname).icc       = icc_val;
    icc_results.(gname).r_pearson = corr(odd_vec, even_vec);
    criterion_met = (icc_val >= 0.50 && icc_val <= 0.80);
    fprintf('  [%s] Split-half ICC = %.2f | Pearson r = %.2f | In range [0.50-0.80]: %s\n', ...
        gname, icc_val, icc_results.(gname).r_pearson, yesno(criterion_met));
end
save(fullfile(results_dir, 'split_half', 'ICC_results.mat'), 'icc_results');
%% ===== SECTION 7: VISUALIZATION ========================================
% BUG FIX #6: Colormap applied per-axes to avoid overwriting
fprintf('\n--- SECTION 7: Visualization ---\n');
mean_FC_HCG = mean(gPPI_FC_HCG, 3);
mean_FC_GPG = mean(gPPI_FC_GPG, 3);
% ---- Figure 1: group connectivity matrices + difference ----
fig_mat = figure('Name','gPPI Connectivity Matrices','Color','white','Position',[50 50 1600 650]);
label_short = cellfun(@(x) strrep(x,'_',' '), ROI_labels,'UniformOutput',false);
network_boundaries = [2, 16, 22, 25, 27, 29, 31];
% ==================================================================
% BUG FIX #6: Apply colormap to SPECIFIC axes, not globally
% ==================================================================
ax1 = subplot(1,3,1);
FC_plot = mean_FC_HCG;
FC_plot_pos = FC_plot;
FC_plot_pos(FC_plot_pos < 0) = 0;
imagesc(FC_plot_pos, [0 0.8]);
colormap(ax1, hot);
colorbar;
xticks(1:n_ROIs); xticklabels(label_short); xtickangle(60);
yticks(1:n_ROIs); yticklabels(label_short);
ax1.FontSize = 7;
title('HCG (n=25) Task-state FC Matrix', 'FontWeight','bold','FontSize',11);
axis square;
hold on;
for nb = network_boundaries
    line([nb+0.5 nb+0.5], [0.5 n_ROIs+0.5], 'Color','white','LineWidth',1.5);
    line([0.5 n_ROIs+0.5], [nb+0.5 nb+0.5], 'Color','white','LineWidth',1.5);
end
hold off;
ax2 = subplot(1,3,2);
FC_plot = mean_FC_GPG;
FC_plot_pos = FC_plot;
FC_plot_pos(FC_plot_pos < 0) = 0;
imagesc(FC_plot_pos, [0 0.8]);
colormap(ax2, hot);
colorbar;
xticks(1:n_ROIs); xticklabels(label_short); xtickangle(60);
yticks(1:n_ROIs); yticklabels(label_short);
ax2.FontSize = 7;
title('GPG (n=25) Task-state FC Matrix', 'FontWeight','bold','FontSize',11);
axis square;
hold on;
for nb = network_boundaries
    line([nb+0.5 nb+0.5], [0.5 n_ROIs+0.5], 'Color','white','LineWidth',1.5);
    line([0.5 n_ROIs+0.5], [nb+0.5 nb+0.5], 'Color','white','LineWidth',1.5);
end
hold off;
ax3 = subplot(1,3,3);
FC_diff = mean_FC_HCG - mean_FC_GPG;
imagesc(FC_diff, [-0.5 0.5]);
colormap(ax3, redblue_cm(256));
colorbar;
xticks(1:n_ROIs); xticklabels(label_short); xtickangle(60);
yticks(1:n_ROIs); yticklabels(label_short);
ax3.FontSize = 7;
title('Difference: HCG - GPG', 'FontWeight','bold','FontSize',11);
axis square;
sgtitle('ROI-to-ROI Task-Modulated Connectivity (gPPI): Motor Task', 'FontSize',13,'FontWeight','bold');
saveas(fig_mat, fullfile(results_dir,'figures','gPPI_FC_matrices.png'),'png');
% ---- Figure 2: key connection boxplots ----
key_connections = {
    'SensoriMotor_Lat_R',  'SensoriMotor_Lat_L',  'SMN Lateral (R-L)';
    'Caudate_L',           'Caudate_R',           'Caudate (L-R)';
    'FrontoPar_PPC_L',     'FrontoPar_PPC_R',     'FPN PPC (L-R)';
    'Putamen_L',           'Putamen_R',           'Putamen (L-R)';
    'Thalamus_L',          'Thalamus_R',          'Thalamus (L-R)';
    'Cereb8_L',            'Cereb7_L',            'Cereb8-7 (L)';
};
n_key = size(key_connections,1);
fig_box = figure('Name','Key Connections','Color','white','Position',[50 50 1400 700]);
for kc = 1:n_key
    roi1_name  = key_connections{kc,1};
    roi2_name  = key_connections{kc,2};
    conn_title = key_connections{kc,3};
    roi1_idx = find(strcmp(ROI_labels, roi1_name));
    roi2_idx = find(strcmp(ROI_labels, roi2_name));
    if isempty(roi1_idx) || isempty(roi2_idx)
        fprintf('  [WARN] ROI not found: %s or %s\n', roi1_name, roi2_name);
        continue;
    end
    hcg_vals = squeeze(gPPI_FC_HCG(roi1_idx, roi2_idx, :));
    gpg_vals = squeeze(gPPI_FC_GPG(roi1_idx, roi2_idx, :));
    [~, p_kc, ~, t_kc] = ttest2(hcg_vals, gpg_vals, 'Vartype','unequal');
    subplot(2, ceil(n_key/2), kc);
    data_all  = [hcg_vals; gpg_vals];
    group_vec = [ones(n_subjects,1); 2*ones(n_subjects,1)];
    boxplot(data_all, group_vec, 'Labels',{'HCG','GPG'}, 'Colors','rb','MedianStyle','line','OutlierSize',4);
    hold on;
    jitter_amt = 0.12;
    scatter(1 + jitter_amt*randn(n_subjects,1), hcg_vals, 25, [0.2 0.4 0.8], 'filled', 'MarkerFaceAlpha', 0.6);
    scatter(2 + jitter_amt*randn(n_subjects,1), gpg_vals, 25, [0.8 0.2 0.2], 'filled', 'MarkerFaceAlpha', 0.6);
    y_max = max([hcg_vals; gpg_vals]) * 1.1;
    if p_kc < 0.001,    sig_str = '***';
    elseif p_kc < 0.01, sig_str = '**';
    elseif p_kc < 0.05, sig_str = '*';
    else,               sig_str = 'n.s.'; end
    text(1.5, y_max, sig_str, 'HorizontalAlignment','center', 'FontSize', 14, 'FontWeight','bold');
    ylabel('FC (Fisher z)', 'FontSize', 9);
    title(sprintf('%s\nt=%.2f, p=%.3f', conn_title, t_kc.tstat, p_kc), 'FontSize', 9, 'FontWeight','bold');
    grid on; hold off;
end
sgtitle('Key ROI-to-ROI gPPI Connections: HCG vs GPG', 'FontSize',12,'FontWeight','bold');
saveas(fig_box, fullfile(results_dir,'figures','KeyConnections_boxplot.png'),'png');
%% ===== SECTION 8: STATISTICAL SUMMARY TABLES ===========================
fprintf('\n--- SECTION 8: Statistical Summary Tables ---\n');
% Print formatted results table in exact format requested
print_results_table(stats_within, ROI_labels, ROI_network, n_ROIs, FDR_thresh, results_dir);
% --- Between-group differences ---
fprintf('\n=== Between-group differences (HCG vs GPG, FDR<%.2f) ===\n', FDR_thresh);
fprintf('%-40s %-10s %-10s %-10s\n', 'Connection', 't', 'p-FDR', 'Cohen''s d');
fprintf('%s\n', repmat('-',1,75));
[sig_i, sig_j] = find(p_fdr_between < FDR_thresh & triu(ones(n_ROIs),1));
for k = 1:length(sig_i)
    i = sig_i(k); j = sig_j(k);
    conn_str = sprintf('%s <-> %s', ROI_labels{i}, ROI_labels{j});
    fprintf('%-40s %-10.3f %-10.4f %-10.3f\n', conn_str(1:min(40,end)), t_between(i,j), p_fdr_between(i,j), d_between(i,j));
end
fprintf('\n=== Quality Control Summary ===\n');
fprintf('Split-half ICC (HCG): %.2f (benchmark: 0.50-0.80)\n', icc_results.HCG.icc);
fprintf('Split-half ICC (GPG): %.2f (benchmark: 0.50-0.80)\n', icc_results.GPG.icc);
fprintf('\n============================================================\n');
fprintf(' ROI-to-ROI gPPI Pipeline COMPLETE\n');
fprintf(' Results: %s\n', results_dir);
fprintf(' ROIs: %d | Subjects: %d HCG + %d GPG\n', n_ROIs, n_subjects, n_subjects);
fprintf('============================================================\n');
%% ===== LOCAL HELPER FUNCTIONS ==========================================
function behav = create_placeholder_behavior(gname, n_blocks, n_conds)
behav.successful_taps = zeros(n_conds, n_blocks);
behav.CV_percent      = zeros(n_conds, n_blocks);
behav.missed_cues     = zeros(n_conds, n_blocks);
for cond = 1:n_conds
    for blk = 1:n_blocks
        if strcmp(gname, 'HCG')
            behav.successful_taps(cond, blk) = normrnd(56.1, 3.4);
            behav.CV_percent(cond, blk)      = normrnd(5.9,  3.2);
            behav.missed_cues(cond, blk)     = normrnd(3.9,  3.4);
        else
            behav.successful_taps(cond, blk) = normrnd(47.2, 11.8);
            behav.CV_percent(cond, blk)      = normrnd(18.6,  9.8);
            behav.missed_cues(cond, blk)     = normrnd(12.8, 11.8);
        end
    end
end
end
function R_behav = build_behavioral_regressors(behav, n_t, TR, n_blocks_per_cond, n_conds, block_dur, rest_dur, n_blocks_total)
R_behav = zeros(n_t, 3);
t_axis = (1:n_t) * TR;
for blk = 1:n_blocks_total
    cond = mod(blk-1, n_conds) + 1;
    blk_in_cond = floor((blk-1) / n_conds) + 1;
    
    blk_start = rest_dur + (blk-1) * (block_dur + rest_dur);
    blk_end   = blk_start + block_dur;
    in_block = t_axis >= blk_start & t_axis < blk_end;
    if any(in_block) && isfield(behav,'successful_taps')
        if blk_in_cond <= size(behav.successful_taps, 2)
            R_behav(in_block,1) = behav.successful_taps(cond, blk_in_cond);
            R_behav(in_block,2) = behav.CV_percent(cond, blk_in_cond);
            R_behav(in_block,3) = behav.missed_cues(cond, blk_in_cond);
        end
    end
end
R_behav = R_behav - mean(R_behav);
end
function regressors = extract_aCompCor_task(tissue_file, data4D, dims, n_t, n_comps, Vref)
regressors = zeros(n_t, n_comps);
if isempty(tissue_file)
    warning('[aCompCor] Tissue file not found.');
    return;
end
Vtissue = spm_vol(tissue_file);
Ytissue = spm_read_vols(Vtissue);
if ~isequal(size(Ytissue), dims)
    [xx, yy, zz] = ndgrid(1:dims(1), 1:dims(2), 1:dims(3));
    vox_world  = Vref.mat * [xx(:), yy(:), zz(:), ones(numel(xx),1)]';
    vox_tissue = Vtissue.mat \ vox_world;
    Ytissue_rs = interp3(double(Ytissue), vox_tissue(2,:), vox_tissue(1,:), vox_tissue(3,:), 'nearest', 0);
    Ytissue    = reshape(Ytissue_rs, dims);
end
tissue_mask    = Ytissue > 0.99;
vox_tissue_idx = find(tissue_mask);
if length(vox_tissue_idx) < n_comps
    warning('[aCompCor] Too few tissue voxels.');
    return;
end
data2D_tissue = reshape(data4D, [], n_t);
tissue_ts     = data2D_tissue(vox_tissue_idx, :);
tissue_ts = tissue_ts - mean(tissue_ts, 2);
[U_pca, ~, ~] = svd(tissue_ts', 'econ');
n_use = min(n_comps, size(U_pca,2));
regressors(:, 1:n_use) = U_pca(:, 1:n_use);
end
function ts_neural = deconvolve_hrf(ts_bold, hrf, n_t)
HRF_F = fft(hrf, n_t);
TS_F  = fft(ts_bold);
lambda = 0.01 * max(abs(HRF_F).^2);
ts_neural = real(ifft(TS_F .* conj(HRF_F) ./ (abs(HRF_F).^2 + lambda)));
end
function boxcar = make_boxcar(onsets, durations, n_t, TR)
if numel(durations) == 1 && numel(onsets) > 1
    durations = repmat(durations, size(onsets));
end
boxcar = zeros(n_t, 1);
for o = 1:length(onsets)
    t_start = max(1, round(onsets(o)/TR) + 1);
    t_end   = min(n_t, round((onsets(o) + durations(o))/TR));
    boxcar(t_start:t_end) = 1;
end
end
function [p_fdr, h] = fdr_bh(p_vals, q)
%FDR_BH  Benjamini-Hochberg FDR correction (FIXED: uses q threshold)
m = length(p_vals);
[p_sorted, sort_idx] = sort(p_vals(:));
threshold = (1:m)' / m * q;
below_thresh = p_sorted <= threshold;
if any(below_thresh)
    max_k = find(below_thresh, 1, 'last');
    crit_p = p_sorted(max_k);
else
    crit_p = 0;
end
p_adj = min(1, p_sorted .* m ./ (1:m)');
for k = m-1:-1:1
    p_adj(k) = min(p_adj(k), p_adj(k+1));
end
p_fdr = zeros(size(p_vals));
p_fdr(sort_idx) = p_adj;
h = p_vals <= crit_p;
end
function icc = compute_ICC(x, y)
%COMPUTE_ICC  ICC(2,1) using Shrout & Fleiss (1979) formula (FIXED)
n = length(x);
k = 2;
dat = [x(:), y(:)];
grand_mean = mean(dat(:));
row_means = mean(dat, 2);
col_means = mean(dat, 1);
SS_rows  = k * sum((row_means - grand_mean).^2);
SS_cols  = n * sum((col_means - grand_mean).^2);
SS_total = sum((dat(:) - grand_mean).^2);
SS_error = SS_total - SS_rows - SS_cols;
MS_R = SS_rows / (n - 1);
MS_C = SS_cols / (k - 1);
MS_E = SS_error / ((n - 1) * (k - 1));
icc = (MS_R - MS_E) / (MS_R + (k-1)*MS_E + k*(MS_C - MS_E)/n);
icc = max(-1, min(1, icc));
end
function cmap = redblue_cm(n)
half = floor(n/2);
r = [linspace(0,1,half), ones(1,n-half)];
g = [linspace(0,1,half), linspace(1,0,n-half)];
b = [ones(1,half), linspace(1,0,n-half)];
cmap = [r',g',b'];
end
function str = yesno(val)
if val, str = 'Yes'; else, str = 'No'; end
end
function str = check_mark(val)
if val, str = char(10003); else, str = ''; end  % Unicode checkmark
end
function print_results_table(stats_within, ROI_labels, ROI_network, n_ROIs, FDR_thresh, results_dir)
%PRINT_RESULTS_TABLE  Print and save results in exact requested format
% Open file for writing
fid = fopen(fullfile(results_dir, 'tables', 'ROI_to_ROI_gPPI_Statistics.txt'), 'w');
% Header
header = sprintf('Brain Region Category\tConnection\tGPG F-statistic\tGPG p-FDR < 0.05\tHCG F-statistic\tHCG p-FDR < 0.05\tPresent in');
fprintf('\n%s\n', header);
fprintf(fid, '%s\n', header);
% Define network groups and their ROI pairs
network_configs = {
    'OCCIPITAL POLE', {
        {'OccipPole_R', 'OccipPole_L', 'OP (R <-> L)'}
    };
    'CEREBELLUM', {
        {'Cereb8_L', 'Cereb7_L', 'Cereb8 (L) <-> Cereb7 (L)'}
        {'Cereb3_R', 'Cereb3_L', 'Cereb3 (R <-> L)'}
        {'Cereb2_L', 'Cereb1_L', 'Cereb2 (L) <-> Cereb1 (L)'}
        {'Cereb10_L', 'Cereb10_R', 'Cereb10 (L <-> R)'}
        {'Cereb8_L', 'Cereb8_R', 'Cereb8 (L <-> R)'}
    };
    'SUBCORTICAL NUCLEI', {
        {'Caudate_R', 'Caudate_L', 'Caudate (R <-> L)'}
        {'Putamen_L', 'Putamen_R', 'Putamen (L <-> R)'}
        {'Thalamus_R', 'Thalamus_L', 'Thalamus (R <-> L)'}
    };
    'SENSORIMOTOR NETWORK', {
        {'SensoriMotor_Lat_R', 'SensoriMotor_Lat_L', 'SensoriMotor.Lateral (R <-> L)'}
    };
    'FRONTOPARIETAL NETWORK', {
        {'FrontoPar_PPC_R', 'FrontoPar_PPC_L', 'FrontoParietal.PPC (R <-> L)'}
    };
};
for net_idx = 1:size(network_configs, 1)
    net_name = network_configs{net_idx, 1};
    net_pairs = network_configs{net_idx, 2};
    
    % Print network header
    fprintf('%s\n', net_name);
    fprintf(fid, '%s\t\t\t\t\t\t\n', net_name);
    
    % Calculate cluster-level statistics
    gpg_cluster_F = [];
    hcg_cluster_F = [];
    gpg_cluster_sig = false;
    hcg_cluster_sig = false;
    
    for p = 1:length(net_pairs)
        pair = net_pairs{p};
        roi1 = find(strcmp(ROI_labels, pair{1}));
        roi2 = find(strcmp(ROI_labels, pair{2}));
        
        if isempty(roi1) || isempty(roi2), continue; end
        
        gpg_sig = stats_within.GPG.p_fdr(roi1, roi2) < FDR_thresh;
        hcg_sig = stats_within.HCG.p_fdr(roi1, roi2) < FDR_thresh;
        
        if gpg_sig
            gpg_cluster_F(end+1) = stats_within.GPG.F_mat(roi1, roi2);
            gpg_cluster_sig = true;
        end
        if hcg_sig
            hcg_cluster_F(end+1) = stats_within.HCG.F_mat(roi1, roi2);
            hcg_cluster_sig = true;
        end
    end
    
    % Print cluster-level row
    if gpg_cluster_sig || hcg_cluster_sig
        if gpg_cluster_sig && hcg_cluster_sig
            present = 'Both';
        elseif gpg_cluster_sig
            present = 'GPG only';
        else
            present = 'HCG only';
        end
        
        gpg_F_str = ''; hcg_F_str = '';
        gpg_sig_str = ''; hcg_sig_str = '';
        
        if ~isempty(gpg_cluster_F)
            gpg_F_str = sprintf('%.2f', max(gpg_cluster_F));
            gpg_sig_str = check_mark(true);
        end
        if ~isempty(hcg_cluster_F)
            hcg_F_str = sprintf('%.2f', max(hcg_cluster_F));
            hcg_sig_str = check_mark(true);
        end
        
        line_str = sprintf('Cluster-level\t\t%s\t%s\t%s\t%s\t%s', ...
            gpg_F_str, gpg_sig_str, hcg_F_str, hcg_sig_str, present);
        fprintf('%s\n', line_str);
        fprintf(fid, '%s\n', line_str);
    end
    
    % Print individual connections
    for p = 1:length(net_pairs)
        pair = net_pairs{p};
        roi1 = find(strcmp(ROI_labels, pair{1}));
        roi2 = find(strcmp(ROI_labels, pair{2}));
        conn_name = pair{3};
        
        if isempty(roi1) || isempty(roi2), continue; end
        
        gpg_F = stats_within.GPG.F_mat(roi1, roi2);
        hcg_F = stats_within.HCG.F_mat(roi1, roi2);
        gpg_sig = stats_within.GPG.p_fdr(roi1, roi2) < FDR_thresh;
        hcg_sig = stats_within.HCG.p_fdr(roi1, roi2) < FDR_thresh;
        
        if ~gpg_sig && ~hcg_sig, continue; end
        
        if gpg_sig && hcg_sig
            present = 'Both';
        elseif gpg_sig
            present = 'GPG only';
        else
            present = 'HCG only';
        end
        
        gpg_F_str = ''; hcg_F_str = '';
        gpg_sig_str = ''; hcg_sig_str = '';
        
        if gpg_sig
            gpg_F_str = sprintf('%.2f', gpg_F);
            gpg_sig_str = check_mark(true);
        end
        if hcg_sig
            hcg_F_str = sprintf('%.2f', hcg_F);
            hcg_sig_str = check_mark(true);
        end
        
        line_str = sprintf('\t%s\t%s\t%s\t%s\t%s\t%s', ...
            conn_name, gpg_F_str, gpg_sig_str, hcg_F_str, hcg_sig_str, present);
        fprintf('%s\n', line_str);
        fprintf(fid, '%s\n', line_str);
    end
end
fclose(fid);
fprintf('\n[OK] Results table saved to: %s\n', fullfile(results_dir, 'tables', 'ROI_to_ROI_gPPI_Statistics.txt'));
end
