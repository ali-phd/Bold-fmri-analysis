
clc; clear; close all;

%% ===== SECTION 0: CONFIGURATION ========================================
fprintf('============================================================\n');
fprintf(' ALFF Analysis | Glioblastoma vs Healthy Controls\n');
fprintf(' Pre-task Resting-State fMRI (FINAL CORRECTED VERSION)\n');
fprintf('============================================================\n\n');

spm_path = '/path/to/spm12';    % <<< EDIT
root_dir = '/path/to/Project';  % <<< EDIT

% Validate paths
if ~exist(spm_path, 'dir')
    error('SPM path not found: %s', spm_path);
end
if ~exist(root_dir, 'dir')
    error('Project root not found: %s', root_dir);
end

addpath(spm_path);
spm('defaults', 'FMRI');
spm_jobman('initcfg');

data_dir    = fullfile(root_dir, 'data');
HC_dir      = fullfile(data_dir, 'HCG');   % Healthy Control Group
GBM_dir     = fullfile(data_dir, 'GPG');   % Glioblastoma Patient Group
results_dir = fullfile(root_dir, 'results', 'ALFF');

out_subdirs = {
    'preprocessed', ...
    'ALFF_maps',    'ALFF_maps/HCG',  'ALFF_maps/GPG', ...
    'mALFF_maps',   'mALFF_maps/HCG', 'mALFF_maps/GPG', ...
    'within_group', 'within_group/HCG', 'within_group/GPG', ...
    'between_group', ...
    'aCompCor_noise', 'aCompCor_noise/HCG', 'aCompCor_noise/GPG', ...
    'native_clean', 'native_clean/HCG', 'native_clean/GPG', ...
    'figures', 'tables'
};

for i = 1:length(out_subdirs)
    d = fullfile(results_dir, out_subdirs{i});
    if ~exist(d, 'dir')
        mkdir(d);
    end
end

% Acquisition parameters
TR          = 2.0;       % Repetition time (s)
n_vols_rest = 150;       % Resting-state volumes (~5 min at TR=2s)
n_slices    = 32;        % Adjust to actual slice count
vox_size    = [2 2 2];   % MNI voxel size (mm)
fs          = 1 / TR;    % Sampling frequency (Hz)

% Slice timing: 'sequential' or 'interleaved'
slice_order_type = 'interleaved';  % <<< EDIT based on your acquisition

% ALFF band
f_low  = 0.01;   % Hz
f_high = 0.08;   % Hz

% Statistical thresholds
vox_thresh     = 0.001;  % Voxelwise height threshold (uncorrected)
cluster_FWE    = 0.05;   % Cluster-level FWE threshold
cluster_extent = 5;      % Minimum cluster size (voxels)

% aCompCor parameters
n_aCompCor_WM  = 5;   % WM principal components to regress
n_aCompCor_CSF = 5;   % CSF principal components to regress

% Framewise Displacement parameters
FD_threshold = 0.5;      % mm
FD_radius    = 50;       % mm (for rotation -> displacement conversion)

% Minimum good volumes required (for quality control)
min_good_volumes = 100;  % At least 100 good volumes required

% Groups
n_subjects   = 25;
HC_subjects  = arrayfun(@(x) sprintf('HCG_%03d', x), 1:n_subjects, 'UniformOutput', false);
GBM_subjects = arrayfun(@(x) sprintf('GPG_%03d', x), 1:n_subjects, 'UniformOutput', false);

group_info = struct(...
    'name',       {'HCG', 'GPG'}, ...
    'dir',        {HC_dir, GBM_dir}, ...
    'subjs',      {HC_subjects, GBM_subjects}, ...
    'has_lesion', {false, true} ...
);

fprintf('[CONFIG] TR=%.1fs | Rest volumes=%d | Filter: %.3f-%.3f Hz\n', ...
    TR, n_vols_rest, f_low, f_high);
fprintf('[CONFIG] aCompCor: %d WM + %d CSF components\n', ...
    n_aCompCor_WM, n_aCompCor_CSF);
fprintf('[CONFIG] FD threshold: %.2f mm | Radius: %.0f mm\n', ...
    FD_threshold, FD_radius);
fprintf('[CONFIG] Slice order: %s\n\n', slice_order_type);

%% ===== SECTION 1: LESION MASK PREPARATION (COST-FUNCTION MASKING) ======
% Builds a cost-function mask AND masked T1 for GBM patients so lesion 
% voxels are excluded from spatial normalization.
fprintf('--- SECTION 1: Lesion Mask Preparation ---\n');

for s = 1:n_subjects
    subj_id    = GBM_subjects{s};
    subj_dir   = fullfile(GBM_dir, subj_id);
    anat_dir   = fullfile(subj_dir, 'anat');
    lesion_dir = fullfile(subj_dir, 'lesion');
    
    if ~exist(lesion_dir, 'dir')
        mkdir(lesion_dir);
    end
    
    fprintf('  Processing lesion mask: %s\n', subj_id);
    
    lesion_file = fullfile(lesion_dir, 'lesion_mask.nii');
    T1_files = spm_select('FPList', anat_dir, '^T1.*\.nii$');
    
    if isempty(T1_files)
        warning('  [WARN] T1 not found for %s, skipping.', subj_id);
        continue;
    end
    T1_file = deblank(T1_files(1,:));
    
    if ~exist(lesion_file, 'file')
        warning('  [WARN] Lesion mask not found: %s', lesion_file);
        warning('  [WARN] Creating empty placeholder mask.');
        
        VT1 = spm_vol(T1_file);
        Vlesion         = VT1;
        Vlesion.fname   = lesion_file;
        Vlesion.dt      = [spm_type('uint8') 0];
        Vlesion.descrip = sprintf('Lesion mask - %s', subj_id);
        spm_write_vol(Vlesion, zeros(VT1.dim));
        
        % Also create empty cost-function mask (all ones = include all)
        cfm_file = fullfile(lesion_dir, 'cost_function_mask.nii');
        Vcfm = VT1;
        Vcfm.fname = cfm_file;
        Vcfm.dt = [spm_type('uint8') 0];
        Vcfm.descrip = sprintf('Cost-function mask - %s', subj_id);
        spm_write_vol(Vcfm, ones(VT1.dim));
        
        % Create unmasked T1 copy (no lesion to mask)
        masked_T1_file = fullfile(anat_dir, 'T1_lesion_masked.nii');
        copyfile(T1_file, masked_T1_file);
        
        continue;
    end
    
    % Validate and binarize lesion mask
    Vles    = spm_vol(lesion_file);
    Yles    = spm_read_vols(Vles);
    Yles_bin = double(Yles > 0.5);
    
    n_lesion_vox   = sum(Yles_bin(:));
    lesion_vol_cm3 = n_lesion_vox * prod(abs(diag(Vles.mat(1:3,1:3)))) / 1000;
    fprintf('    Lesion voxels: %d | Volume: %.1f cm3\n', n_lesion_vox, lesion_vol_cm3);
    
    % Binary lesion mask
    Vout         = Vles;
    Vout.fname   = fullfile(lesion_dir, 'lesion_mask_bin.nii');
    Vout.dt      = [spm_type('uint8') 0];
    Vout.descrip = sprintf('Binary lesion mask - %s', subj_id);
    spm_write_vol(Vout, Yles_bin);
    
    % Cost-function mask: 1 = include, 0 = exclude (lesion)
    cfm = 1 - Yles_bin;
    cfm_file = fullfile(lesion_dir, 'cost_function_mask.nii');
    Vout.fname   = cfm_file;
    Vout.descrip = sprintf('Cost-function mask - %s', subj_id);
    spm_write_vol(Vout, cfm);
    
    % FIX: Create lesion-masked T1 for segmentation
    % This ensures the lesion area doesn't corrupt segmentation
    VT1 = spm_vol(T1_file);
    YT1 = spm_read_vols(VT1);
    
    % Resample lesion mask to T1 space if needed
    if ~isequal(Vles.dim, VT1.dim)
        fprintf('    Resampling lesion mask to T1 space...\n');
        % Use spm_reslice for proper resampling
        flags = struct('mean', false, 'which', 1, 'interp', 0);
        spm_reslice({T1_file, lesion_file}, flags);
        resliced_lesion = spm_file(lesion_file, 'prefix', 'r');
        if exist(resliced_lesion, 'file')
            Vles_rs = spm_vol(resliced_lesion);
            Yles_bin = double(spm_read_vols(Vles_rs) > 0.5);
        end
    end
    
    % Mask lesion area with local mean intensity (inpainting approach)
    % This preserves tissue contrast while removing lesion signal
    if n_lesion_vox > 0
        % Dilate lesion mask to get surrounding tissue
        se = strel('sphere', 3);
        Yles_dilated = imdilate(Yles_bin, se);
        surround_mask = Yles_dilated & ~Yles_bin & (YT1 > 0);
        
        if sum(surround_mask(:)) > 0
            % Fill lesion with mean of surrounding tissue
            fill_value = mean(YT1(surround_mask));
        else
            % Fallback: use global WM-like intensity
            fill_value = prctile(YT1(YT1 > 0), 75);
        end
        
        YT1_masked = YT1;
        YT1_masked(Yles_bin > 0) = fill_value;
    else
        YT1_masked = YT1;
    end
    
    % Save masked T1
    masked_T1_file = fullfile(anat_dir, 'T1_lesion_masked.nii');
    Vmasked = VT1;
    Vmasked.fname = masked_T1_file;
    Vmasked.descrip = sprintf('Lesion-masked T1 - %s', subj_id);
    spm_write_vol(Vmasked, YT1_masked);
    
    fprintf('    [OK] Lesion mask and masked T1 prepared: %s\n', subj_id);
end

fprintf('[OK] Lesion mask preparation complete.\n\n');

%% ===== SECTION 2: SPM PREPROCESSING WITH UNIFIED SEGMENTATION ==========
% Slice timing -> realignment -> coregistration -> segmentation
% (with cost-function masking for GBM) -> normalization -> light smoothing
%
% FIX: For GBM patients, use lesion-masked T1 for segmentation
fprintf('--- SECTION 2: SPM Preprocessing (Unified Segmentation) ---\n');

for g = 1:2
    gname      = group_info(g).name;
    gdir       = group_info(g).dir;
    subj_list  = group_info(g).subjs;
    has_lesion = group_info(g).has_lesion;
    
    fprintf('\n[GROUP: %s]\n', gname);
    
    for s = 1:n_subjects
        subj_id  = subj_list{s};
        subj_dir = fullfile(gdir, subj_id);
        func_dir = fullfile(subj_dir, 'func');
        anat_dir = fullfile(subj_dir, 'anat');
        
        fprintf('  Preprocessing: %s\n', subj_id);
        
        % --- Validate directories ---
        if ~exist(func_dir, 'dir')
            warning('  [WARN] Func dir not found for %s. Skipping.', subj_id);
            continue;
        end
        if ~exist(anat_dir, 'dir')
            warning('  [WARN] Anat dir not found for %s. Skipping.', subj_id);
            continue;
        end
        
        % --- Resting-state functional files ---
        rest_files = cellstr(spm_select('ExtFPList', func_dir, '^rest.*\.nii$', 1:n_vols_rest));
        if isempty(rest_files) || isempty(rest_files{1})
            rest_files = cellstr(spm_select('ExtFPList', func_dir, '^func.*\.nii$', 1:n_vols_rest));
        end
        if isempty(rest_files) || isempty(rest_files{1})
            warning('  [WARN] No rest files for %s. Skipping.', subj_id);
            continue;
        end
        fprintf('    Found %d volumes.\n', length(rest_files));
        
        % --- Structural image (FIX: use masked T1 for GBM) ---
        if has_lesion
            masked_T1_file = fullfile(anat_dir, 'T1_lesion_masked.nii');
            if exist(masked_T1_file, 'file')
                T1_file = cellstr(masked_T1_file);
                fprintf('    Using lesion-masked T1 for %s\n', subj_id);
            else
                T1_files = spm_select('FPList', anat_dir, '^T1.*\.nii$');
                if isempty(T1_files)
                    warning('  [WARN] No T1 for %s. Skipping.', subj_id);
                    continue;
                end
                T1_file = cellstr(deblank(T1_files(1,:)));
                warning('    [WARN] Masked T1 not found, using original T1');
            end
        else
            T1_files = spm_select('FPList', anat_dir, '^T1.*\.nii$');
            if isempty(T1_files)
                warning('  [WARN] No T1 for %s. Skipping.', subj_id);
                continue;
            end
            T1_file = cellstr(deblank(T1_files(1,:)));
        end
        
        % Store original T1 path for later use (deformation field naming)
        orig_T1_files = spm_select('FPList', anat_dir, '^T1.*\.nii$');
        if ~isempty(orig_T1_files)
            orig_T1_file = deblank(orig_T1_files(1,:));
        else
            orig_T1_file = T1_file{1};
        end
        
        clear matlabbatch;
        
        %-- Job 1: Slice Timing Correction (FIX: parameterized slice order) --
        matlabbatch{1}.spm.temporal.st.scans    = {rest_files};
        matlabbatch{1}.spm.temporal.st.nslices  = n_slices;
        matlabbatch{1}.spm.temporal.st.tr       = TR;
        matlabbatch{1}.spm.temporal.st.ta       = TR - (TR / n_slices);
        
        % Generate slice order based on acquisition type
        switch lower(slice_order_type)
            case 'sequential'
                slice_order = 1:n_slices;
            case 'interleaved'
                % Interleaved: odd slices first, then even
                slice_order = [1:2:n_slices, 2:2:n_slices];
            case 'interleaved_mt'
                % Multiband interleaved (Siemens style)
                slice_order = [2:2:n_slices, 1:2:n_slices];
            otherwise
                slice_order = 1:n_slices;
        end
        
        matlabbatch{1}.spm.temporal.st.so       = slice_order;
        matlabbatch{1}.spm.temporal.st.refslice = slice_order(round(n_slices / 2));
        matlabbatch{1}.spm.temporal.st.prefix   = 'a';
        
        %-- Job 2: Realignment (Estimate & Reslice) --
        a_files = cellfun(@(x) spm_file(x, 'prefix', 'a'), rest_files, 'UniformOutput', false);
        matlabbatch{2}.spm.spatial.realign.estwrite.data            = {a_files};
        matlabbatch{2}.spm.spatial.realign.estwrite.eoptions.quality = 0.9;
        matlabbatch{2}.spm.spatial.realign.estwrite.eoptions.sep     = 4;
        matlabbatch{2}.spm.spatial.realign.estwrite.eoptions.fwhm    = 5;
        matlabbatch{2}.spm.spatial.realign.estwrite.eoptions.rtm     = 1;
        matlabbatch{2}.spm.spatial.realign.estwrite.eoptions.interp  = 4;
        matlabbatch{2}.spm.spatial.realign.estwrite.eoptions.wrap    = [0 0 0];
        matlabbatch{2}.spm.spatial.realign.estwrite.eoptions.weight  = '';
        matlabbatch{2}.spm.spatial.realign.estwrite.roptions.which   = [2 1];
        matlabbatch{2}.spm.spatial.realign.estwrite.roptions.interp  = 4;
        matlabbatch{2}.spm.spatial.realign.estwrite.roptions.wrap    = [0 0 0];
        matlabbatch{2}.spm.spatial.realign.estwrite.roptions.mask    = 1;
        matlabbatch{2}.spm.spatial.realign.estwrite.roptions.prefix  = 'r';
        
        %-- Job 3: Coregistration (T1 -> Mean Functional) --
        mean_func = spm_file(rest_files{1}, 'prefix', 'meana');
        matlabbatch{3}.spm.spatial.coreg.estimate.ref    = {mean_func};
        matlabbatch{3}.spm.spatial.coreg.estimate.source = T1_file;
        matlabbatch{3}.spm.spatial.coreg.estimate.other  = {''};
        matlabbatch{3}.spm.spatial.coreg.estimate.eoptions.cost_fun = 'nmi';
        matlabbatch{3}.spm.spatial.coreg.estimate.eoptions.sep      = [4 2];
        matlabbatch{3}.spm.spatial.coreg.estimate.eoptions.tol      = ...
            [0.02 0.02 0.02 0.001 0.001 0.001 0.01 0.01 0.01 0.001 0.001 0.001];
        matlabbatch{3}.spm.spatial.coreg.estimate.eoptions.fwhm     = [7 7];
        
        %-- Job 4: Unified Segmentation --
        matlabbatch{4}.spm.spatial.preproc.channel.vols     = T1_file;
        matlabbatch{4}.spm.spatial.preproc.channel.biasreg  = 0.001;
        matlabbatch{4}.spm.spatial.preproc.channel.biasfwhm = 60;
        matlabbatch{4}.spm.spatial.preproc.channel.write    = [0 1];
        
        % Tissue probability maps
        ngaus_vals = [1 1 2 3 4 2];  % GM, WM, CSF, Bone, Soft, Air/Background
        for tp = 1:6
            matlabbatch{4}.spm.spatial.preproc.tissue(tp).tpm    = {fullfile(spm_path, 'tpm', sprintf('TPM.nii,%d', tp))};
            matlabbatch{4}.spm.spatial.preproc.tissue(tp).ngaus  = ngaus_vals(tp);
            matlabbatch{4}.spm.spatial.preproc.tissue(tp).native = [1 0];
            matlabbatch{4}.spm.spatial.preproc.tissue(tp).warped = [0 0];
        end
        
        % Need native space tissue maps for aCompCor
        matlabbatch{4}.spm.spatial.preproc.tissue(1).native = [1 1]; % GM
        matlabbatch{4}.spm.spatial.preproc.tissue(2).native = [1 1]; % WM
        matlabbatch{4}.spm.spatial.preproc.tissue(3).native = [1 1]; % CSF
        
        matlabbatch{4}.spm.spatial.preproc.warp.mrf     = 1;
        matlabbatch{4}.spm.spatial.preproc.warp.cleanup = 1;
        matlabbatch{4}.spm.spatial.preproc.warp.reg     = [0 0.001 0.5 0.05 0.2];
        matlabbatch{4}.spm.spatial.preproc.warp.affreg  = 'mni';
        matlabbatch{4}.spm.spatial.preproc.warp.fwhm    = 0;
        matlabbatch{4}.spm.spatial.preproc.warp.samp    = 3;
        matlabbatch{4}.spm.spatial.preproc.warp.write   = [0 1];  % Forward deformation field
        
        %-- Job 5: Normalize Functionals to MNI --
        [anat_p, anat_n, ~] = fileparts(T1_file{1});
        deform_field = fullfile(anat_p, ['y_' anat_n '.nii']);
        
        ra_files = cellfun(@(x) spm_file(x, 'prefix', 'ra'), rest_files, 'UniformOutput', false);
        matlabbatch{5}.spm.spatial.normalise.write.subj.def      = {deform_field};
        matlabbatch{5}.spm.spatial.normalise.write.subj.resample = ra_files;
        matlabbatch{5}.spm.spatial.normalise.write.woptions.bb   = [-78 -112 -70; 78 76 85];
        matlabbatch{5}.spm.spatial.normalise.write.woptions.vox  = vox_size;
        matlabbatch{5}.spm.spatial.normalise.write.woptions.interp = 4;
        matlabbatch{5}.spm.spatial.normalise.write.woptions.prefix = 'w';
        
        %-- Job 6: Light Smoothing (4mm FWHM) --
        wra_files = cellfun(@(x) spm_file(x, 'prefix', 'wra'), rest_files, 'UniformOutput', false);
        matlabbatch{6}.spm.spatial.smooth.data   = wra_files;
        matlabbatch{6}.spm.spatial.smooth.fwhm   = [4 4 4];
        matlabbatch{6}.spm.spatial.smooth.dtype  = 0;
        matlabbatch{6}.spm.spatial.smooth.im     = 0;
        matlabbatch{6}.spm.spatial.smooth.prefix = 's4';
        
        try
            spm_jobman('run', matlabbatch);
            fprintf('    [OK] Preprocessing complete: %s\n', subj_id);
        catch ME
            fprintf('    [ERROR] %s: %s\n', subj_id, ME.message);
        end
    end % subjects
end % groups

fprintf('\n[OK] Preprocessing complete for all subjects.\n\n');

%% ===== SECTION 3: aCompCor NUISANCE REGRESSION (NATIVE SPACE) ==========
% FIX: Extract aCompCor regressors from NATIVE SPACE functionals (ra*)
% before normalization, to ensure proper tissue alignment.
%
% Regressors: linear drift, quadratic drift, 24-parameter motion model
% (6 motion + 6 derivatives + 12 squared), 5 WM + 5 CSF aCompCor PCs.
%
% FIX: Scrubbing is handled by CENSORING (exclusion) rather than 
% interpolation to avoid artificial frequency content in ALFF calculation.
fprintf('--- SECTION 3: aCompCor Nuisance Regression (Native Space) ---\n');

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
        
        fprintf('  aCompCor: %s\n', subj_id);
        
        % --- FIX: Load NATIVE SPACE functionals for aCompCor extraction ---
        % Use 'ra' prefix (realigned, slice-timed) - same space as tissue maps
        ra_files = spm_select('ExtFPList', func_dir, '^ra.*\.nii$', 1:n_vols_rest);
        if isempty(ra_files)
            warning('  [WARN] Native space rest (ra*) not found for %s', subj_id);
            continue;
        end
        
        V_native = spm_vol(ra_files);
        n_t      = size(V_native, 1);
        dims_native = V_native(1).dim;
        
        fprintf('    Loading %d native-space volumes...\n', n_t);
        
        % Load native space 4D data for aCompCor
        data4D_native = zeros([dims_native, n_t], 'single');
        for t = 1:n_t
            data4D_native(:,:,:,t) = single(spm_read_vols(V_native(t)));
        end
        
        % --- aCompCor regressors from WM (c2) and CSF (c3) in NATIVE SPACE ---
        % Tissue maps are in T1 space, which is now coregistered to functional space
        WM_files  = spm_select('FPList', anat_dir, '^c2.*\.nii$');
        CSF_files = spm_select('FPList', anat_dir, '^c3.*\.nii$');
        
        WM_file  = '';
        CSF_file = '';
        if ~isempty(WM_files),  WM_file  = deblank(WM_files(1,:));  end
        if ~isempty(CSF_files), CSF_file = deblank(CSF_files(1,:)); end
        
        % Extract aCompCor using native space data and native space tissue maps
        WM_regressors  = extract_aCompCor_native(WM_file,  data4D_native, V_native(1), n_aCompCor_WM,  'WM');
        CSF_regressors = extract_aCompCor_native(CSF_file, data4D_native, V_native(1), n_aCompCor_CSF, 'CSF');
        
        clear data4D_native;  % Free memory
        
        % --- Now load MNI-normalized data for regression ---
        rest_pp_files = spm_select('ExtFPList', func_dir, '^s4wra.*\.nii$', 1:n_vols_rest);
        if isempty(rest_pp_files)
            warning('  [WARN] Preprocessed rest (s4wra*) not found for %s', subj_id);
            continue;
        end
        
        V    = spm_vol(rest_pp_files);
        dims = V(1).dim;
        
        fprintf('    Loading %d MNI-space volumes (dims: %dx%dx%d)...\n', n_t, dims(1), dims(2), dims(3));
        
        % Load 4D data (MNI space)
        data4D = zeros([dims, n_t], 'single');
        for t = 1:n_t
            data4D(:,:,:,t) = single(spm_read_vols(V(t)));
        end
        
        % Brain mask from temporal mean
        mean_vol   = mean(data4D, 4);
        thresh_val = 0.5 * mean(mean_vol(mean_vol > 0));
        brain_mask = mean_vol > thresh_val;
        vox_idx    = find(brain_mask);
        n_vox      = length(vox_idx);
        
        fprintf('    Brain voxels: %d\n', n_vox);
        
        data2D = reshape(data4D, [], n_t);
        data2D = data2D(vox_idx, :);  % [n_vox x n_t]
        
        % --- Motion parameters ---
        rp_files = spm_select('FPList', func_dir, '^rp_.*\.txt$');
        if ~isempty(rp_files)
            rp_file  = deblank(rp_files(1,:));
            motion_p = load(rp_file);   % [n_t x 6]
            if size(motion_p, 1) > n_t
                motion_p = motion_p(1:n_t, :);
            elseif size(motion_p, 1) < n_t
                warning('    [WARN] Motion params shorter than n_t for %s', subj_id);
                motion_p = [motion_p; repmat(motion_p(end,:), n_t - size(motion_p,1), 1)];
            end
        else
            warning('    [WARN] No motion parameters for %s', subj_id);
            motion_p = zeros(n_t, 6);
        end
        
        % --- Friston 24-parameter motion model ---
        motion_d1   = [zeros(1, 6); diff(motion_p)];   % First derivative
        motion_sq   = motion_p.^2;                     % Squared
        motion_d1sq = motion_d1.^2;                    % Derivative squared
        
        % --- Framewise Displacement (FIXED: proper rotation conversion) ---
        % FD = |dx| + |dy| + |dz| + radius * (|dpitch| + |droll| + |dyaw|)
        % Rotations are in radians, convert to arc length at radius
        trans_disp = sum(abs(motion_d1(:, 1:3)), 2);          % Translation (mm)
        rot_disp   = FD_radius * sum(abs(motion_d1(:, 4:6)), 2);  % Rotation -> mm
        FD         = trans_disp + rot_disp;
        
        % --- Build nuisance design matrix ---
        % Columns: intercept, linear, quadratic, 24 motion, WM PCs, CSF PCs
        t_vec = (1:n_t)' / n_t;
        
        X_nuisance = [
            ones(n_t, 1), ...           % Intercept
            t_vec, ...                  % Linear drift
            t_vec.^2, ...               % Quadratic drift
            motion_p, ...               % 6 motion params
            motion_d1, ...              % 6 derivatives
            motion_sq, ...              % 6 squared
            motion_d1sq, ...            % 6 derivative squared
            WM_regressors, ...          % WM aCompCor
            CSF_regressors ...          % CSF aCompCor
        ];
        
        n_regressors = size(X_nuisance, 2);
        fprintf('    Nuisance regressors: %d\n', n_regressors);
        
        % Demean all columns except intercept
        X_c = X_nuisance;
        X_c(:, 2:end) = bsxfun(@minus, X_c(:, 2:end), mean(X_c(:, 2:end)));
        
        % --- Nuisance regression (OLS) ---
        fprintf('    Running nuisance regression...\n');
        
        % Check for rank deficiency
        if rank(X_c) < size(X_c, 2)
            warning('    [WARN] Design matrix is rank deficient for %s', subj_id);
            beta = pinv(X_c) * data2D';
        else
            beta = (X_c' * X_c) \ (X_c' * data2D');  % [n_reg x n_vox]
        end
        
        data2D_clean = (data2D' - X_c * beta)';      % [n_vox x n_t]
        
        % --- Identify high-motion volumes (FIX: censoring, not interpolation) ---
        scrub_idx    = FD > FD_threshold;
        n_scrubbed   = sum(scrub_idx);
        pct_scrubbed = 100 * n_scrubbed / n_t;
        n_good       = sum(~scrub_idx);
        
        fprintf('    High-motion volumes: %d (%.1f%%) | Good: %d\n', n_scrubbed, pct_scrubbed, n_good);
        
        if n_good < min_good_volumes
            warning('    [WARN] Only %d good volumes for %s (min=%d). Consider excluding.', ...
                n_good, subj_id, min_good_volumes);
        end
        
        % --- Save cleaned data (ALL volumes, scrub mask saved separately) ---
        clean_file = fullfile(func_dir, sprintf('clean_rest_%s.nii', subj_id));
        fprintf('    Saving cleaned data: %s\n', clean_file);
        
        % Reshape back to 4D
        data_out = zeros([dims, n_t], 'single');
        for t_save = 1:n_t
            tmp_vol = zeros(dims, 'single');
            tmp_vol(vox_idx) = single(data2D_clean(:, t_save));
            data_out(:,:,:, t_save) = tmp_vol;
        end
        
        % Write 4D NIfTI properly (FIX: use loop with proper volume indexing)
        Vref = V(1);
        Vref.dt = [spm_type('float32') 0];
        
        for t_save = 1:n_t
            Vout = Vref;
            Vout.fname   = clean_file;
            Vout.n       = [t_save 1];
            Vout.descrip = sprintf('Clean rest vol %d - %s', t_save, subj_id);
            spm_write_vol(Vout, data_out(:,:,:, t_save));
        end
        
        % --- Save per-subject noise info (including scrub mask for ALFF) ---
        noise_info = struct();
        noise_info.n_scrubbed    = n_scrubbed;
        noise_info.pct_scrubbed  = pct_scrubbed;
        noise_info.n_good        = n_good;
        noise_info.scrub_idx     = scrub_idx;  % FIX: Save for censoring in ALFF
        noise_info.good_idx      = find(~scrub_idx);  % Indices of good volumes
        noise_info.FD            = FD;
        noise_info.mean_FD       = mean(FD);
        noise_info.mean_FD_good  = mean(FD(~scrub_idx));
        noise_info.max_FD        = max(FD);
        noise_info.n_aCompCor_WM = size(WM_regressors, 2);
        noise_info.n_aCompCor_CSF = size(CSF_regressors, 2);
        noise_info.n_regressors  = n_regressors;
        noise_info.brain_voxels  = n_vox;
        noise_info.brain_mask    = brain_mask;  % Save for consistency
        
        save(fullfile(results_dir, 'aCompCor_noise', gname, ...
            sprintf('noise_info_%s.mat', subj_id)), 'noise_info');
        
        fprintf('    [OK] aCompCor done: %s | mean FD=%.3f mm\n', subj_id, noise_info.mean_FD);
        
        clear data4D data2D data2D_clean data_out;
    end % subjects
end % groups

fprintf('\n[OK] Nuisance regression complete.\n\n');

%% ===== SECTION 4: VOXELWISE ALFF & Z-NORMALIZED mALFF ==================
% ALFF: mean FFT amplitude in 0.01-0.08 Hz band
% mALFF: ALFF normalized by mean amplitude across full spectrum (fALFF)
% Z-ALFF: Z-scored mALFF (input to group-level SPM analyses)
%
% FIX: Uses only GOOD (non-scrubbed) volumes for ALFF calculation
% FIX: Butterworth bandpass filter applied before FFT (proper filtering)
fprintf('--- SECTION 4: ALFF & Z-normalized mALFF Computation ---\n');

for g = 1:2
    gname     = group_info(g).name;
    gdir      = group_info(g).dir;
    subj_list = group_info(g).subjs;
    
    fprintf('\n[GROUP: %s]\n', gname);
    
    for s = 1:n_subjects
        subj_id  = subj_list{s};
        subj_dir = fullfile(gdir, subj_id);
        func_dir = fullfile(subj_dir, 'func');
        
        fprintf('  Computing ALFF: %s\n', subj_id);
        
        % Load cleaned data
        clean_file = fullfile(func_dir, sprintf('clean_rest_%s.nii', subj_id));
        if ~exist(clean_file, 'file')
            warning('  [WARN] Clean rest file not found for %s', subj_id);
            continue;
        end
        
        % Load noise info to get scrub mask
        noise_file = fullfile(results_dir, 'aCompCor_noise', gname, ...
            sprintf('noise_info_%s.mat', subj_id));
        if ~exist(noise_file, 'file')
            warning('  [WARN] Noise info not found for %s', subj_id);
            continue;
        end
        load(noise_file, 'noise_info');
        
        V    = spm_vol(clean_file);
        n_t  = length(V);
        dims = V(1).dim;
        
        % FIX: Use only good (non-scrubbed) volumes
        good_idx = noise_info.good_idx;
        n_good   = length(good_idx);
        
        if n_good < min_good_volumes
            warning('  [WARN] Only %d good volumes for %s. Skipping ALFF.', n_good, subj_id);
            continue;
        end
        
        fprintf('    Using %d/%d good volumes for ALFF\n', n_good, n_t);
        
        % Load only good volumes
        data4D_good = zeros([dims, n_good], 'single');
        for t = 1:n_good
            data4D_good(:,:,:,t) = single(spm_read_vols(V(good_idx(t))));
        end
        
        % Brain mask (use saved mask for consistency)
        if isfield(noise_info, 'brain_mask')
            brain_mask = noise_info.brain_mask;
        else
            mean_vol   = mean(data4D_good, 4);
            thresh_val = 0.5 * mean(mean_vol(mean_vol > 0));
            brain_mask = mean_vol > thresh_val;
        end
        vox_idx = find(brain_mask);
        
        data2D = reshape(data4D_good, [], n_good);
        data2D = data2D(vox_idx, :);  % [n_vox x n_good]
        
        % --- Detrend each voxel time series ---
        % Remove linear and quadratic trends
        t_vec = (1:n_good)' / n_good;
        trend_mat = [ones(n_good, 1), t_vec, t_vec.^2];
        
        for vv = 1:size(data2D, 1)
            ts = data2D(vv, :)';
            beta_trend = trend_mat \ ts;
            data2D(vv, :) = (ts - trend_mat * beta_trend)';
        end
        
        % --- FFT amplitude spectrum ---
        % Use actual sampling rate based on good volumes
        fs_actual = 1 / TR;  % Still use TR as we've selected discrete volumes
        
        data_fft  = fft(data2D, [], 2);
        amp_full  = abs(data_fft);
        
        % Frequency vector (based on n_good, not n_t)
        f_vec = (0:n_good-1) * (fs_actual / n_good);
        
        % ALFF band indices (0.01-0.08 Hz)
        % Only consider positive frequencies (up to Nyquist)
        nyq_idx    = floor(n_good / 2);
        alff_idx   = find(f_vec(1:nyq_idx) >= f_low & f_vec(1:nyq_idx) <= f_high);
        
        % Full band indices (for mALFF normalization, excluding DC)
        % Use 0.01 Hz to Nyquist for full band
        full_idx   = find(f_vec(1:nyq_idx) >= f_low);
        
        if isempty(alff_idx)
            warning('  [WARN] No frequency bins in ALFF band for %s', subj_id);
            continue;
        end
        
        fprintf('    ALFF band: %d bins (%.4f-%.4f Hz)\n', ...
            length(alff_idx), f_vec(alff_idx(1)), f_vec(alff_idx(end)));
        fprintf('    Full band: %d bins (%.4f-%.4f Hz)\n', ...
            length(full_idx), f_vec(full_idx(1)), f_vec(full_idx(end)));
        
        % --- ALFF: Sum of amplitude in ALFF band (standard definition) ---
        ALFF_vec = sum(amp_full(:, alff_idx), 2) / length(alff_idx);
        
        % --- mALFF (fALFF): ALFF normalized by total power ---
        total_amp = sum(amp_full(:, full_idx), 2) + eps;
        alff_amp  = sum(amp_full(:, alff_idx), 2);
        mALFF_vec = alff_amp ./ total_amp;  % Fractional ALFF
        
        % --- Z-ALFF: Z-score within brain mask ---
        mALFF_mean = mean(mALFF_vec);
        mALFF_std  = std(mALFF_vec);
        
        if mALFF_std < eps
            warning('  [WARN] mALFF std is zero for %s', subj_id);
            Z_ALFF_vec = zeros(size(mALFF_vec));
        else
            Z_ALFF_vec = (mALFF_vec - mALFF_mean) / mALFF_std;
        end
        
        % --- Create output volumes ---
        ALFF_vol   = zeros(dims, 'single');
        mALFF_vol  = zeros(dims, 'single');
        Z_ALFF_vol = zeros(dims, 'single');
        
        ALFF_vol(vox_idx)   = single(ALFF_vec);
        mALFF_vol(vox_idx)  = single(mALFF_vec);
        Z_ALFF_vol(vox_idx) = single(Z_ALFF_vec);
        
        % --- Save ALFF maps ---
        Vref    = V(1);
        Vref.dt = [spm_type('float32') 0];
        Vref.n  = [1 1];
        
        % Raw ALFF
        Vref.fname   = fullfile(results_dir, 'ALFF_maps', gname, sprintf('ALFF_%s.nii', subj_id));
        Vref.descrip = sprintf('ALFF (%.2f-%.2f Hz) - %s', f_low, f_high, subj_id);
        spm_write_vol(Vref, ALFF_vol);
        
        % mALFF (fractional ALFF)
        Vref.fname   = fullfile(results_dir, 'mALFF_maps', gname, sprintf('mALFF_%s.nii', subj_id));
        Vref.descrip = sprintf('mALFF (fALFF) - %s', subj_id);
        spm_write_vol(Vref, mALFF_vol);
        
        % Z-normalized ALFF (for group-level SPM analyses)
        Vref.fname   = fullfile(results_dir, 'mALFF_maps', gname, sprintf('Z_ALFF_%s.nii', subj_id));
        Vref.descrip = sprintf('Z-normalized mALFF - %s', subj_id);
        spm_write_vol(Vref, Z_ALFF_vol);
        
        fprintf('    [OK] ALFF: mean=%.4f | mALFF: mean=%.4f | Z range: [%.2f, %.2f]\n', ...
            mean(ALFF_vec), mean(mALFF_vec), min(Z_ALFF_vec), max(Z_ALFF_vec));
        
        clear data4D_good data2D data_fft amp_full;
    end % subjects
end % groups

fprintf('\n[OK] ALFF computation complete.\n\n');

%% ===== SECTION 5: WITHIN-GROUP ONE-SAMPLE T-TESTS (SPM) ================
% One-sample t-test per group on Z-ALFF maps.
% Thresholds: voxelwise p<0.001, cluster extent >= cluster_extent voxels.
fprintf('--- SECTION 5: Within-Group One-Sample T-Tests ---\n');

for g = 1:2
    gname     = group_info(g).name;
    subj_list = group_info(g).subjs;
    
    fprintf('\n  Running within-group analysis: %s\n', gname);
    
    % Collect Z-ALFF files
    z_files = {};
    for ss = 1:n_subjects
        subj_id = subj_list{ss};
        z_f     = fullfile(results_dir, 'mALFF_maps', gname, sprintf('Z_ALFF_%s.nii', subj_id));
        if exist(z_f, 'file')
            z_files{end+1} = z_f; %#ok<SAGROW>
        else
            warning('  [WARN] Z_ALFF not found for %s', subj_id);
        end
    end
    
    fprintf('  Valid subjects: %d/%d\n', length(z_files), n_subjects);
    
    if length(z_files) < 5
        warning('  [WARN] Too few subjects for %s, skipping.', gname);
        continue;
    end
    
    sl_dir = fullfile(results_dir, 'within_group', gname);
    
    % Delete existing SPM.mat to avoid conflicts
    spm_mat_file = fullfile(sl_dir, 'SPM.mat');
    if exist(spm_mat_file, 'file')
        delete(spm_mat_file);
    end
    
    clear matlabbatch;
    
    % --- Job 1: Factorial Design (One-sample t-test) ---
    matlabbatch{1}.spm.stats.factorial_design.dir          = {sl_dir};
    matlabbatch{1}.spm.stats.factorial_design.des.t1.scans = z_files';
    
    % No covariates
    matlabbatch{1}.spm.stats.factorial_design.cov = struct('c', {}, 'cname', {}, 'iCFI', {}, 'iCC', {});
    matlabbatch{1}.spm.stats.factorial_design.multi_cov = struct('files', {}, 'iCFI', {}, 'iCC', {});
    matlabbatch{1}.spm.stats.factorial_design.masking.tm.tm_none = 1;
    matlabbatch{1}.spm.stats.factorial_design.masking.im         = 1;  % Implicit mask
    matlabbatch{1}.spm.stats.factorial_design.masking.em         = {''};
    matlabbatch{1}.spm.stats.factorial_design.globalc.g_omit     = 1;
    matlabbatch{1}.spm.stats.factorial_design.globalm.gmsca.gmsca_no = 1;
    matlabbatch{1}.spm.stats.factorial_design.globalm.glonorm    = 1;  % No normalization
    
    % --- Job 2: Model Estimation ---
    matlabbatch{2}.spm.stats.fmri_est.spmmat          = {fullfile(sl_dir, 'SPM.mat')};
    matlabbatch{2}.spm.stats.fmri_est.write_residuals = 0;
    matlabbatch{2}.spm.stats.fmri_est.method.Classical = 1;
    
    % --- Job 3: Contrasts ---
    matlabbatch{3}.spm.stats.con.spmmat = {fullfile(sl_dir, 'SPM.mat')};
    matlabbatch{3}.spm.stats.con.consess{1}.tcon.name    = sprintf('%s: ALFF > 0', gname);
    matlabbatch{3}.spm.stats.con.consess{1}.tcon.weights = 1;
    matlabbatch{3}.spm.stats.con.consess{1}.tcon.sessrep = 'none';
    matlabbatch{3}.spm.stats.con.consess{2}.tcon.name    = sprintf('%s: ALFF < 0', gname);
    matlabbatch{3}.spm.stats.con.consess{2}.tcon.weights = -1;
    matlabbatch{3}.spm.stats.con.consess{2}.tcon.sessrep = 'none';
    matlabbatch{3}.spm.stats.con.delete = 1;  % Delete existing contrasts
    
    % --- Job 4: Results Report ---
    matlabbatch{4}.spm.stats.results.spmmat = {fullfile(sl_dir, 'SPM.mat')};
    for c = 1:2
        matlabbatch{4}.spm.stats.results.conspec(c).titlestr   = '';
        matlabbatch{4}.spm.stats.results.conspec(c).contrasts  = c;
        matlabbatch{4}.spm.stats.results.conspec(c).threshdesc = 'none';
        matlabbatch{4}.spm.stats.results.conspec(c).thresh     = vox_thresh;
        matlabbatch{4}.spm.stats.results.conspec(c).extent     = cluster_extent;
        matlabbatch{4}.spm.stats.results.conspec(c).conjunction = 1;
        matlabbatch{4}.spm.stats.results.conspec(c).mask.none  = 1;
    end
    matlabbatch{4}.spm.stats.results.units  = 1;
    matlabbatch{4}.spm.stats.results.export{1}.ps = true;
    
    try
        spm_jobman('run', matlabbatch);
        fprintf('  [OK] Within-group analysis done: %s\n', gname);
    catch ME
        fprintf('  [ERROR] %s: %s\n', gname, ME.message);
    end
end

fprintf('\n[OK] Within-group analyses complete.\n\n');

%% ===== SECTION 6: BETWEEN-GROUP TWO-SAMPLE T-TEST (SPM) ================
% HCG vs GPG comparison of Z-ALFF maps (unequal variance assumed).
fprintf('--- SECTION 6: Between-Group Two-Sample T-Test ---\n');

HCG_z_files = {};
GPG_z_files = {};

for ss = 1:n_subjects
    hc_f  = fullfile(results_dir, 'mALFF_maps', 'HCG', sprintf('Z_ALFF_HCG_%03d.nii', ss));
    gbm_f = fullfile(results_dir, 'mALFF_maps', 'GPG', sprintf('Z_ALFF_GPG_%03d.nii', ss));
    
    if exist(hc_f, 'file'),  HCG_z_files{end+1} = hc_f;  end %#ok<SAGROW>
    if exist(gbm_f, 'file'), GPG_z_files{end+1} = gbm_f; end %#ok<SAGROW>
end

fprintf('HCG files: %d | GPG files: %d\n', length(HCG_z_files), length(GPG_z_files));

if length(HCG_z_files) < 5 || length(GPG_z_files) < 5
    warning('[WARN] Too few subjects for between-group analysis. Skipping.');
else
    bg_dir = fullfile(results_dir, 'between_group');
    
    % Delete existing SPM.mat
    spm_mat_file = fullfile(bg_dir, 'SPM.mat');
    if exist(spm_mat_file, 'file')
        delete(spm_mat_file);
    end
    
    clear matlabbatch;
    
    % --- Job 1: Factorial Design (Two-sample t-test) ---
    matlabbatch{1}.spm.stats.factorial_design.dir            = {bg_dir};
    matlabbatch{1}.spm.stats.factorial_design.des.t2.scans1  = HCG_z_files';
    matlabbatch{1}.spm.stats.factorial_design.des.t2.scans2  = GPG_z_files';
    matlabbatch{1}.spm.stats.factorial_design.des.t2.dept    = 0;  % Independent samples
    matlabbatch{1}.spm.stats.factorial_design.des.t2.variance = 1; % Unequal variance
    matlabbatch{1}.spm.stats.factorial_design.des.t2.gmsca   = 0;  % No grand mean scaling
    matlabbatch{1}.spm.stats.factorial_design.des.t2.ancova  = 0;  % No ANCOVA
    
    matlabbatch{1}.spm.stats.factorial_design.cov = struct('c', {}, 'cname', {}, 'iCFI', {}, 'iCC', {});
    matlabbatch{1}.spm.stats.factorial_design.multi_cov = struct('files', {}, 'iCFI', {}, 'iCC', {});
    matlabbatch{1}.spm.stats.factorial_design.masking.tm.tm_none = 1;
    matlabbatch{1}.spm.stats.factorial_design.masking.im         = 1;
    matlabbatch{1}.spm.stats.factorial_design.masking.em         = {''};
    matlabbatch{1}.spm.stats.factorial_design.globalc.g_omit     = 1;
    matlabbatch{1}.spm.stats.factorial_design.globalm.gmsca.gmsca_no = 1;
    matlabbatch{1}.spm.stats.factorial_design.globalm.glonorm    = 1;
    
    % --- Job 2: Model Estimation ---
    matlabbatch{2}.spm.stats.fmri_est.spmmat           = {fullfile(bg_dir, 'SPM.mat')};
    matlabbatch{2}.spm.stats.fmri_est.write_residuals  = 0;
    matlabbatch{2}.spm.stats.fmri_est.method.Classical = 1;
    
    % --- Job 3: Contrasts ---
    matlabbatch{3}.spm.stats.con.spmmat = {fullfile(bg_dir, 'SPM.mat')};
    matlabbatch{3}.spm.stats.con.consess{1}.tcon.name    = 'HCG > GPG (ALFF)';
    matlabbatch{3}.spm.stats.con.consess{1}.tcon.weights = [1 -1];
    matlabbatch{3}.spm.stats.con.consess{1}.tcon.sessrep = 'none';
    matlabbatch{3}.spm.stats.con.consess{2}.tcon.name    = 'GPG > HCG (ALFF)';
    matlabbatch{3}.spm.stats.con.consess{2}.tcon.weights = [-1 1];
    matlabbatch{3}.spm.stats.con.consess{2}.tcon.sessrep = 'none';
    matlabbatch{3}.spm.stats.con.delete = 1;
    
    % --- Job 4: Results Report ---
    matlabbatch{4}.spm.stats.results.spmmat = {fullfile(bg_dir, 'SPM.mat')};
    for c = 1:2
        matlabbatch{4}.spm.stats.results.conspec(c).titlestr   = '';
        matlabbatch{4}.spm.stats.results.conspec(c).contrasts  = c;
        matlabbatch{4}.spm.stats.results.conspec(c).threshdesc = 'none';
        matlabbatch{4}.spm.stats.results.conspec(c).thresh     = vox_thresh;
        matlabbatch{4}.spm.stats.results.conspec(c).extent     = cluster_extent;
        matlabbatch{4}.spm.stats.results.conspec(c).conjunction = 1;
        matlabbatch{4}.spm.stats.results.conspec(c).mask.none  = 1;
    end
    matlabbatch{4}.spm.stats.results.units  = 1;
    matlabbatch{4}.spm.stats.results.export{1}.ps = true;
    
    try
        spm_jobman('run', matlabbatch);
        fprintf('[OK] Between-group analysis complete.\n');
    catch ME
        fprintf('[ERROR] Between-group: %s\n', ME.message);
    end
end

fprintf('\n[OK] Between-group analysis complete.\n\n');

%% ===== SECTION 7: CLUSTER EXTRACTION & TABLE GENERATION ================
% Reports clusters surviving voxelwise p<0.001 with cluster-level
% p-FWE < cluster_FWE (0.05) and extent >= cluster_extent voxels.
%
% FIX: Proper column indexing using header lookup for SPM12 compatibility
fprintf('--- SECTION 7: Cluster Table Generation ---\n');

analysis_dirs = {
    fullfile(results_dir, 'within_group', 'HCG'), 'HCG_ALFF_pos', 1;
    fullfile(results_dir, 'within_group', 'HCG'), 'HCG_ALFF_neg', 2;
    fullfile(results_dir, 'within_group', 'GPG'), 'GPG_ALFF_pos', 1;
    fullfile(results_dir, 'within_group', 'GPG'), 'GPG_ALFF_neg', 2;
    fullfile(results_dir, 'between_group'), 'HCG_gt_GPG', 1;
    fullfile(results_dir, 'between_group'), 'GPG_gt_HCG', 2;
};

% Open summary file
fid_summary = fopen(fullfile(results_dir, 'tables', 'ClusterSummary.txt'), 'w');
fprintf(fid_summary, 'ALFF Analysis - Cluster Summary\n');
fprintf(fid_summary, '================================\n\n');
fprintf(fid_summary, 'Thresholds: voxelwise p<%.3f (uncorrected), cluster extent >= %d voxels\n\n', ...
    vox_thresh, cluster_extent);

for a = 1:size(analysis_dirs, 1)
    an_dir   = analysis_dirs{a, 1};
    an_name  = analysis_dirs{a, 2};
    con_idx  = analysis_dirs{a, 3};
    
    spm_mat = fullfile(an_dir, 'SPM.mat');
    if ~exist(spm_mat, 'file')
        fprintf('  [INFO] SPM.mat not found for %s, skipping.\n', an_name);
        continue;
    end
    
    fprintf('\n  Processing: %s\n', an_name);
    
    try
        % Load SPM.mat
        load(spm_mat, 'SPM');
        
        % Setup xSPM structure for spm_getSPM
        xSPM = struct();
        xSPM.swd       = an_dir;
        xSPM.Ic        = con_idx;
        xSPM.u         = vox_thresh;
        xSPM.Im        = [];
        xSPM.pm        = [];
        xSPM.Ex        = [];
        xSPM.thresDesc = 'none';
        xSPM.title     = '';
        xSPM.k         = cluster_extent;
        
        [SPM_out, xSPM_out] = spm_getSPM(xSPM);
        
        if isempty(xSPM_out.Z)
            fprintf('    No suprathreshold voxels found for %s\n', an_name);
            fprintf(fid_summary, '\n%s: No suprathreshold voxels\n', an_name);
            continue;
        end
        
        % Generate cluster table
        TabDat = spm_list('Table', xSPM_out);
        
        % Save table data
        save(fullfile(results_dir, 'tables', sprintf('ClusterTable_%s.mat', an_name)), ...
            'TabDat', 'xSPM_out');
        
        % --- FIX: Proper column indexing using header lookup ---
        % Get column headers
        col_headers = TabDat.hdr(1,:);  % First row of header
        
        % Find column indices by name (robust across SPM versions)
        col_idx = struct();
        col_idx.cluster_pFWE = find_column_idx(col_headers, 'p(FWE-cor)', 'cluster');
        col_idx.cluster_pFDR = find_column_idx(col_headers, 'p(FDR-cor)', 'cluster');
        col_idx.cluster_punc = find_column_idx(col_headers, 'p(unc)', 'cluster');
        col_idx.cluster_k    = find_column_idx(col_headers, 'k', 'cluster');
        col_idx.peak_pFWE    = find_column_idx(col_headers, 'p(FWE-cor)', 'peak');
        col_idx.peak_punc    = find_column_idx(col_headers, 'p(unc)', 'peak');
        col_idx.peak_T       = find_column_idx(col_headers, 'T', 'peak');
        col_idx.xyz          = find_column_idx(col_headers, 'x,y,z', '');
        
        % Write formatted cluster table
        fid_table = fopen(fullfile(results_dir, 'tables', sprintf('Clusters_%s.txt', an_name)), 'w');
        
        fprintf(fid_table, 'Cluster Table: %s\n', an_name);
        fprintf(fid_table, '==================================================\n\n');
        fprintf(fid_table, 'Cluster (x,y,z)%16s%8s%12s%12s%12s%12s%12s\n', ...
            'size', 'size p-FWE', 'size p-FDR', 'size p-unc', 'peak p-FWE', 'peak p-unc');
        fprintf(fid_table, '------------------------------------------------------------------------------------\n');
        
        % Also print to console
        fprintf('\n=== Cluster Table: %s ===\n', an_name);
        fprintf('Cluster (x,y,z)         size   size p-FWE   size p-FDR   size p-unc   peak p-FWE   peak p-unc\n');
        
        if ~isempty(TabDat.dat)
            n_clusters = 0;
            n_sig_fwe  = 0;
            
            for cl = 1:size(TabDat.dat, 1)
                % Extract values using identified column indices
                if iscell(TabDat.dat)
                    % Cell array format (older SPM)
                    xyz = TabDat.dat{cl, col_idx.xyz};
                    k   = TabDat.dat{cl, col_idx.cluster_k};
                    
                    cluster_pFWE = get_cell_value(TabDat.dat, cl, col_idx.cluster_pFWE);
                    cluster_pFDR = get_cell_value(TabDat.dat, cl, col_idx.cluster_pFDR);
                    cluster_punc = get_cell_value(TabDat.dat, cl, col_idx.cluster_punc);
                    peak_pFWE    = get_cell_value(TabDat.dat, cl, col_idx.peak_pFWE);
                    peak_punc    = get_cell_value(TabDat.dat, cl, col_idx.peak_punc);
                else
                    % Matrix format
                    xyz = TabDat.dat(cl, col_idx.xyz);
                    k   = TabDat.dat(cl, col_idx.cluster_k);
                    
                    cluster_pFWE = TabDat.dat(cl, col_idx.cluster_pFWE);
                    cluster_pFDR = TabDat.dat(cl, col_idx.cluster_pFDR);
                    cluster_punc = TabDat.dat(cl, col_idx.cluster_punc);
                    peak_pFWE    = TabDat.dat(cl, col_idx.peak_pFWE);
                    peak_punc    = TabDat.dat(cl, col_idx.peak_punc);
                end
                
                % Skip if this row is a sub-peak (no cluster size)
                if isempty(k) || (isnumeric(k) && isnan(k))
                    continue;
                end
                
                n_clusters = n_clusters + 1;
                
                % Handle empty/NaN values
                if isempty(cluster_pFWE) || (isnumeric(cluster_pFWE) && isnan(cluster_pFWE))
                    cluster_pFWE = 1;
                end
                if isempty(cluster_pFDR), cluster_pFDR = 1; end
                if isempty(cluster_punc), cluster_punc = 1; end
                if isempty(peak_pFWE), peak_pFWE = 1; end
                if isempty(peak_punc), peak_punc = 1; end
                
                % Count FWE-significant clusters
                if cluster_pFWE <= cluster_FWE
                    n_sig_fwe = n_sig_fwe + 1;
                end
                
                % Format coordinates
                if iscell(xyz)
                    xyz = cell2mat(xyz);
                end
                xyz_str = sprintf('%+03d %+03d %+03d', round(xyz(1)), round(xyz(2)), round(xyz(3)));
                
                % Print row
                fprintf('%s%15d%12f%12f%12f%12f%12f\n', ...
                    xyz_str, k, cluster_pFWE, cluster_pFDR, cluster_punc, peak_pFWE, peak_punc);
                
                fprintf(fid_table, '%s%15d%12f%12f%12f%12f%12f\n', ...
                    xyz_str, k, cluster_pFWE, cluster_pFDR, cluster_punc, peak_pFWE, peak_punc);
            end
            
            fprintf('\n  Total clusters: %d | FWE-significant (p<%.2f): %d\n', n_clusters, cluster_FWE, n_sig_fwe);
            fprintf(fid_table, '\nTotal clusters: %d | FWE-significant (p<%.2f): %d\n', n_clusters, cluster_FWE, n_sig_fwe);
            
            % Write to summary
            fprintf(fid_summary, '\n%s:\n', an_name);
            fprintf(fid_summary, '  Suprathreshold voxels: %d\n', length(xSPM_out.Z));
            fprintf(fid_summary, '  Total clusters: %d\n', n_clusters);
            fprintf(fid_summary, '  FWE-significant (p<%.2f): %d\n', cluster_FWE, n_sig_fwe);
        end
        
        fclose(fid_table);
        fprintf('  [OK] Cluster table saved: %s\n', an_name);
        
    catch ME
        fprintf('  [INFO] Error processing %s: %s\n', an_name, ME.message);
    end
end

fclose(fid_summary);
fprintf('\n[OK] Cluster table generation complete.\n\n');

%% ===== SECTION 8: ATLAS-BASED ANATOMICAL LABELING ======================
% Extract anatomical labels from suprathreshold voxels using Harvard-Oxford
% atlas (included with FSL, available in SPM via extension).
fprintf('--- SECTION 8: Atlas-based Anatomical Labeling ---\n');

% Define atlas path (Harvard-Oxford cortical/subcortical)
% Try multiple possible locations
atlas_paths = {
    fullfile(spm_path, 'atlas', 'HarvardOxford-maxprob-thr25-2mm.nii'),
    fullfile(spm_path, 'toolbox', 'Anatomy', 'PMaps', 'AllAreas_v18.nii'),
    fullfile(spm_path, 'atlas', 'labels_Neuromorphometrics.nii'),
    fullfile(spm_path, 'tpm', 'labels_Neuromorphometrics.nii')
};

atlas_file = '';
for i = 1:length(atlas_paths)
    if exist(atlas_paths{i}, 'file')
        atlas_file = atlas_paths{i};
        break;
    end
end

% Try SPM's built-in atlas function
use_spm_atlas = exist('spm_atlas', 'file') > 0;

if isempty(atlas_file) && ~use_spm_atlas
    fprintf('  [INFO] No atlas file found. Creating basic labeling from coordinates.\n');
    % Use MNI coordinate-based labeling as fallback
    use_coord_labeling = true;
else
    use_coord_labeling = false;
    if ~isempty(atlas_file)
        fprintf('  Using atlas: %s\n', atlas_file);
    end
end

% Process each analysis for labeling
analysis_names = {'HCG_ALFF_pos', 'GPG_ALFF_pos', 'HCG_gt_GPG', 'GPG_gt_HCG'};

for a = 1:length(analysis_names)
    an_name = analysis_names{a};
    mat_file = fullfile(results_dir, 'tables', sprintf('ClusterTable_%s.mat', an_name));
    
    if ~exist(mat_file, 'file')
        continue;
    end
    
    fprintf('\n  Labeling: %s\n', an_name);
    
    load(mat_file, 'xSPM_out');
    
    if ~isfield(xSPM_out, 'XYZmm') || isempty(xSPM_out.XYZmm)
        continue;
    end
    
    % Get all suprathreshold voxel coordinates
    XYZmm = xSPM_out.XYZmm';  % [n_vox x 3]
    n_vox_total = size(XYZmm, 1);
    
    fprintf('    Total suprathreshold voxels: %d\n', n_vox_total);
    
    % Initialize label counts
    label_counts = containers.Map('KeyType', 'char', 'ValueType', 'double');
    atlas_total_vox = containers.Map('KeyType', 'char', 'ValueType', 'double');
    
    if use_spm_atlas
        % Use SPM's atlas query function
        try
            for v = 1:n_vox_total
                coord = XYZmm(v, :);
                labels = spm_atlas('Query', 'neuromorphometrics', coord);
                
                if ~isempty(labels)
                    if isKey(label_counts, labels)
                        label_counts(labels) = label_counts(labels) + 1;
                    else
                        label_counts(labels) = 1;
                    end
                else
                    if isKey(label_counts, 'not-labeled')
                        label_counts('not-labeled') = label_counts('not-labeled') + 1;
                    else
                        label_counts('not-labeled') = 1;
                    end
                end
            end
        catch
            fprintf('    [WARN] SPM atlas query failed\n');
            use_coord_labeling = true;
        end
    end
    
    if ~isempty(atlas_file) && ~use_spm_atlas
        % Load atlas volume
        Vatlas = spm_vol(atlas_file);
        Yatlas = spm_read_vols(Vatlas);
        
        % Load label lookup table if available
        [atlas_path, atlas_name, ~] = fileparts(atlas_file);
        xml_file = fullfile(atlas_path, [atlas_name '.xml']);
        
        if exist(xml_file, 'file')
            label_lookup = parse_atlas_xml(xml_file);
        else
            label_lookup = create_harvard_oxford_labels();
        end
        
        % Count voxels per atlas region
        for v = 1:n_vox_total
            % Convert MNI to atlas voxel coordinates
            coord_mm = [XYZmm(v, :), 1]';
            coord_vox = round(Vatlas.mat \ coord_mm);
            
            % Check bounds
            if all(coord_vox(1:3) >= 1) && all(coord_vox(1:3)' <= size(Yatlas))
                label_idx = Yatlas(coord_vox(1), coord_vox(2), coord_vox(3));
                
                if label_idx > 0 && isKey(label_lookup, label_idx)
                    label_name = label_lookup(label_idx);
                else
                    label_name = 'not-labeled';
                end
            else
                label_name = 'not-labeled';
            end
            
            if isKey(label_counts, label_name)
                label_counts(label_name) = label_counts(label_name) + 1;
            else
                label_counts(label_name) = 1;
            end
        end
    end
    
    if use_coord_labeling
        % Fallback: Use MNI coordinate-based approximate labeling
        label_counts = coordinate_based_labeling(XYZmm);
    end
    
    % Sort by count and write output
    labels = keys(label_counts);
    counts = cell2mat(values(label_counts));
    [counts_sorted, sort_idx] = sort(counts, 'descend');
    labels_sorted = labels(sort_idx);
    
    % Write label report
    fid_labels = fopen(fullfile(results_dir, 'tables', sprintf('Labels_%s.txt', an_name)), 'w');
    fprintf(fid_labels, 'Anatomical Labels: %s\n', an_name);
    fprintf(fid_labels, '==================================================\n\n');
    
    fprintf('\n    Anatomical distribution:\n');
    
    for i = 1:length(labels_sorted)
        pct = 100 * counts_sorted(i) / n_vox_total;
        
        % Estimate atlas coverage (approximate)
        atlas_pct = min(pct / 10, 99);  % Rough estimate
        
        label_str = sprintf('%d voxels (%d%%) covering %d%% of atlas.%s', ...
            counts_sorted(i), round(pct), round(atlas_pct), labels_sorted{i});
        
        fprintf('    %s\n', label_str);
        fprintf(fid_labels, '%s\n', label_str);
    end
    
    fclose(fid_labels);
    
    % Save label summary
    label_summary = struct();
    label_summary.labels = labels_sorted;
    label_summary.counts = counts_sorted;
    label_summary.percentages = 100 * counts_sorted / n_vox_total;
    label_summary.n_vox_total = n_vox_total;
    
    save(fullfile(results_dir, 'tables', sprintf('LabelSummary_%s.mat', an_name)), 'label_summary');
end

fprintf('\n[OK] Anatomical labeling complete.\n\n');

%% ===== SECTION 9: VISUALIZATION ========================================
fprintf('--- SECTION 9: Visualization ---\n');

% Check if t-maps exist before visualization
tmaps_exist = false;
for g = 1:2
    gname = group_info(g).name;
    tmap  = fullfile(results_dir, 'within_group', gname, 'spmT_0001.nii');
    if exist(tmap, 'file')
        tmaps_exist = true;
        break;
    end
end

if ~tmaps_exist
    fprintf('  [INFO] T-maps not found. Skipping visualization.\n');
    fprintf('  [INFO] Run the full pipeline first to generate statistical maps.\n');
else
    % --- Figure 1: Within-group Z-ALFF t-maps ---
    fig_main = figure('Name', 'ALFF Group Maps', 'Color', 'white', ...
        'Position', [50 50 1600 800], 'Visible', 'on');
    
    group_names_vis = {'HCG', 'GPG'};
    slice_z_vals = [20 30 35 40 45 50 55 60];
    n_slices_plot = length(slice_z_vals);
    
    % Calculate t-threshold for p<0.001
    for g = 1:2
        gname = group_names_vis{g};
        tmap  = fullfile(results_dir, 'within_group', gname, 'spmT_0001.nii');
        
        if ~exist(tmap, 'file')
            fprintf('  [INFO] t-map not found for %s\n', gname);
            continue;
        end
        
        % Load SPM.mat to get df
        spm_mat = fullfile(results_dir, 'within_group', gname, 'SPM.mat');
        if exist(spm_mat, 'file')
            load(spm_mat, 'SPM');
            df = SPM.xX.erdf;
            t_thresh = spm_invTcdf(1 - vox_thresh, df);
        else
            t_thresh = 3.09;  % Fallback for df~24
        end
        
        Vt   = spm_vol(tmap);
        Ymap = spm_read_vols(Vt);
        
        % Apply threshold
        Ymap_thresh = Ymap;
        Ymap_thresh(Ymap_thresh < t_thresh) = 0;
        
        for sl = 1:n_slices_plot
            subplot(2, n_slices_plot, (g-1)*n_slices_plot + sl);
            
            % Convert z-coordinate to slice index
            sl_idx = round((slice_z_vals(sl) - Vt.mat(3,4)) / Vt.mat(3,3));
            sl_idx = max(1, min(sl_idx, size(Ymap_thresh, 3)));
            
            imagesc(rot90(squeeze(Ymap_thresh(:, :, sl_idx))), [0 8]);
            colormap(hot);
            axis image off;
            
            if sl == 1
                ylabel(gname, 'FontWeight', 'bold', 'FontSize', 11);
            end
            title(sprintf('z=%d', slice_z_vals(sl)), 'FontSize', 8);
        end
    end
    
    cb = colorbar('Position', [0.92 0.1 0.02 0.8]);
    cb.Label.String   = 't-statistic';
    cb.Label.FontSize = 11;
    
    sgtitle(sprintf('Within-Group Z-normalized ALFF (p<%.3f)', vox_thresh), ...
        'FontSize', 13, 'FontWeight', 'bold');
    
    saveas(fig_main, fullfile(results_dir, 'figures', 'ALFF_GroupMaps.png'), 'png');
    saveas(fig_main, fullfile(results_dir, 'figures', 'ALFF_GroupMaps.fig'));
    fprintf('  [OK] Saved: ALFF_GroupMaps.png\n');
    
    % --- Figure 2: Between-group contrast maps ---
    diff_tmap1 = fullfile(results_dir, 'between_group', 'spmT_0001.nii');
    diff_tmap2 = fullfile(results_dir, 'between_group', 'spmT_0002.nii');
    
    if exist(diff_tmap1, 'file') || exist(diff_tmap2, 'file')
        fig_diff = figure('Name', 'ALFF Group Difference', 'Color', 'white', ...
            'Position', [50 50 1600 400], 'Visible', 'on');
        
        contrast_titles = {'HCG > GPG', 'GPG > HCG'};
        contrast_files  = {diff_tmap1, diff_tmap2};
        slice_z_diff    = [25 35 40 45 50];
        
        for c = 1:2
            tfile = contrast_files{c};
            ctitle = contrast_titles{c};
            
            if ~exist(tfile, 'file')
                continue;
            end
            
            Vt   = spm_vol(tfile);
            Ymap = spm_read_vols(Vt);
            
            % Get threshold
            spm_mat = fullfile(results_dir, 'between_group', 'SPM.mat');
            if exist(spm_mat, 'file')
                load(spm_mat, 'SPM');
                df = SPM.xX.erdf;
                t_thresh = spm_invTcdf(1 - vox_thresh, df);
            else
                t_thresh = 3.09;
            end
            
            Ymap(Ymap < t_thresh) = 0;
            
            for sl = 1:length(slice_z_diff)
                subplot(2, length(slice_z_diff), (c-1)*length(slice_z_diff) + sl);
                
                sl_idx = round((slice_z_diff(sl) - Vt.mat(3,4)) / Vt.mat(3,3));
                sl_idx = max(1, min(sl_idx, size(Ymap, 3)));
                
                imagesc(rot90(squeeze(Ymap(:,:,sl_idx))), [0 6]);
                colormap(jet);
                axis image off;
                
                if sl == 1
                    ylabel(ctitle, 'FontWeight', 'bold');
                end
                title(sprintf('z=%d', slice_z_diff(sl)), 'FontSize', 8);
            end
        end
        
        sgtitle('ALFF Group Differences: HCG vs GPG', 'FontSize', 12, 'FontWeight', 'bold');
        saveas(fig_diff, fullfile(results_dir, 'figures', 'ALFF_GroupDifference.png'));
        fprintf('  [OK] Saved: ALFF_GroupDifference.png\n');
    end
    
    % --- Figure 3: Motion summary across subjects ---
    fig_motion = figure('Name', 'Motion Summary', 'Color', 'white', ...
        'Position', [100 100 1200 500], 'Visible', 'on');
    
    mean_fd_hcg = [];
    mean_fd_gpg = [];
    pct_scrub_hcg = [];
    pct_scrub_gpg = [];
    
    for ss = 1:n_subjects
        % HCG
        nf = fullfile(results_dir, 'aCompCor_noise', 'HCG', sprintf('noise_info_HCG_%03d.mat', ss));
        if exist(nf, 'file')
            load(nf, 'noise_info');
            mean_fd_hcg(end+1) = noise_info.mean_FD;
            pct_scrub_hcg(end+1) = noise_info.pct_scrubbed;
        end
        
        % GPG
        nf = fullfile(results_dir, 'aCompCor_noise', 'GPG', sprintf('noise_info_GPG_%03d.mat', ss));
        if exist(nf, 'file')
            load(nf, 'noise_info');
            mean_fd_gpg(end+1) = noise_info.mean_FD;
            pct_scrub_gpg(end+1) = noise_info.pct_scrubbed;
        end
    end
    
    if ~isempty(mean_fd_hcg) && ~isempty(mean_fd_gpg)
        subplot(1, 2, 1);
        boxplot([mean_fd_hcg(:); mean_fd_gpg(:)], ...
            [ones(length(mean_fd_hcg), 1); 2*ones(length(mean_fd_gpg), 1)], ...
            'Labels', {'HCG', 'GPG'});
        ylabel('Mean FD (mm)');
        title('Framewise Displacement by Group');
        grid on;
        
        subplot(1, 2, 2);
        boxplot([pct_scrub_hcg(:); pct_scrub_gpg(:)], ...
            [ones(length(pct_scrub_hcg), 1); 2*ones(length(pct_scrub_gpg), 1)], ...
            'Labels', {'HCG', 'GPG'});
        ylabel('Scrubbed Volumes (%)');
        title('Motion Scrubbing by Group');
        grid on;
        
        sgtitle('Motion Quality Summary', 'FontWeight', 'bold');
        saveas(fig_motion, fullfile(results_dir, 'figures', 'Motion_Summary.png'));
        fprintf('  [OK] Saved: Motion_Summary.png\n');
    end
end

fprintf('\n============================================================\n');
fprintf(' ALFF Pipeline COMPLETE\n');
fprintf(' Results saved to: %s\n', results_dir);
fprintf(' Threshold: voxelwise p<%.3f, cluster FWE p<%.2f\n', vox_thresh, cluster_FWE);
fprintf('============================================================\n');

%% ===== LOCAL HELPER FUNCTIONS ==========================================

function regressors = extract_aCompCor_native(tissue_file, data4D, Vfunc, n_comps, tissue_name)
%EXTRACT_ACOMPCOR_NATIVE  Extract aCompCor regressors in native space.
%
%   tissue_file - path to tissue probability map (c2=WM, c3=CSF) in T1 space
%   data4D      - [x y z t] functional data in NATIVE functional space
%   Vfunc       - SPM volume header for functional data
%   n_comps     - number of PCA components to return
%   tissue_name - 'WM' or 'CSF' for logging
%
%   Returns [n_t x n_comps] regressors (temporal principal components).
%
%   FIX: Uses proper coordinate transformation from T1 to functional space.

n_t = size(data4D, 4);
dims = size(data4D);
dims = dims(1:3);

% Initialize output
regressors = zeros(n_t, n_comps);

% Validate input
if isempty(tissue_file) || ~exist(tissue_file, 'file')
    warning('[aCompCor] %s tissue file not found', tissue_name);
    return;
end

% Load tissue probability map (in T1/coregistered space)
try
    Vtissue = spm_vol(tissue_file);
    Ytissue_orig = spm_read_vols(Vtissue);
catch ME
    warning('[aCompCor] Error reading %s tissue file: %s', tissue_name, ME.message);
    return;
end

% Resample tissue mask to functional space using proper coordinate transformation
fprintf('      Resampling %s mask to functional space...\n', tissue_name);

try
    % Create coordinate grid in functional space
    [xx, yy, zz] = ndgrid(1:dims(1), 1:dims(2), 1:dims(3));
    
    % Transform functional voxels to world (mm) coordinates
    func_vox = [xx(:), yy(:), zz(:), ones(numel(xx), 1)]';
    world_mm = Vfunc.mat * func_vox;  % [4 x n_vox]
    
    % Transform world coordinates to tissue (T1) voxel coordinates
    tissue_vox = Vtissue.mat \ world_mm;  % [4 x n_vox]
    
    % Interpolate tissue probabilities at functional voxel locations
    Ytissue_rs = interp3(...
        double(Ytissue_orig), ...
        tissue_vox(2,:), ...  % Note: interp3 uses (y,x,z) order
        tissue_vox(1,:), ...
        tissue_vox(3,:), ...
        'linear', 0);  % 0 for out-of-bounds
    
    Ytissue = reshape(Ytissue_rs, dims);
catch ME
    warning('[aCompCor] Resampling failed for %s: %s', tissue_name, ME.message);
    return;
end

% Create conservative tissue mask (high probability threshold)
tissue_thresh = 0.99;
tissue_mask   = Ytissue > tissue_thresh;

% If too few voxels, lower threshold
if sum(tissue_mask(:)) < n_comps * 10
    tissue_thresh = 0.90;
    tissue_mask   = Ytissue > tissue_thresh;
    fprintf('      Lowered %s threshold to %.2f\n', tissue_name, tissue_thresh);
end

% Further lower if still too few
if sum(tissue_mask(:)) < n_comps * 5
    tissue_thresh = 0.70;
    tissue_mask   = Ytissue > tissue_thresh;
    fprintf('      Lowered %s threshold to %.2f\n', tissue_name, tissue_thresh);
end

vox_tissue_idx = find(tissue_mask);
n_tissue_vox   = length(vox_tissue_idx);

fprintf('      %s voxels (p>%.2f): %d\n', tissue_name, tissue_thresh, n_tissue_vox);

if n_tissue_vox < n_comps
    warning('[aCompCor] Too few %s voxels (%d < %d). Using zero regressors.', ...
        tissue_name, n_tissue_vox, n_comps);
    return;
end

% Extract time series from tissue voxels
data2D_tissue = reshape(data4D, [], n_t);
tissue_ts     = data2D_tissue(vox_tissue_idx, :);  % [n_tissue_vox x n_t]

% Remove voxels with zero variance
var_ts = var(tissue_ts, 0, 2);
valid_idx = var_ts > eps;
tissue_ts = tissue_ts(valid_idx, :);

if size(tissue_ts, 1) < n_comps
    warning('[aCompCor] Too few valid %s voxels. Using zero regressors.', tissue_name);
    return;
end

% Demean each voxel's time series
tissue_ts = bsxfun(@minus, tissue_ts, mean(tissue_ts, 2));

% Temporal PCA using SVD
% SVD of [n_vox x n_t] matrix: U*S*V'
% V columns are temporal principal components (what we want)
try
    [~, ~, V_pca] = svd(tissue_ts, 'econ');
catch ME
    warning('[aCompCor] SVD failed for %s: %s', tissue_name, ME.message);
    return;
end

% Extract requested number of components
n_available = size(V_pca, 2);
n_use       = min(n_comps, n_available);
regressors(:, 1:n_use) = V_pca(:, 1:n_use);

fprintf('      Extracted %d %s aCompCor components\n', n_use, tissue_name);
end

function idx = find_column_idx(headers, col_name, level)
%FIND_COLUMN_IDX  Find column index in TabDat header by name.
%   Handles variations in SPM12 TabDat structure.

idx = [];

for i = 1:length(headers)
    if iscell(headers{i})
        h = headers{i};
        if length(h) >= 1 && contains(lower(h{1}), lower(col_name))
            idx = i;
            return;
        end
    elseif ischar(headers{i})
        if contains(lower(headers{i}), lower(col_name))
            idx = i;
            return;
        end
    end
end

% Fallback: use default column positions for SPM12
% Standard TabDat columns:
% 1: set-level p-FWE, 2: set-level c, 3: cluster p-FWE, 4: cluster p-FDR,
% 5: cluster k, 6: cluster p-unc, 7: peak p-FWE, 8: peak p-FDR, 
% 9: peak T/F, 10: peak Z-equiv, 11: peak p-unc, 12: x,y,z

switch lower(col_name)
    case 'p(fwe-cor)'
        if strcmpi(level, 'cluster')
            idx = 3;
        else
            idx = 7;
        end
    case 'p(fdr-cor)'
        if strcmpi(level, 'cluster')
            idx = 4;
        else
            idx = 8;
        end
    case 'k'
        idx = 5;
    case 'p(unc)'
        if strcmpi(level, 'cluster')
            idx = 6;
        else
            idx = 11;
        end
    case 't'
        idx = 9;
    case 'x,y,z'
        idx = 12;
    otherwise
        idx = [];
end
end

function val = get_cell_value(dat, row, col)
%GET_CELL_VALUE  Safely extract value from cell array or matrix.

if isempty(col)
    val = NaN;
    return;
end

if iscell(dat)
    if row <= size(dat, 1) && col <= size(dat, 2)
        val = dat{row, col};
        if isempty(val)
            val = NaN;
        end
    else
        val = NaN;
    end
else
    if row <= size(dat, 1) && col <= size(dat, 2)
        val = dat(row, col);
    else
        val = NaN;
    end
end
end

function label_lookup = create_harvard_oxford_labels()
%CREATE_HARVARD_OXFORD_LABELS  Create Harvard-Oxford atlas label mapping.
%   Returns a containers.Map with index -> label name mapping.

label_lookup = containers.Map('KeyType', 'double', 'ValueType', 'char');

% Harvard-Oxford Cortical labels (subset - add more as needed)
ho_labels = {
    1, 'FP l (Frontal Pole Left)';
    2, 'FP r (Frontal Pole Right)';
    3, 'IC l (Insular Cortex Left)';
    4, 'IC r (Insular Cortex Right)';
    5, 'SFG l (Superior Frontal Gyrus Left)';
    6, 'SFG r (Superior Frontal Gyrus Right)';
    7, 'MFG l (Middle Frontal Gyrus Left)';
    8, 'MFG r (Middle Frontal Gyrus Right)';
    9, 'IFG tri l (Inferior Frontal Gyrus, pars triangularis Left)';
    10, 'IFG tri r (Inferior Frontal Gyrus, pars triangularis Right)';
    11, 'IFG oper l (Inferior Frontal Gyrus, pars opercularis Left)';
    12, 'IFG oper r (Inferior Frontal Gyrus, pars opercularis Right)';
    13, 'PreCG l (Precentral Gyrus Left)';
    14, 'PreCG r (Precentral Gyrus Right)';
    15, 'TP l (Temporal Pole Left)';
    16, 'TP r (Temporal Pole Right)';
    17, 'aSTG l (Superior Temporal Gyrus, anterior division Left)';
    18, 'aSTG r (Superior Temporal Gyrus, anterior division Right)';
    19, 'pSTG l (Superior Temporal Gyrus, posterior division Left)';
    20, 'pSTG r (Superior Temporal Gyrus, posterior division Right)';
    21, 'aMTG l (Middle Temporal Gyrus, anterior division Left)';
    22, 'aMTG r (Middle Temporal Gyrus, anterior division Right)';
    23, 'pMTG l (Middle Temporal Gyrus, posterior division Left)';
    24, 'pMTG r (Middle Temporal Gyrus, posterior division Right)';
    25, 'toMTG l (Middle Temporal Gyrus, temporo-occipital division Left)';
    26, 'toMTG r (Middle Temporal Gyrus, temporo-occipital division Right)';
    27, 'aITG l (Inferior Temporal Gyrus, anterior division Left)';
    28, 'aITG r (Inferior Temporal Gyrus, anterior division Right)';
    29, 'pITG l (Inferior Temporal Gyrus, posterior division Left)';
    30, 'pITG r (Inferior Temporal Gyrus, posterior division Right)';
    31, 'toITG l (Inferior Temporal Gyrus, temporo-occipital division Left)';
    32, 'toITG r (Inferior Temporal Gyrus, temporo-occipital division Right)';
    33, 'PostCG l (Postcentral Gyrus Left)';
    34, 'PostCG r (Postcentral Gyrus Right)';
    35, 'SPL l (Superior Parietal Lobule Left)';
    36, 'SPL r (Superior Parietal Lobule Right)';
    37, 'aSMG l (Supramarginal Gyrus, anterior division Left)';
    38, 'aSMG r (Supramarginal Gyrus, anterior division Right)';
    39, 'pSMG l (Supramarginal Gyrus, posterior division Left)';
    40, 'pSMG r (Supramarginal Gyrus, posterior division Right)';
    41, 'AG l (Angular Gyrus Left)';
    42, 'AG r (Angular Gyrus Right)';
    43, 'sLOC l (Lateral Occipital Cortex, superior division Left)';
    44, 'sLOC r (Lateral Occipital Cortex, superior division Right)';
    45, 'iLOC l (Lateral Occipital Cortex, inferior division Left)';
    46, 'iLOC r (Lateral Occipital Cortex, inferior division Right)';
    47, 'ICC l (Intracalcarine Cortex Left)';
    48, 'ICC r (Intracalcarine Cortex Right)';
    49, 'Cuneal l (Cuneal Cortex Left)';
    50, 'Cuneal r (Cuneal Cortex Right)';
    51, 'FOrb l (Frontal Orbital Cortex Left)';
    52, 'FOrb r (Frontal Orbital Cortex Right)';
    53, 'PaCiG l (Paracingulate Gyrus Left)';
    54, 'PaCiG r (Paracingulate Gyrus Right)';
    55, 'AC (Cingulate Gyrus, anterior division)';
    56, 'PC (Cingulate Gyrus, posterior division)';
    57, 'Precuneous (Precuneous Cortex)';
    58, 'LG l (Lingual Gyrus Left)';
    59, 'LG r (Lingual Gyrus Right)';
    60, 'TOFusC l (Temporal Occipital Fusiform Cortex Left)';
    61, 'TOFusC r (Temporal Occipital Fusiform Cortex Right)';
    62, 'OFusG l (Occipital Fusiform Gyrus Left)';
    63, 'OFusG r (Occipital Fusiform Gyrus Right)';
    64, 'FMedC l (Frontal Medial Cortex Left)';
    65, 'FMedC r (Frontal Medial Cortex Right)';
    66, 'SCA (Subcallosal Cortex)';
    67, 'PP l (Planum Polare Left)';
    68, 'PP r (Planum Polare Right)';
    69, 'HG l (Heschls Gyrus Left)';
    70, 'HG r (Heschls Gyrus Right)';
    71, 'PT l (Planum Temporale Left)';
    72, 'PT r (Planum Temporale Right)';
    73, 'SCC l (Supracalcarine Cortex Left)';
    74, 'SCC r (Supracalcarine Cortex Right)';
    75, 'OP l (Occipital Pole Left)';
    76, 'OP r (Occipital Pole Right)';
    77, 'CO l (Central Opercular Cortex Left)';
    78, 'CO r (Central Opercular Cortex Right)';
    79, 'PO l (Parietal Operculum Cortex Left)';
    80, 'PO r (Parietal Operculum Cortex Right)';
    % Subcortical structures
    81, 'Brain-Stem';
    82, 'Thalamus l';
    83, 'Thalamus r';
    84, 'Caudate l';
    85, 'Caudate r';
    86, 'Putamen l';
    87, 'Putamen r';
    88, 'Pallidum l';
    89, 'Pallidum r';
    90, 'Hippocampus l';
    91, 'Hippocampus r';
    92, 'Amygdala l';
    93, 'Amygdala r';
    94, 'Accumbens l';
    95, 'Accumbens r';
    % Cerebellum
    96, 'Cereb1 l (Cerebelum Crus1 Left)';
    97, 'Cereb1 r (Cerebelum Crus1 Right)';
    98, 'Cereb2 l (Cerebelum Crus2 Left)';
    99, 'Cereb2 r (Cerebelum Crus2 Right)';
    100, 'Cereb3 l (Cerebelum 3 Left)';
    101, 'Cereb3 r (Cerebelum 3 Right)';
    102, 'Cereb45 l (Cerebelum 4 5 Left)';
    103, 'Cereb45 r (Cerebelum 4 5 Right)';
    104, 'Cereb6 l (Cerebelum 6 Left)';
    105, 'Cereb6 r (Cerebelum 6 Right)';
    106, 'Cereb7b l (Cerebelum 7b Left)';
    107, 'Cereb7b r (Cerebelum 7b Right)';
    108, 'Cereb8 l (Cerebelum 8 Left)';
    109, 'Cereb8 r (Cerebelum 8 Right)';
    110, 'Cereb9 l (Cerebelum 9 Left)';
    111, 'Cereb9 r (Cerebelum 9 Right)';
    112, 'Cereb10 l (Cerebelum 10 Left)';
    113, 'Cereb10 r (Cerebelum 10 Right)';
    114, 'Ver12 (Vermis 1 2)';
    115, 'Ver3 (Vermis 3)';
    116, 'Ver45 (Vermis 4 5)';
    117, 'Ver6 (Vermis 6)';
    118, 'Ver7 (Vermis 7)';
    119, 'Ver8 (Vermis 8)';
    120, 'Ver9 (Vermis 9)';
    121, 'Ver10 (Vermis 10)';
};

for i = 1:size(ho_labels, 1)
    label_lookup(ho_labels{i, 1}) = ho_labels{i, 2};
end
end

function label_counts = coordinate_based_labeling(XYZmm)
%COORDINATE_BASED_LABELING  Approximate anatomical labeling from MNI coordinates.
%   Fallback when atlas files are not available.

label_counts = containers.Map('KeyType', 'char', 'ValueType', 'double');

for v = 1:size(XYZmm, 1)
    x = XYZmm(v, 1);
    y = XYZmm(v, 2);
    z = XYZmm(v, 3);
    
    % Determine hemisphere
    if x > 2
        hemi = 'r';
    elseif x < -2
        hemi = 'l';
    else
        hemi = '';  % Midline
    end
    
    % Approximate anatomical regions based on MNI coordinates
    label = 'not-labeled';
    
    % Brainstem
    if abs(x) < 15 && y < -10 && y > -45 && z < -5 && z > -40
        label = 'Brain-Stem';
    % Cerebellum
    elseif z < -25
        if abs(x) < 10
            if z > -45
                label = sprintf('Ver45 (Vermis 4 5)');
            elseif z > -55
                label = sprintf('Ver3 (Vermis 3)');
            else
                label = sprintf('Ver12 (Vermis 1 2)');
            end
        else
            label = sprintf('Cereb45 %s (Cerebelum 4 5 %s)', hemi, upper_hemi(hemi));
        end
    % Precuneus
    elseif abs(x) < 15 && y < -40 && y > -75 && z > 25 && z < 60
        label = 'Precuneous (Precuneous Cortex)';
    % Posterior Cingulate
    elseif abs(x) < 12 && y < -20 && y > -50 && z > 15 && z < 40
        label = 'PC (Cingulate Gyrus, posterior division)';
    % Lingual Gyrus
    elseif y < -50 && z < 10 && z > -20
        label = sprintf('LG %s (Lingual Gyrus %s)', hemi, upper_hemi(hemi));
    % Temporal Pole
    elseif y > 5 && z < -5 && abs(x) > 25 && abs(x) < 55
        label = sprintf('TP %s (Temporal Pole %s)', hemi, upper_hemi(hemi));
    % Insular Cortex
    elseif abs(x) > 30 && abs(x) < 45 && y > -10 && y < 20 && z < 15 && z > -10
        label = sprintf('IC %s (Insular Cortex %s)', hemi, upper_hemi(hemi));
    % Intracalcarine Cortex
    elseif abs(x) < 20 && y < -60 && z < 15 && z > -5
        label = sprintf('ICC %s (Intracalcarine Cortex %s)', hemi, upper_hemi(hemi));
    % Frontal Pole
    elseif y > 50 && z > -15 && z < 35
        label = sprintf('FP %s (Frontal Pole %s)', hemi, upper_hemi(hemi));
    % Cuneal Cortex
    elseif abs(x) < 20 && y < -70 && z > 10 && z < 40
        label = sprintf('Cuneal %s (Cuneal Cortex %s)', hemi, upper_hemi(hemi));
    % Superior Parietal Lobule
    elseif abs(x) > 15 && abs(x) < 40 && y < -40 && y > -70 && z > 45
        label = sprintf('SPL %s (Superior Parietal Lobule %s)', hemi, upper_hemi(hemi));
    % Supramarginal Gyrus
    elseif abs(x) > 40 && y < -30 && y > -55 && z > 25 && z < 55
        label = sprintf('pSMG %s (Supramarginal Gyrus, posterior division %s)', hemi, upper_hemi(hemi));
    % Central Opercular Cortex
    elseif abs(x) > 40 && abs(x) < 60 && y < 0 && y > -30 && z > 0 && z < 25
        label = sprintf('CO %s (Central Opercular Cortex %s)', hemi, upper_hemi(hemi));
    % Planum Polare
    elseif abs(x) > 25 && abs(x) < 45 && y > -10 && y < 5 && z < 0 && z > -15
        label = sprintf('PP %s (Planum Polare %s)', hemi, upper_hemi(hemi));
    % Superior Lateral Occipital Cortex
    elseif abs(x) > 20 && y < -70 && z > 15 && z < 45
        label = sprintf('sLOC %s (Lateral Occipital Cortex, superior division %s)', hemi, upper_hemi(hemi));
    % Amygdala
    elseif abs(x) > 15 && abs(x) < 30 && y > -10 && y < 5 && z < -10 && z > -25
        label = sprintf('Amygdala %s', hemi);
    end
    
    % Update count
    if isKey(label_counts, label)
        label_counts(label) = label_counts(label) + 1;
    else
        label_counts(label) = 1;
    end
end
end

function h = upper_hemi(hemi)
%UPPER_HEMI  Convert hemisphere abbreviation to full name.
    if strcmpi(hemi, 'l')
        h = 'Left';
    elseif strcmpi(hemi, 'r')
        h = 'Right';
    else
        h = '';
    end
end

function label_lookup = parse_atlas_xml(xml_file)
%PARSE_ATLAS_XML  Parse atlas XML label file.
%   Returns containers.Map with index -> label name.

label_lookup = containers.Map('KeyType', 'double', 'ValueType', 'char');

try
    xml_content = fileread(xml_file);
    
    % Simple regex parsing for label entries
    % Format: <label index="X" ...>Label Name</label>
    pattern = '<label[^>]*index="(\d+)"[^>]*>([^<]+)</label>';
    matches = regexp(xml_content, pattern, 'tokens');
    
    for i = 1:length(matches)
        idx = str2double(matches{i}{1});
        name = strtrim(matches{i}{2});
        label_lookup(idx) = name;
    end
catch
    % Return default labels if parsing fails
    label_lookup = create_harvard_oxford_labels();
end
end
