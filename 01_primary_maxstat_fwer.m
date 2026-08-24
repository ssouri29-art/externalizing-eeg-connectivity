%% 01_primary_maxstat_fwer.m
% Primary between-group resting-state EEG connectivity analysis.
%
% This script implements a two-sample max-|t| permutation test with
% family-wise error rate (FWER) correction across all UNIQUE ROI-to-ROI
% connections and all frequency bands within ONE network at a time.
%
% It also reports Cohen's d (High-EXT minus Low-EXT) and a 95% confidence
% interval for d obtained by inversion of the noncentral-t distribution.
%
% IMPORTANT:
% - Run this script separately for the CCN and DMN, because the manuscript
%   controls FWER separately within each network.
% - Participant-level data are NOT included in this repository.
%
% Tested with MATLAB R2022a.

clear; clc;

%% ============================ USER SETTINGS ============================

% EDIT THESE PATHS BEFORE RUNNING.
high_ext_folder = "PATH_TO_HIGH_EXT_CONNECTIVITY_TXT_FILES";
low_ext_folder  = "PATH_TO_LOW_EXT_CONNECTIVITY_TXT_FILES";
output_folder   = fullfile(pwd, "results");

% Choose ONE network per run.
network_name = "CCN";     % "CCN" or "DMN"

switch upper(network_name)
    case "CCN"
        roi_size = 11;
    case "DMN"
        roi_size = 7;
    otherwise
        error('network_name must be "CCN" or "DMN".');
end

num_bands   = 7;          % delta, theta, alpha, beta1, beta2, beta3, gamma
num_perms   = 5000;
alpha_level = 0.05;
ci_level    = 0.95;
rng_seed    = 0;

rng(rng_seed, 'twister');

if ~exist(output_folder, 'dir')
    mkdir(output_folder);
end

%% ============================= LOAD FILES ==============================

high_files = dir(fullfile(high_ext_folder, '*.txt'));
low_files  = dir(fullfile(low_ext_folder,  '*.txt'));

if isempty(high_files)
    error('No .txt files found in high_ext_folder.');
end
if isempty(low_files)
    error('No .txt files found in low_ext_folder.');
end

[~, idx] = sort({high_files.name});
high_files = high_files(idx);
[~, idx] = sort({low_files.name});
low_files = low_files(idx);

n_high = numel(high_files);
n_low  = numel(low_files);
n_total = n_high + n_low;

fprintf('Network: %s\n', network_name);
fprintf('High-EXT: %d | Low-EXT: %d | Total: %d\n', n_high, n_low, n_total);

%% ========================= BUILD 4-D DATA ARRAY =========================
% Expected input layout for each participant file:
%   rows    = roi_size * num_bands
%   columns = roi_size
% with one ROI x ROI connectivity matrix stacked vertically for each band.
%
% Output array dimensions:
%   ROI x ROI x Band x Participant

Y4 = zeros(roi_size, roi_size, num_bands, n_total);

fprintf('Reading High-EXT files...\n');
for s = 1:n_high
    raw = readmatrix(fullfile(high_files(s).folder, high_files(s).name));
    validate_connectivity_matrix(raw, roi_size, num_bands, high_files(s).name);

    for band = 1:num_bands
        rows = (band-1)*roi_size + (1:roi_size);
        Y4(:,:,band,s) = raw(rows,1:roi_size);
    end
end

fprintf('Reading Low-EXT files...\n');
for s = 1:n_low
    raw = readmatrix(fullfile(low_files(s).folder, low_files(s).name));
    validate_connectivity_matrix(raw, roi_size, num_bands, low_files(s).name);

    subj_idx = n_high + s;
    for band = 1:num_bands
        rows = (band-1)*roi_size + (1:roi_size);
        Y4(:,:,band,subj_idx) = raw(rows,1:roi_size);
    end
end

% Group coding: High-EXT = 1, Low-EXT = 0.
G = [ones(n_high,1); zeros(n_low,1)];

%% ===================== OBSERVED TESTS AND EFFECT SIZES ==================

fprintf('Computing observed statistics and effect-size confidence intervals...\n');

T_obs      = zeros(roi_size, roi_size, num_bands);
D_obs      = zeros(roi_size, roi_size, num_bands);
D_CI_low   = nan(roi_size, roi_size, num_bands);
D_CI_high  = nan(roi_size, roi_size, num_bands);

for band = 1:num_bands
    for i = 1:roi_size-1
        for j = i+1:roi_size

            y = squeeze(Y4(i,j,band,:));
            y_high = y(G==1);
            y_low  = y(G==0);

            [~,~,~,stats] = ttest2(y_high, y_low, 'Vartype', 'equal');
            t_val = stats.tstat;

            [d_val, d_lo, d_hi] = cohen_d_and_ci(y_high, y_low, t_val, ci_level);

            T_obs(i,j,band) = t_val;
            T_obs(j,i,band) = t_val;
            D_obs(i,j,band) = d_val;
            D_obs(j,i,band) = d_val;
            D_CI_low(i,j,band) = d_lo;
            D_CI_low(j,i,band) = d_lo;
            D_CI_high(i,j,band) = d_hi;
            D_CI_high(j,i,band) = d_hi;
        end
    end
end

%% ======================= MAX-|T| PERMUTATION TEST =======================

fprintf('Running %d max-|t| permutations...\n', num_perms);
max_t_null = zeros(num_perms,1);

for p = 1:num_perms

    if mod(p,500) == 0
        fprintf('Permutation %d / %d\n', p, num_perms);
    end

    % One common group-label permutation is used across ALL edges/bands in
    % each iteration, preserving the dependence structure across tests.
    perm_idx = randperm(n_total);
    Gp = G(perm_idx);

    max_abs_t = 0;

    for band = 1:num_bands
        for i = 1:roi_size-1
            for j = i+1:roi_size

                y = squeeze(Y4(i,j,band,:));
                y_high_p = y(Gp==1);
                y_low_p  = y(Gp==0);

                t_perm = pooled_t_stat(y_high_p, y_low_p);
                max_abs_t = max(max_abs_t, abs(t_perm));
            end
        end
    end

    max_t_null(p) = max_abs_t;
end

%% ========================= FWER-CORRECTED P VALUES ======================

P_FWER = ones(roi_size, roi_size, num_bands);

for band = 1:num_bands
    for i = 1:roi_size-1
        for j = i+1:roi_size
            abs_t = abs(T_obs(i,j,band));
            p_val = (sum(max_t_null >= abs_t) + 1) / (num_perms + 1);
            P_FWER(i,j,band) = p_val;
            P_FWER(j,i,band) = p_val;
        end
    end
end

sig_mask = P_FWER < alpha_level;
for band = 1:num_bands
    sig_mask(:,:,band) = triu(sig_mask(:,:,band),1) | triu(sig_mask(:,:,band),1)';
end

%% ============================ OUTPUT TABLES =============================

band_labels = ["Delta","Theta","Alpha","Beta1","Beta2","Beta3","Gamma"];

all_rows = table();
row = 1;
for band = 1:num_bands
    for i = 1:roi_size-1
        for j = i+1:roi_size
            all_rows.Network(row,1)   = string(network_name);
            all_rows.Band(row,1)      = band_labels(band);
            all_rows.BandIndex(row,1) = band;
            all_rows.ROI1(row,1)      = i;
            all_rows.ROI2(row,1)      = j;
            all_rows.T(row,1)         = T_obs(i,j,band);
            all_rows.P_FWER(row,1)    = P_FWER(i,j,band);
            all_rows.Cohen_d(row,1)   = D_obs(i,j,band);
            all_rows.CI95_Low(row,1)  = D_CI_low(i,j,band);
            all_rows.CI95_High(row,1) = D_CI_high(i,j,band);
            all_rows.Significant(row,1) = P_FWER(i,j,band) < alpha_level;
            row = row + 1;
        end
    end
end

sig_results = all_rows(all_rows.Significant,:);

fprintf('\n=== FWER-SIGNIFICANT RESULTS ===\n');
disp(sig_results);

base = lower(char(network_name));
writetable(all_rows, fullfile(output_folder, sprintf('%s_primary_all_results.xlsx', base)));
writetable(sig_results, fullfile(output_folder, sprintf('%s_primary_significant_results.xlsx', base)));

save(fullfile(output_folder, sprintf('%s_primary_maxstat_results.mat', base)), ...
    'T_obs','P_FWER','D_obs','D_CI_low','D_CI_high','sig_mask', ...
    'max_t_null','all_rows','sig_results','network_name','roi_size', ...
    'num_bands','num_perms','alpha_level','ci_level','rng_seed','-v7.3');

fprintf('\nDone. Results saved to: %s\n', output_folder);

%% ============================= LOCAL FUNCTIONS ==========================

function validate_connectivity_matrix(raw, roi_size, num_bands, filename)
    expected_rows = roi_size * num_bands;
    if size(raw,1) < expected_rows || size(raw,2) < roi_size
        error('Unexpected matrix size in %s. Expected at least %d x %d.', ...
              filename, expected_rows, roi_size);
    end
end

function t_val = pooled_t_stat(x1, x2)
    n1 = numel(x1);
    n2 = numel(x2);
    sp2 = ((n1-1)*var(x1) + (n2-1)*var(x2)) / (n1+n2-2);
    if sp2 <= 0 || ~isfinite(sp2)
        t_val = 0;
        return;
    end
    se = sqrt(sp2 * (1/n1 + 1/n2));
    t_val = (mean(x1)-mean(x2)) / se;
end

function [d_val,d_low,d_high] = cohen_d_and_ci(x1,x2,t_obs,ci_level)
    n1 = numel(x1);
    n2 = numel(x2);
    sp2 = ((n1-1)*var(x1) + (n2-1)*var(x2)) / (n1+n2-2);

    if sp2 <= 0 || ~isfinite(sp2)
        d_val = NaN; d_low = NaN; d_high = NaN;
        return;
    end

    d_val = (mean(x1)-mean(x2)) / sqrt(sp2);
    [d_low,d_high] = cohen_d_ci_nct(t_obs,n1,n2,ci_level);
end

function [d_low,d_high] = cohen_d_ci_nct(t_obs,n1,n2,ci_level)
% 95% CI for Cohen's d by inversion of the noncentral-t distribution.
    df = n1 + n2 - 2;
    alpha_ci = 1 - ci_level;

    target_for_lower = 1 - alpha_ci/2;
    target_for_upper = alpha_ci/2;

    f_lower = @(delta) nctcdf(t_obs,df,delta) - target_for_lower;
    f_upper = @(delta) nctcdf(t_obs,df,delta) - target_for_upper;

    bracket = [-100,100];
    try
        delta_low  = fzero(f_lower, bracket);
        delta_high = fzero(f_upper, bracket);
    catch
        warning('Could not compute noncentral-t CI for t = %.4f.', t_obs);
        d_low = NaN; d_high = NaN;
        return;
    end

    scale = sqrt(1/n1 + 1/n2);
    d_low  = delta_low  * scale;
    d_high = delta_high * scale;

    if d_low > d_high
        [d_low,d_high] = deal(d_high,d_low);
    end
end
