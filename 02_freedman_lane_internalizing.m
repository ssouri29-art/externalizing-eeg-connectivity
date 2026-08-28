%% 02_freedman_lane_internalizing.m
% Sensitivity analysis adjusting the group effect for internalizing symptoms.
%
% Freedman-Lane residual-permutation procedure:
%   Full model:    Y ~ Intercept + Group + Internalizing
%   Reduced model: Y ~ Intercept + Internalizing
%
% A single participant permutation is applied simultaneously across all
% unique ROI-to-ROI connections and all frequency bands within ONE network.
% FWER is controlled using the maximum absolute group t statistic.
%
% IMPORTANT:
% - Run separately for the CCN and DMN.
% - Participant IDs in EEG filenames are matched explicitly to the
%   covariate table before analysis.
% - Participant-level data are not included in this repository.
%
% Tested with MATLAB R2022a.

clear;
clc;

%% ============================ USER SETTINGS ============================

network_name = "CCN";     % "CCN" or "DMN"

script_path = mfilename('fullpath');
if isempty(script_path)
    code_dir = pwd;
else
    code_dir = fileparts(script_path);
end
repo_root = fileparts(code_dir);
data_root = fullfile(repo_root,"data");
output_folder = fullfile(repo_root,"results");

switch upper(network_name)
    case "CCN"
        roi_size = 11;
        high_ext_folder = fullfile(data_root,"CCN","high");
        low_ext_folder  = fullfile(data_root,"CCN","low");
    case "DMN"
        roi_size = 7;
        high_ext_folder = fullfile(data_root,"DMN","high");
        low_ext_folder  = fullfile(data_root,"DMN","low");
    otherwise
        error('network_name must be "CCN" or "DMN".');
end

covariate_file = fullfile(data_root,"analysis_table.xlsx");

num_bands   = 7;
num_perms   = 5000;
alpha_level = 0.05;
ci_level    = 0.95;
rng_seed    = 0;

% Edit these only if the private covariate spreadsheet uses different names.
id_column_name        = "ID";
covariate_column_name = "CBCL_INT";

% Edit if EEG filenames encode participant IDs differently.
% Example: "sub001_connectivity.txt" -> "sub001"
id_regex = "^sub\d+";

rng(rng_seed,'twister');
if ~exist(output_folder,'dir'), mkdir(output_folder); end

%% ========================== FILES AND SUBJECT IDS =======================

high_files = dir(fullfile(high_ext_folder,'*.txt'));
low_files  = dir(fullfile(low_ext_folder,'*.txt'));

if isempty(high_files), error('No High-EXT .txt files found in %s.',high_ext_folder); end
if isempty(low_files),  error('No Low-EXT .txt files found in %s.',low_ext_folder); end

[~,idx] = sort({high_files.name}); high_files = high_files(idx);
[~,idx] = sort({low_files.name});  low_files  = low_files(idx);

n_high = numel(high_files);
n_low = numel(low_files);
n_total = n_high+n_low;

high_ids = strings(n_high,1);
low_ids  = strings(n_low,1);
for s = 1:n_high
    [~,stem,~] = fileparts(high_files(s).name);
    high_ids(s) = extract_subject_id(stem,id_regex);
end
for s = 1:n_low
    [~,stem,~] = fileparts(low_files(s).name);
    low_ids(s) = extract_subject_id(stem,id_regex);
end

eeg_ids = [high_ids; low_ids];
eeg_ids_norm = normalize_ids(eeg_ids);
assert_unique_ids(eeg_ids_norm,'EEG files');

%% =========================== COVARIATE MATCHING =========================

if ~isfile(covariate_file)
    error('Covariate file not found: %s',covariate_file);
end

cov_table = readtable(covariate_file,'VariableNamingRule','preserve');
var_names = string(cov_table.Properties.VariableNames);

if ~ismember(id_column_name,var_names)
    error('ID column "%s" not found in covariate file.',id_column_name);
end
if ~ismember(covariate_column_name,var_names)
    error('Covariate column "%s" not found in covariate file.',covariate_column_name);
end

excel_ids_norm = normalize_ids(string(cov_table.(id_column_name)));
assert_unique_ids(excel_ids_norm,'covariate table');

C_raw = cov_table.(covariate_column_name);
if ~isnumeric(C_raw)
    C_raw = str2double(string(C_raw));
end
C_raw = C_raw(:);
if any(~isfinite(C_raw))
    error('Covariate column contains missing or nonnumeric values.');
end

C = nan(n_total,1);
matched_row = nan(n_total,1);
for s = 1:n_total
    hit = find(excel_ids_norm == eeg_ids_norm(s));
    if numel(hit) ~= 1
        error('Expected one covariate-table match for participant ID "%s"; found %d.', ...
            eeg_ids_norm(s),numel(hit));
    end
    C(s) = C_raw(hit);
    matched_row(s) = hit;
end

fprintf('ID matching successful for all %d participants.\n',n_total);

% Local audit only. The .gitignore excludes this file from public commits.
group_label = [repmat("High-EXT",n_high,1); repmat("Low-EXT",n_low,1)];
match_audit = table(group_label,eeg_ids_norm,matched_row,C, ...
    'VariableNames',{'Group','ParticipantID','CovariateRow','Internalizing'});
writetable(match_audit,fullfile(output_folder, ...
    sprintf('%s_ID_matching_audit_LOCAL_ONLY.xlsx',lower(char(network_name)))));

%% ========================= BUILD 4-D DATA ARRAY =========================

Y4 = zeros(roi_size,roi_size,num_bands,n_total);

for s = 1:n_high
    raw = readmatrix(fullfile(high_files(s).folder,high_files(s).name));
    validate_connectivity_matrix(raw,roi_size,num_bands,high_files(s).name);
    for band = 1:num_bands
        rows = (band-1)*roi_size + (1:roi_size);
        Y4(:,:,band,s) = raw(rows,1:roi_size);
    end
end

for s = 1:n_low
    raw = readmatrix(fullfile(low_files(s).folder,low_files(s).name));
    validate_connectivity_matrix(raw,roi_size,num_bands,low_files(s).name);
    subj_idx = n_high+s;
    for band = 1:num_bands
        rows = (band-1)*roi_size + (1:roi_size);
        Y4(:,:,band,subj_idx) = raw(rows,1:roi_size);
    end
end

%% ============================= DESIGN MATRICES ==========================

% High-EXT = 1; Low-EXT = 0.
G = [ones(n_high,1); zeros(n_low,1)];

X_full = [ones(n_total,1), G, C];
X_red  = [ones(n_total,1), C];
group_col = 2;

df_full = n_total-rank(X_full);
if df_full <= 0
    error('Invalid residual degrees of freedom in the full model.');
end

XtX_inv = pinv(X_full'*X_full);
t_crit = tinv(1-(1-ci_level)/2,df_full);

%% ======================= OBSERVED MODEL AND REDUCED FIT =================

T_group      = zeros(roi_size,roi_size,num_bands);
Beta_group   = zeros(roi_size,roi_size,num_bands);
Beta_CI_low  = nan(roi_size,roi_size,num_bands);
Beta_CI_high = nan(roi_size,roi_size,num_bands);

Yhat_red4 = zeros(roi_size,roi_size,num_bands,n_total);
Resid_red4 = zeros(roi_size,roi_size,num_bands,n_total);

for band = 1:num_bands
    for i = 1:roi_size-1
        for j = i+1:roi_size
            y = squeeze(Y4(i,j,band,:));

            % Full model: adjusted group effect.
            b_full = X_full\y;
            resid_full = y-X_full*b_full;
            mse_full = sum(resid_full.^2)/df_full;
            se_group = sqrt(mse_full*XtX_inv(group_col,group_col));

            if se_group > 0 && isfinite(se_group)
                t_val = b_full(group_col)/se_group;
                beta_lo = b_full(group_col)-t_crit*se_group;
                beta_hi = b_full(group_col)+t_crit*se_group;
            else
                t_val = 0;
                beta_lo = NaN;
                beta_hi = NaN;
            end

            T_group(i,j,band)=t_val; T_group(j,i,band)=t_val;
            Beta_group(i,j,band)=b_full(group_col); Beta_group(j,i,band)=b_full(group_col);
            Beta_CI_low(i,j,band)=beta_lo; Beta_CI_low(j,i,band)=beta_lo;
            Beta_CI_high(i,j,band)=beta_hi; Beta_CI_high(j,i,band)=beta_hi;

            % Reduced model used by Freedman-Lane.
            b_red = X_red\y;
            yhat_red = X_red*b_red;
            resid_red = y-yhat_red;

            Yhat_red4(i,j,band,:)=yhat_red; Yhat_red4(j,i,band,:)=yhat_red;
            Resid_red4(i,j,band,:)=resid_red; Resid_red4(j,i,band,:)=resid_red;
        end
    end
end

%% ==================== FREEDMAN-LANE MAX-|t| PERMUTATION ================

fprintf('Running %d Freedman-Lane permutations for %s...\n',num_perms,network_name);
max_t_null = zeros(num_perms,1);

for p = 1:num_perms
    if mod(p,500)==0
        fprintf('Permutation %d / %d\n',p,num_perms);
    end

    % One common residual permutation across every edge/band in this run.
    perm_idx = randperm(n_total);
    max_abs_t = 0;

    for band = 1:num_bands
        for i = 1:roi_size-1
            for j = i+1:roi_size
                yhat_red = squeeze(Yhat_red4(i,j,band,:));
                resid_red = squeeze(Resid_red4(i,j,band,:));
                y_star = yhat_red+resid_red(perm_idx);

                b_star = X_full\y_star;
                resid_star = y_star-X_full*b_star;
                mse_star = sum(resid_star.^2)/df_full;
                se_group_star = sqrt(mse_star*XtX_inv(group_col,group_col));

                if se_group_star > 0 && isfinite(se_group_star)
                    t_star = b_star(group_col)/se_group_star;
                    max_abs_t = max(max_abs_t,abs(t_star));
                end
            end
        end
    end
    max_t_null(p)=max_abs_t;
end

%% ========================= FWER-CORRECTED P VALUES ======================

P_FWER = ones(roi_size,roi_size,num_bands);
for band = 1:num_bands
    for i = 1:roi_size-1
        for j = i+1:roi_size
            abs_t = abs(T_group(i,j,band));
            p_val = (sum(max_t_null>=abs_t)+1)/(num_perms+1);
            P_FWER(i,j,band)=p_val;
            P_FWER(j,i,band)=p_val;
        end
    end
end

%% ============================== OUTPUT ==================================

band_labels = ["Delta","Theta","Alpha","Beta1","Beta2","Beta3","Gamma"];
all_results = table();
row = 1;
for band = 1:num_bands
    for i = 1:roi_size-1
        for j = i+1:roi_size
            all_results.Network(row,1)=string(network_name);
            all_results.Band(row,1)=band_labels(band);
            all_results.BandIndex(row,1)=band;
            all_results.ROI1(row,1)=i;
            all_results.ROI2(row,1)=j;
            all_results.T_Group(row,1)=T_group(i,j,band);
            all_results.P_FWER(row,1)=P_FWER(i,j,band);
            all_results.Beta_Group(row,1)=Beta_group(i,j,band);
            all_results.Beta_CI95_Low(row,1)=Beta_CI_low(i,j,band);
            all_results.Beta_CI95_High(row,1)=Beta_CI_high(i,j,band);
            all_results.Significant(row,1)=P_FWER(i,j,band)<alpha_level;
            row=row+1;
        end
    end
end

sig_results = all_results(all_results.Significant,:);
fprintf('\n=== FWER-SIGNIFICANT ADJUSTED RESULTS ===\n');
disp(sig_results);

base = lower(char(network_name));
writetable(all_results,fullfile(output_folder,sprintf('%s_freedman_lane_all_results.xlsx',base)));
writetable(sig_results,fullfile(output_folder,sprintf('%s_freedman_lane_significant_results.xlsx',base)));

save(fullfile(output_folder,sprintf('%s_freedman_lane_results.mat',base)), ...
    'T_group','P_FWER','Beta_group','Beta_CI_low','Beta_CI_high', ...
    'max_t_null','all_results','sig_results','network_name','roi_size', ...
    'num_bands','num_perms','alpha_level','ci_level','rng_seed', ...
    'G','C','X_full','X_red','-v7.3');

fprintf('\nDone. Results saved to: %s\n',output_folder);

%% ============================= LOCAL FUNCTIONS ==========================

function out_id = extract_subject_id(filename_stem,id_regex)
    filename_stem = string(filename_stem);
    tokens = regexp(char(filename_stem),char(id_regex),'match');
    if numel(tokens) ~= 1
        error('Could not uniquely extract an ID from filename "%s" using regex "%s".', ...
            filename_stem,id_regex);
    end
    out_id = string(tokens{1});
end

function ids_norm = normalize_ids(ids)
    ids_norm = lower(strtrim(string(ids)));
end

function assert_unique_ids(ids,label)
    if any(strlength(ids)==0)
        error('Empty participant ID detected in %s.',label);
    end
    [u,~,ic] = unique(ids);
    counts = accumarray(ic,1);
    dup = u(counts>1);
    if ~isempty(dup)
        error('Duplicate participant ID(s) in %s: %s',label,strjoin(dup,', '));
    end
end

function validate_connectivity_matrix(raw,roi_size,num_bands,filename)
    expected_rows = roi_size*num_bands;
    if size(raw,1)<expected_rows || size(raw,2)<roi_size
        error('Unexpected matrix size in %s. Expected at least %d x %d.', ...
            filename,expected_rows,roi_size);
    end
end
