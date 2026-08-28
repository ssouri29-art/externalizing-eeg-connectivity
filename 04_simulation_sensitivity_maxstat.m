%% 04_simulation_sensitivity_maxstat.m
% Simulation-based sensitivity analysis matched to the primary max-|t|
% permutation/FWER procedure used in the manuscript.
%
% This is a post-hoc sensitivity analysis for the fixed dataset and
% inferential pipeline. It is NOT an a priori power analysis.
%
% For each network, the observed group mean is removed feature-by-feature,
% participant-level residual vectors are bootstrap-resampled, and a single
% standardized between-group effect is injected into a randomly selected
% edge x frequency-band test. Each simulated dataset is analyzed with the
% same equal-variance two-sample t statistics and max-|t| FWER correction
% as the primary analysis.
%
% Final manuscript settings:
%   1,000 Monte Carlo datasets per effect size
%   5,000 label permutations per simulated dataset
%
% Tested with MATLAB R2022a.

clear;
clc;

%% ============================ USER SETTINGS ============================

networks_to_run = ["CCN","DMN"];
d_grid = [0.40 0.60 0.80 1.00 1.20 1.40 1.60 1.80 2.00];
num_sims  = 1000;
num_perms = 5000;
alpha_level = 0.05;
target_power = 0.80;
rng_seed = 20260825;
target_mode = "random_all_tests";

% Optional whole-family null diagnostic. This is not used in the manuscript
% effect-size curve itself; increase num_null_sims for a more precise check.
run_null_fwer_check = true;
num_null_sims = 250;

save_simulation_details = true;

%% ================================ PATHS ================================

script_path = mfilename('fullpath');
if isempty(script_path)
    code_dir = pwd;
else
    code_dir = fileparts(script_path);
end
repo_root = fileparts(code_dir);
data_root = fullfile(repo_root,"data");
output_root = fullfile(repo_root,"results","simulation");
if ~exist(output_root,'dir'), mkdir(output_root); end

rng(rng_seed,'twister');

fprintf('\n============================================================\n');
fprintf('SIMULATION-BASED MAX-|t| FWER SENSITIVITY ANALYSIS\n');
fprintf('Monte Carlo simulations/effect: %d\n',num_sims);
fprintf('Permutations/simulation:        %d\n',num_perms);
fprintf('============================================================\n');

%% ================================= RUN =================================

for net_idx = 1:numel(networks_to_run)
    network_name = upper(string(networks_to_run(net_idx)));

    switch network_name
        case "CCN"
            roi_size = 11;
            high_folder = fullfile(data_root,"CCN","high");
            low_folder  = fullfile(data_root,"CCN","low");
        case "DMN"
            roi_size = 7;
            high_folder = fullfile(data_root,"DMN","high");
            low_folder  = fullfile(data_root,"DMN","low");
        otherwise
            error('Unknown network: %s',network_name);
    end

    num_bands = 7;
    band_labels = ["Delta","Theta","Alpha","Beta1","Beta2","Beta3","Gamma"];

    fprintf('\n------------------------------------------------------------\n');
    fprintf('NETWORK: %s\n',network_name);
    fprintf('------------------------------------------------------------\n');

    [Y,feature_map,n_high,n_low] = load_feature_matrix( ...
        high_folder,low_folder,roi_size,num_bands,band_labels);

    n_total = n_high+n_low;
    n_tests = size(Y,2);

    fprintf('High-EXT: %d | Low-EXT: %d | Total: %d\n',n_high,n_low,n_total);
    fprintf('Unique edge x band tests: %d\n',n_tests);

    %% Empirical null background
    group = [ones(n_high,1); zeros(n_low,1)];
    Y_null = zeros(size(Y));
    mu_high = mean(Y(group==1,:),1);
    mu_low  = mean(Y(group==0,:),1);
    Y_null(group==1,:) = Y(group==1,:)-mu_high;
    Y_null(group==0,:) = Y(group==0,:)-mu_low;

    null_sd = std(Y_null,0,1);
    bad_sd = ~isfinite(null_sd) | null_sd<=eps;
    if any(bad_sd)
        error('%d features have zero/non-finite residual SD.',sum(bad_sd));
    end

    Z_null = Y_null./null_sd;
    Z_null = Z_null-mean(Z_null,1);

    %% Pre-generate Monte Carlo ingredients
    boot_indices = randi(n_total,num_sims,n_total);

    switch target_mode
        case "random_all_tests"
            target_indices = randi(n_tests,num_sims,1);
        otherwise
            error('Unsupported target_mode: %s',target_mode);
    end

    perm_masks = generate_group_masks(num_perms,n_total,n_high);

    %% Optional null FWER diagnostic
    null_fwer_rate = NaN;
    if run_null_fwer_check
        fprintf('Running null FWER diagnostic (%d simulations)...\n',num_null_sims);
        null_reject = false(num_null_sims,1);
        for s = 1:num_null_sims
            idx = randi(n_total,1,n_total);
            Ysim0 = Z_null(idx,:);
            t_obs_all = pooled_t_all(Ysim0(1:n_high,:),Ysim0(n_high+1:end,:));
            max_obs = max(abs(t_obs_all));
            max_t_perm = permutation_max_t(Ysim0,perm_masks,n_high,n_low);
            p_family = (sum(max_t_perm>=max_obs)+1)/(num_perms+1);
            null_reject(s) = p_family<alpha_level;
        end
        null_fwer_rate = mean(null_reject);
        fprintf('Empirical null family-wise rejection rate: %.3f\n',null_fwer_rate);
    end

    %% Effect-injection simulations
    n_d = numel(d_grid);
    detected = false(num_sims,n_d);
    corrected_p = nan(num_sims,n_d);
    realized_d = nan(num_sims,n_d);
    target_test_used = nan(num_sims,n_d);

    fprintf('\nRunning effect-injection simulations...\n');
    for di = 1:n_d
        d_true = d_grid(di);
        fprintf('\n%s: d = %.2f\n',network_name,d_true);

        for s = 1:num_sims
            if mod(s,100)==0 || s==1
                fprintf('  simulation %d / %d\n',s,num_sims);
            end

            idx = boot_indices(s,:);
            Ysim = Z_null(idx,:);
            target = target_indices(s);
            target_test_used(s,di) = target;

            % Symmetric shift: expected High-EXT minus Low-EXT = -d_true.
            Ysim(1:n_high,target) = Ysim(1:n_high,target)-d_true/2;
            Ysim(n_high+1:end,target) = Ysim(n_high+1:end,target)+d_true/2;

            t_obs_all = pooled_t_all(Ysim(1:n_high,:),Ysim(n_high+1:end,:));
            t_target = t_obs_all(target);
            realized_d(s,di) = pooled_d(Ysim(1:n_high,target),Ysim(n_high+1:end,target));

            max_t_perm = permutation_max_t(Ysim,perm_masks,n_high,n_low);
            p_corr = (sum(max_t_perm>=abs(t_target))+1)/(num_perms+1);
            corrected_p(s,di)=p_corr;
            detected(s,di)=p_corr<alpha_level;
        end
    end

    %% Summaries
    power_est = mean(detected,1);
    power_ci_low = nan(1,n_d);
    power_ci_high = nan(1,n_d);
    for di = 1:n_d
        [power_ci_low(di),power_ci_high(di)] = ...
            wilson_ci(sum(detected(:,di)),num_sims,0.95);
    end

    mean_realized_d = mean(realized_d,1);
    sd_realized_d = std(realized_d,0,1);
    power_for_interp = cummax(power_est);
    d80 = estimate_d_at_power(d_grid,power_for_interp,target_power);

    Results = table(d_grid(:),power_est(:),power_ci_low(:),power_ci_high(:), ...
        mean_realized_d(:),sd_realized_d(:), ...
        'VariableNames',{'Injected_Cohen_d','Estimated_Power','Power_CI95_Low', ...
        'Power_CI95_High','Mean_Realized_d','SD_Realized_d'});

    fprintf('\n=== %s SIMULATION SENSITIVITY CURVE ===\n',network_name);
    disp(Results);
    fprintf('Estimated Cohen''s d for %.0f%% detection probability: %.3f\n', ...
        100*target_power,d80);

    net_base = lower(char(network_name));
    writetable(Results,fullfile(output_root,sprintf('%s_simulation_power_curve.xlsx',net_base)));

    if save_simulation_details
        save(fullfile(output_root,sprintf('%s_simulation_power_results.mat',net_base)), ...
            'Results','d_grid','power_est','power_ci_low','power_ci_high','d80', ...
            'target_power','detected','corrected_p','realized_d','target_test_used', ...
            'feature_map','null_fwer_rate','num_sims','num_perms','alpha_level', ...
            'rng_seed','n_high','n_low','n_total','n_tests','network_name','target_mode','-v7.3');
    else
        save(fullfile(output_root,sprintf('%s_simulation_power_results.mat',net_base)), ...
            'Results','d_grid','power_est','power_ci_low','power_ci_high','d80', ...
            'target_power','feature_map','null_fwer_rate','num_sims','num_perms', ...
            'alpha_level','rng_seed','n_high','n_low','n_total','n_tests', ...
            'network_name','target_mode','-v7.3');
    end
end

fprintf('\nAll requested networks finished. Results: %s\n',output_root);

%% ============================= LOCAL FUNCTIONS ==========================

function [Y,feature_map,n_high,n_low] = load_feature_matrix( ...
    high_folder,low_folder,roi_size,num_bands,band_labels)

    high_files = dir(fullfile(high_folder,'*.txt'));
    low_files  = dir(fullfile(low_folder,'*.txt'));
    if isempty(high_files), error('No participant .txt files found in %s.',high_folder); end
    if isempty(low_files),  error('No participant .txt files found in %s.',low_folder); end

    [~,ord]=sort({high_files.name}); high_files=high_files(ord);
    [~,ord]=sort({low_files.name});  low_files=low_files(ord);

    n_high=numel(high_files); n_low=numel(low_files); n_total=n_high+n_low;
    n_edges=roi_size*(roi_size-1)/2;
    n_tests=n_edges*num_bands;
    Y=nan(n_total,n_tests);

    Band=strings(n_tests,1); BandIndex=nan(n_tests,1);
    ROI1=nan(n_tests,1); ROI2=nan(n_tests,1);
    f=0;
    for b=1:num_bands
        for i=1:roi_size-1
            for j=i+1:roi_size
                f=f+1;
                Band(f)=band_labels(b); BandIndex(f)=b; ROI1(f)=i; ROI2(f)=j;
            end
        end
    end
    feature_map=table((1:n_tests)',Band,BandIndex,ROI1,ROI2, ...
        'VariableNames',{'FeatureIndex','Band','BandIndex','ROI1','ROI2'});

    all_files=[high_files;low_files];
    for s=1:n_total
        raw=readmatrix(fullfile(all_files(s).folder,all_files(s).name));
        expected_rows=roi_size*num_bands;
        if size(raw,1)<expected_rows || size(raw,2)<roi_size
            error('Unexpected matrix size in %s.',all_files(s).name);
        end
        f=0;
        for b=1:num_bands
            rows=(b-1)*roi_size+(1:roi_size);
            M=raw(rows,1:roi_size);
            for i=1:roi_size-1
                for j=i+1:roi_size
                    f=f+1;
                    Y(s,f)=M(i,j);
                end
            end
        end
    end
    if any(~isfinite(Y),'all')
        error('Non-finite values found in connectivity feature matrix.');
    end
end

function masks = generate_group_masks(num_perms,n_total,n_high)
    masks=zeros(num_perms,n_total);
    for p=1:num_perms
        idx=randperm(n_total,n_high);
        masks(p,idx)=1;
    end
end

function t = pooled_t_all(Xhigh,Xlow)
    n1=size(Xhigh,1); n2=size(Xlow,1);
    m1=mean(Xhigh,1); m2=mean(Xlow,1);
    v1=var(Xhigh,0,1); v2=var(Xlow,0,1);
    sp2=((n1-1).*v1+(n2-1).*v2)./(n1+n2-2);
    se=sqrt(sp2.*(1/n1+1/n2));
    t=(m1-m2)./se;
    t(~isfinite(t))=0;
end

function d = pooled_d(x1,x2)
    n1=numel(x1); n2=numel(x2);
    sp2=((n1-1)*var(x1,0)+(n2-1)*var(x2,0))/(n1+n2-2);
    if sp2<=0 || ~isfinite(sp2)
        d=NaN;
    else
        d=(mean(x1)-mean(x2))/sqrt(sp2);
    end
end

function max_t = permutation_max_t(Y,masks,n_high,n_low)
    Y2=Y.^2;
    total_sum=sum(Y,1); total_ss=sum(Y2,1);
    sum_high=masks*Y; ss_high=masks*Y2;
    sum_low=total_sum-sum_high; ss_low=total_ss-ss_high;
    mean_high=sum_high./n_high; mean_low=sum_low./n_low;
    var_high=(ss_high-n_high.*mean_high.^2)./(n_high-1);
    var_low=(ss_low-n_low.*mean_low.^2)./(n_low-1);
    var_high(var_high<0 & var_high>-1e-12)=0;
    var_low(var_low<0 & var_low>-1e-12)=0;
    sp2=((n_high-1).*var_high+(n_low-1).*var_low)./(n_high+n_low-2);
    se=sqrt(sp2.*(1/n_high+1/n_low));
    T=(mean_high-mean_low)./se;
    T(~isfinite(T))=0;
    max_t=max(abs(T),[],2);
end

function [lo,hi] = wilson_ci(k,n,level)
    alpha=1-level;
    z=-sqrt(2)*erfcinv(2*(1-alpha/2));
    phat=k/n;
    denom=1+z^2/n;
    center=(phat+z^2/(2*n))/denom;
    half=z*sqrt(phat*(1-phat)/n+z^2/(4*n^2))/denom;
    lo=max(0,center-half);
    hi=min(1,center+half);
end

function d_star = estimate_d_at_power(d_grid,power_curve,target_power)
    d_grid=d_grid(:); power_curve=power_curve(:);
    idx_hi=find(power_curve>=target_power,1,'first');
    if isempty(idx_hi), d_star=NaN; return; end
    if idx_hi==1, d_star=d_grid(1); return; end
    idx_lo=idx_hi-1;
    d1=d_grid(idx_lo); d2=d_grid(idx_hi);
    p1=power_curve(idx_lo); p2=power_curve(idx_hi);
    if p2<=p1
        d_star=d2;
    else
        d_star=d1+(target_power-p1)*(d2-d1)/(p2-p1);
    end
end
