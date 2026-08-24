%% 03_bpaq_correlations_fdr.m
% Brain-behavior correlation analysis for the five connectivity findings
% surviving FWER correction in the primary CCN analysis.
%
% Computes:
% - 25 Pearson correlations (5 connections x BPAQ total + 4 subscales)
% - uncorrected two-tailed p values
% - Benjamini-Hochberg FDR-adjusted q values across all 25 tests
% - 95% confidence intervals for r using Fisher's r-to-z transformation
%
% Participant-level data are NOT included in this repository.
%
% Tested with MATLAB R2022a.

clear; clc;

%% ============================ USER SETTINGS ============================

data_file     = "PATH_TO_ANALYSIS_TABLE.xlsx";
output_folder = fullfile(pwd,"results");
ci_level      = 0.95;

% Column names expected in the analysis table.
bpaq_vars = {'Physical_AG','Verbal_AG','Anger','Hostility','BPAQ'};
connectivity_vars = { ...
    'lAI_rAI', ...
    'lIFJ_rIFJ', ...
    'lDLPFC_rIFJ', ...
    'lAI_rDLPFC', ...
    'lAI_rRLPFC' ...
    };

group_var = 'group';

if ~exist(output_folder,'dir')
    mkdir(output_folder);
end

%% =============================== LOAD DATA ==============================

dat = readtable(data_file,'VariableNamingRule','preserve');
required_vars = [bpaq_vars connectivity_vars {group_var}];

for k = 1:numel(required_vars)
    if ~ismember(required_vars{k},dat.Properties.VariableNames)
        error('Required variable "%s" was not found in the analysis table.',required_vars{k});
    end
end

% Convert analysis columns to numeric when needed.
for k = 1:numel(bpaq_vars)
    dat.(bpaq_vars{k}) = to_numeric(dat.(bpaq_vars{k}),bpaq_vars{k});
end
for k = 1:numel(connectivity_vars)
    dat.(connectivity_vars{k}) = to_numeric(dat.(connectivity_vars{k}),connectivity_vars{k});
end

%% ============================ 25 CORRELATIONS ===========================

results = table();
row = 1;

for c = 1:numel(connectivity_vars)
    for b = 1:numel(bpaq_vars)

        x = dat.(bpaq_vars{b});
        y = dat.(connectivity_vars{c});
        keep = isfinite(x) & isfinite(y);
        n_here = sum(keep);

        if n_here < 4
            error('Fewer than four complete observations for %s x %s.', ...
                  connectivity_vars{c},bpaq_vars{b});
        end

        [r_val,p_val] = corr(x(keep),y(keep),'Type','Pearson','Rows','complete');
        [r_lo,r_hi] = pearson_r_ci(r_val,n_here,ci_level);

        results.Connectivity(row,1) = string(connectivity_vars{c});
        results.BPAQ_Measure(row,1) = string(bpaq_vars{b});
        results.r(row,1) = r_val;
        results.CI95_Low(row,1) = r_lo;
        results.CI95_High(row,1) = r_hi;
        results.P_Raw(row,1) = p_val;
        results.N(row,1) = n_here;
        row = row+1;
    end
end

% Benjamini-Hochberg FDR correction across all 25 tests.
% Uses mafdr when available; otherwise uses an equivalent local BH routine.
if exist('mafdr','file') == 2
    results.Q_FDR = mafdr(results.P_Raw,'BHFDR',true);
else
    results.Q_FDR = bh_adjust(results.P_Raw);
end

results = sortrows(results,{'Q_FDR','P_Raw'},{'ascend','ascend'});

fprintf('\n=== ALL 25 CORRELATIONS ===\n');
disp(results);

fprintf('\n=== FDR-SIGNIFICANT CORRELATIONS (q < .05) ===\n');
disp(results(results.Q_FDR < .05,:));

writetable(results,fullfile(output_folder,'bpaq_correlations_25_FDR_with_CI.xlsx'));
save(fullfile(output_folder,'bpaq_correlations_25_FDR_with_CI.mat'), ...
     'results','ci_level','-v7.3');

%% ================== TARGET ASSOCIATION AND OPTIONAL FIGURE ==============

x = dat.Physical_AG;
y = dat.lDLPFC_rIFJ;
group = categorical(dat.(group_var));

keep = isfinite(x) & isfinite(y);
x = x(keep); y = y(keep); group = group(keep);

[r_target,p_target] = corr(x,y,'Type','Pearson');
[r_target_lo,r_target_hi] = pearson_r_ci(r_target,numel(x),ci_level);

idx_target = results.Connectivity == "lDLPFC_rIFJ" & ...
             results.BPAQ_Measure == "Physical_AG";
if nnz(idx_target) ~= 1
    error('Could not uniquely identify the target correlation in the results table.');
end
q_target = results.Q_FDR(idx_target);

fprintf('\nTarget association: Physical Aggression x lDLPFC-rIFJ\n');
fprintf('r = %.5f | 95%% CI [%.5f, %.5f] | raw p = %.8f | FDR q = %.8f\n', ...
        r_target,r_target_lo,r_target_hi,p_target,q_target);

% Optional visualization. Group categories are used only for point display;
% the reported correlation is calculated across the full sample.
figure('Color','w'); hold on;
gstr = string(group);
g_high = strcmpi(gstr,'High-EXT') | strcmpi(gstr,'EXT');
g_low  = strcmpi(gstr,'Low-EXT')  | strcmpi(gstr,'Ctrl');

scatter(x(g_high),y(g_high),60,'filled');
scatter(x(g_low), y(g_low), 60,'filled');

mdl = fitlm(x,y);
xx = linspace(min(x),max(x),100)';
[yhat,y_ci] = predict(mdl,xx);
plot(xx,yhat,'LineWidth',1.8);
fill([xx;flipud(xx)],[y_ci(:,1);flipud(y_ci(:,2))], ...
     [0.7 0.7 0.7],'FaceAlpha',0.20,'EdgeColor','none');

xlabel('Physical Aggression');
ylabel('Left DLPFC–Right IFJ connectivity');
legend({'High-EXT','Low-EXT'},'Location','best');
box off;

fig_file = fullfile(output_folder,'physical_aggression_lDLPFC_rIFJ.png');
exportgraphics(gcf,fig_file,'Resolution',300);

fprintf('\nDone. Results saved to: %s\n',output_folder);

%% ============================= LOCAL FUNCTIONS ==========================

function x = to_numeric(x,var_name)
    if isnumeric(x)
        x = double(x);
        return;
    end
    x = str2double(string(x));
    if any(~isfinite(x))
        error('Variable "%s" contains missing or nonnumeric values.',var_name);
    end
end

function [r_low,r_high] = pearson_r_ci(r,n,ci_level)
    if n <= 3
        r_low = NaN; r_high = NaN;
        return;
    end
    r = max(min(r,1-eps),-1+eps);
    z = atanh(r);
    se_z = 1/sqrt(n-3);
    zcrit = norminv(1-(1-ci_level)/2);
    r_low  = tanh(z-zcrit*se_z);
    r_high = tanh(z+zcrit*se_z);
end

function q = bh_adjust(p)
% Standard Benjamini-Hochberg adjusted p values.
    p = p(:);
    m = numel(p);
    [p_sorted,order] = sort(p,'ascend');
    q_sorted = p_sorted .* m ./ (1:m)';
    q_sorted = flipud(cummin(flipud(q_sorted)));
    q_sorted = min(q_sorted,1);
    q = nan(size(p));
    q(order) = q_sorted;
end
