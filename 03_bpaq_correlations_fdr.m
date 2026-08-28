%% 03_bpaq_correlations_fdr.m
% Recomputes the 25 BPAQ correlations and plots the manuscript association
% between left DLPFC-right IFJ beta1 connectivity and BPAQ Physical Aggression.
% Participant-level data are not included in the public repository.
%
% Outputs:
%   PNG - 600 dpi
%   PDF - vector
%   EPS - vector

clear;
clc;
close all;


%% =========================================================
%% PATHS
%% =========================================================

script_path = mfilename('fullpath');

if isempty(script_path)
    code_dir = pwd;
else
    code_dir = fileparts(script_path);
end
repo_root = fileparts(code_dir);
data_file = fullfile(repo_root,'data','analysis_table.xlsx');

outdir = fullfile(repo_root,'results','figures');

if ~exist(outdir,'dir')
    mkdir(outdir);
end

if ~isfile(data_file)
    error('Could not find: %s',data_file);
end


%% =========================================================
%% LOAD DATA
%% =========================================================

% Expected columns in analysis_table.xlsx:
%   group, BPAQ, Physical_AG, Verbal_AG, Anger, Hostility,
%   lDLPFC_rIFJ, lIFJ_rIFJ, lAI_rAI, lAI_rDLPFC, lAI_rRLPFC

D = readtable(data_file);


%% =========================================================
%% VARIABLES
%% =========================================================

conn_names = { ...
    'lDLPFC_rIFJ', ...
    'lIFJ_rIFJ', ...
    'lAI_rAI', ...
    'lAI_rDLPFC', ...
    'lAI_rRLPFC'};

bpaq_names = { ...
    'BPAQ', ...
    'Physical_AG', ...
    'Verbal_AG', ...
    'Anger', ...
    'Hostility'};


%% =========================================================
%% RECOMPUTE ALL 25 CORRELATIONS
%% =========================================================

r_all  = zeros(25,1);
p_all  = zeros(25,1);

ci_lo = zeros(25,1);
ci_hi = zeros(25,1);

conn_col = cell(25,1);
bpaq_col = cell(25,1);

row = 0;

for c = 1:numel(conn_names)

    for b = 1:numel(bpaq_names)

        row = row + 1;

        x = D.(conn_names{c});
        y = D.(bpaq_names{b});

        ok = isfinite(x) & isfinite(y);

        x = x(ok);
        y = y(ok);

        [r,p] = corr( ...
            x, ...
            y, ...
            'Type','Pearson');

        [lo,hi] = fisher_r_ci( ...
            r, ...
            numel(x), ...
            0.95);

        r_all(row) = r;
        p_all(row) = p;

        ci_lo(row) = lo;
        ci_hi(row) = hi;

        conn_col{row} = conn_names{c};
        bpaq_col{row} = bpaq_names{b};

    end

end


%% =========================================================
%% BENJAMINI-HOCHBERG FDR
%% =========================================================

q_all = bh_fdr(p_all);


%% =========================================================
%% SAVE FULL CORRELATION RESULTS
%% =========================================================

Results = table( ...
    string(conn_col), ...
    string(bpaq_col), ...
    r_all, ...
    ci_lo, ...
    ci_hi, ...
    p_all, ...
    q_all, ...
    'VariableNames', { ...
    'Connectivity', ...
    'BPAQ_Measure', ...
    'r', ...
    'CI95_Low', ...
    'CI95_High', ...
    'Raw_p', ...
    'FDR_q'});

results_dir = fullfile(repo_root,'results');

if ~exist(results_dir,'dir')
    mkdir(results_dir);
end

writetable( ...
    Results, ...
    fullfile( ...
    results_dir, ...
    'correlation_results_25_FDR_recomputed.xlsx'));


%% =========================================================
%% SELECT MANUSCRIPT ASSOCIATION
%% =========================================================

x = D.lDLPFC_rIFJ;
y = D.Physical_AG;

valid = isfinite(x) & isfinite(y);

x = x(valid);
y = y(valid);


%% =========================================================
%% GROUP INFORMATION
%% =========================================================

if ismember('group',D.Properties.VariableNames)

    group = string(D.group(valid));

else

    group = repmat("",sum(valid),1);

end


%% =========================================================
%% GET CORRELATION STATISTICS
%% =========================================================

idx = find( ...
    strcmp(conn_col,'lDLPFC_rIFJ') & ...
    strcmp(bpaq_col,'Physical_AG'), ...
    1);

r  = r_all(idx);
lo = ci_lo(idx);
hi = ci_hi(idx);
q  = q_all(idx);


%% =========================================================
%% OLS REGRESSION LINE
%% =========================================================

n = numel(x);

X = [ones(n,1) x];

beta = X \ y;

xgrid = linspace( ...
    min(x), ...
    max(x), ...
    200)';

yhat = beta(1) + beta(2) * xgrid;


%% =========================================================
%% 95% CONFIDENCE BAND FOR MEAN FITTED RESPONSE
%% =========================================================

resid = y - X*beta;

s2 = sum(resid.^2) / (n - 2);

Sxx = sum((x - mean(x)).^2);

se_mean = sqrt( ...
    s2 * ...
    ( ...
        1/n + ...
        (xgrid - mean(x)).^2 / Sxx ...
    ));

tcrit = tinv(0.975,n-2);

ylo = yhat - tcrit * se_mean;

yhi = yhat + tcrit * se_mean;


%% =========================================================
%% CREATE FIGURE
%% =========================================================

fig = figure( ...
    'Color','w', ...
    'Position',[100 100 800 620]);

fig.Renderer = 'painters';

ax = axes(fig);

hold(ax,'on');


%% =========================================================
%% COLORS
%% =========================================================

% Very light pastel purple confidence band
band_color = [0.94 0.91 0.97];

% Pastel blue
low_color = [0.55 0.74 0.92];

% Pastel purple-pink
high_color = [0.78 0.60 0.84];

% Regression line
line_color = [0.40 0.29 0.53];


%% =========================================================
%% REGRESSION CONFIDENCE BAND
%% =========================================================

% HandleVisibility='off' prevents the CI band from appearing
% in the legend as "data1".

patch( ...
    ax, ...
    [xgrid; flipud(xgrid)], ...
    [ylo; flipud(yhi)], ...
    band_color, ...
    'EdgeColor','none', ...
    'HandleVisibility','off');


%% =========================================================
%% REGRESSION LINE
%% =========================================================

% HandleVisibility='off' prevents the regression line
% from appearing in the legend as "data2".

plot( ...
    ax, ...
    xgrid, ...
    yhat, ...
    '-', ...
    'Color',line_color, ...
    'LineWidth',2.4, ...
    'HandleVisibility','off');


%% =========================================================
%% GROUP IDENTIFICATION
%% =========================================================

is_low  = strcmpi(group,'Low-EXT');

is_high = strcmpi(group,'High-EXT');

is_other = ~is_low & ~is_high;


%% =========================================================
%% SCATTER POINTS
%% =========================================================

% Marker size increased from 44 to 70.

hLow = scatter( ...
    ax, ...
    x(is_low), ...
    y(is_low), ...
    70, ...
    low_color, ...
    'filled', ...
    'MarkerEdgeColor','white', ...
    'LineWidth',0.7, ...
    'DisplayName','Low-EXT');


hHigh = scatter( ...
    ax, ...
    x(is_high), ...
    y(is_high), ...
    70, ...
    high_color, ...
    'filled', ...
    'MarkerEdgeColor','white', ...
    'LineWidth',0.7, ...
    'DisplayName','High-EXT');


%% =========================================================
%% OPTIONAL UNIDENTIFIED PARTICIPANTS
%% =========================================================

if any(is_other)

    scatter( ...
        ax, ...
        x(is_other), ...
        y(is_other), ...
        70, ...
        [0.55 0.55 0.58], ...
        'filled', ...
        'MarkerEdgeColor','white', ...
        'LineWidth',0.7, ...
        'HandleVisibility','off');

end


%% =========================================================
%% AXIS LABELS
%% =========================================================

xlabel( ...
    ax, ...
    'Left DLPFC-right IFJ beta1 connectivity', ...
    'FontSize',12);


ylabel( ...
    ax, ...
    'BPAQ Physical Aggression score', ...
    'FontSize',12);


%% =========================================================
%% TITLE
%% =========================================================

title( ...
    ax, ...
    'Left DLPFC-right IFJ Beta1 Connectivity and BPAQ Physical Aggression', ...
    'FontWeight','bold', ...
    'FontSize',14);


%% =========================================================
%% AXIS STYLE
%% =========================================================

ax.Box = 'off';

ax.FontSize = 11;

ax.LineWidth = 0.9;

grid(ax,'on');

ax.GridAlpha = 0.12;


%% =========================================================
%% STATISTICAL ANNOTATION
%% =========================================================

if q < 0.001

    qtxt = 'q < .001';

else

    qtxt = sprintf('q = %.3f',q);

end


ann = sprintf( ...
    'r = %.2f, 95%% CI [%.2f, %.2f], %s', ...
    r, ...
    lo, ...
    hi, ...
    qtxt);


text( ...
    ax, ...
    0.04, ...
    0.95, ...
    ann, ...
    'Units','normalized', ...
    'VerticalAlignment','top', ...
    'FontSize',11, ...
    'Color',[0.25 0.23 0.29]);


%% =========================================================
%% LEGEND
%% =========================================================

% Only the two participant groups appear in the legend.

legend( ...
    ax, ...
    [hLow hHigh], ...
    {'Low-EXT','High-EXT'}, ...
    'Location','northeast', ...
    'Box','off', ...
    'FontSize',10.5);


%% =========================================================
%% EXPORT
%% =========================================================

basename = ...
    'correlation_lDLPFC_rIFJ_BPAQ_PhysicalAggression';


% High-resolution PNG
exportgraphics( ...
    fig, ...
    fullfile(outdir,[basename '.png']), ...
    'Resolution',600);


% Vector PDF
exportgraphics( ...
    fig, ...
    fullfile(outdir,[basename '.pdf']), ...
    'ContentType','vector');


% Vector EPS
print( ...
    fig, ...
    fullfile(outdir,[basename '.eps']), ...
    '-depsc', ...
    '-painters');


fprintf('\nCorrelation plot saved successfully.\n');
fprintf('Output folder:\n%s\n\n',outdir);


%% =========================================================
%% LOCAL FUNCTIONS
%% =========================================================

function [lo,hi] = fisher_r_ci(r,n,level)

    if n <= 3 || abs(r) >= 1

        lo = NaN;
        hi = NaN;

        return;

    end

    z = atanh(r);

    se = 1 / sqrt(n-3);

    alpha = 1-level;

    zcrit = ...
        -sqrt(2) * erfcinv(2*(1-alpha/2));

    lo = tanh(z - zcrit*se);

    hi = tanh(z + zcrit*se);

end


function q = bh_fdr(p)

    % Standard Benjamini-Hochberg adjusted p-values

    p = p(:);

    m = numel(p);

    [ps,ord] = sort(p);

    qs = ps .* m ./ (1:m)';

    qs = flipud( ...
        cummin( ...
            flipud(qs)));

    qs = min(qs,1);

    q = zeros(m,1);

    q(ord) = qs;

end