%% 01_primary_maxstat_fwer_with_heatmaps.m
% Primary max-|t| FWER analysis with publication-ready 7-band heatmaps.
% Outputs each heatmap figure in:
%   1) PNG, 600 dpi
%   2) PDF, true vector
%   3) EPS, true vector (painters renderer)
%
% Tested with MATLAB R2022a.

clear; clc;

%% ============================ USER SETTINGS ============================

% Choose ONE network per run. The manuscript controls FWER separately
% within CCN and DMN, so run this script once per network.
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
figure_folder = fullfile(output_folder,"figures");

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

num_bands   = 7;
num_perms   = 5000;
alpha_level = 0.05;
ci_level    = 0.95;
rng_seed    = 0;

make_heatmaps = true;
show_heatmap_values = false;  % true = print observed t values inside cells

rng(rng_seed,'twister');

if ~exist(output_folder,'dir'), mkdir(output_folder); end
if ~exist(figure_folder,'dir'), mkdir(figure_folder); end

%% ============================= LOAD FILES ==============================

high_files = dir(fullfile(high_ext_folder,'*.txt'));
low_files  = dir(fullfile(low_ext_folder,'*.txt'));

if isempty(high_files), error('No .txt files found in high_ext_folder.'); end
if isempty(low_files),  error('No .txt files found in low_ext_folder.'); end

[~,idx] = sort({high_files.name}); high_files = high_files(idx);
[~,idx] = sort({low_files.name});  low_files  = low_files(idx);

n_high  = numel(high_files);
n_low   = numel(low_files);
n_total = n_high+n_low;

fprintf('Network: %s\n',network_name);
fprintf('High-EXT: %d | Low-EXT: %d | Total: %d\n',n_high,n_low,n_total);

%% ========================= BUILD 4-D DATA ARRAY =========================

Y4 = zeros(roi_size,roi_size,num_bands,n_total);

fprintf('Reading High-EXT files...\n');
for s = 1:n_high
    raw = readmatrix(fullfile(high_files(s).folder,high_files(s).name));
    validate_connectivity_matrix(raw,roi_size,num_bands,high_files(s).name);
    for band = 1:num_bands
        rows = (band-1)*roi_size+(1:roi_size);
        Y4(:,:,band,s) = raw(rows,1:roi_size);
    end
end

fprintf('Reading Low-EXT files...\n');
for s = 1:n_low
    raw = readmatrix(fullfile(low_files(s).folder,low_files(s).name));
    validate_connectivity_matrix(raw,roi_size,num_bands,low_files(s).name);
    subj_idx = n_high+s;
    for band = 1:num_bands
        rows = (band-1)*roi_size+(1:roi_size);
        Y4(:,:,band,subj_idx) = raw(rows,1:roi_size);
    end
end

G = [ones(n_high,1); zeros(n_low,1)];

%% ===================== OBSERVED TESTS AND EFFECT SIZES ==================

fprintf('Computing observed statistics and effect-size confidence intervals...\n');

T_obs     = zeros(roi_size,roi_size,num_bands);
D_obs     = zeros(roi_size,roi_size,num_bands);
D_CI_low  = nan(roi_size,roi_size,num_bands);
D_CI_high = nan(roi_size,roi_size,num_bands);

for band = 1:num_bands
    for i = 1:roi_size-1
        for j = i+1:roi_size
            y = squeeze(Y4(i,j,band,:));
            y_high = y(G==1);
            y_low  = y(G==0);
            [~,~,~,stats] = ttest2(y_high,y_low,'Vartype','equal');
            t_val = stats.tstat;
            [d_val,d_lo,d_hi] = cohen_d_and_ci(y_high,y_low,t_val,ci_level);

            T_obs(i,j,band)=t_val; T_obs(j,i,band)=t_val;
            D_obs(i,j,band)=d_val; D_obs(j,i,band)=d_val;
            D_CI_low(i,j,band)=d_lo; D_CI_low(j,i,band)=d_lo;
            D_CI_high(i,j,band)=d_hi; D_CI_high(j,i,band)=d_hi;
        end
    end
end

%% ======================= MAX-|T| PERMUTATION TEST =======================

fprintf('Running %d max-|t| permutations...\n',num_perms);
max_t_null = zeros(num_perms,1);

for p = 1:num_perms
    if mod(p,500)==0
        fprintf('Permutation %d / %d\n',p,num_perms);
    end

    perm_idx = randperm(n_total);
    Gp = G(perm_idx);
    max_abs_t = 0;

    for band = 1:num_bands
        for i = 1:roi_size-1
            for j = i+1:roi_size
                y = squeeze(Y4(i,j,band,:));
                t_perm = pooled_t_stat(y(Gp==1),y(Gp==0));
                max_abs_t = max(max_abs_t,abs(t_perm));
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
            abs_t = abs(T_obs(i,j,band));
            p_val = (sum(max_t_null>=abs_t)+1)/(num_perms+1);
            P_FWER(i,j,band)=p_val;
            P_FWER(j,i,band)=p_val;
        end
    end
end

sig_mask = P_FWER<alpha_level;
for band = 1:num_bands
    sig_mask(:,:,band)=triu(sig_mask(:,:,band),1)|triu(sig_mask(:,:,band),1)';
end

%% ============================ OUTPUT TABLES =============================

band_labels = ["Delta","Theta","Alpha","Beta1","Beta2","Beta3","Gamma"];

switch upper(network_name)
    case "CCN"
        roi_labels = {'dACC','lDLPFC','rDLPFC','lRLPFC','rRLPFC', ...
                      'lIFJ','rIFJ','lPPC','rPPC','lAI','rAI'};
    case "DMN"
        roi_labels = {'MPFC','lPCC','rPCC','lPFC','rPFC','lPHG','rPHG'};
end

all_rows = table();
row=1;
for band = 1:num_bands
    for i = 1:roi_size-1
        for j = i+1:roi_size
            all_rows.Network(row,1)=string(network_name);
            all_rows.Band(row,1)=band_labels(band);
            all_rows.BandIndex(row,1)=band;
            all_rows.ROI1(row,1)=i;
            all_rows.ROI2(row,1)=j;
            all_rows.T(row,1)=T_obs(i,j,band);
            all_rows.P_FWER(row,1)=P_FWER(i,j,band);
            all_rows.Cohen_d(row,1)=D_obs(i,j,band);
            all_rows.CI95_Low(row,1)=D_CI_low(i,j,band);
            all_rows.CI95_High(row,1)=D_CI_high(i,j,band);
            all_rows.Significant(row,1)=P_FWER(i,j,band)<alpha_level;
            row=row+1;
        end
    end
end

sig_results = all_rows(all_rows.Significant,:);
fprintf('\n=== FWER-SIGNIFICANT RESULTS ===\n');
disp(sig_results);

base = lower(char(network_name));
writetable(all_rows,fullfile(output_folder,sprintf('%s_primary_all_results.xlsx',base)));
writetable(sig_results,fullfile(output_folder,sprintf('%s_primary_significant_results.xlsx',base)));

save(fullfile(output_folder,sprintf('%s_primary_maxstat_results.mat',base)), ...
    'T_obs','P_FWER','D_obs','D_CI_low','D_CI_high','sig_mask', ...
    'max_t_null','all_rows','sig_results','network_name','roi_size', ...
    'num_bands','num_perms','alpha_level','ci_level','rng_seed','-v7.3');

%% ========================= 7-BAND HEATMAPS ============================

if make_heatmaps
    fprintf('Creating vector-ready 7-band %s heatmaps...\n',network_name);
    plot_7band_heatmaps_vector(T_obs,P_FWER,roi_labels,cellstr(band_labels), ...
        char(network_name),alpha_level,figure_folder,show_heatmap_values);
end

fprintf('\nDone. Results saved to: %s\n',output_folder);

%% ============================= LOCAL FUNCTIONS ==========================

function validate_connectivity_matrix(raw,roi_size,num_bands,filename)
    expected_rows=roi_size*num_bands;
    if size(raw,1)<expected_rows || size(raw,2)<roi_size
        error('Unexpected matrix size in %s. Expected at least %d x %d.', ...
              filename,expected_rows,roi_size);
    end
end

function t_val=pooled_t_stat(x1,x2)
    n1=numel(x1); n2=numel(x2);
    sp2=((n1-1)*var(x1)+(n2-1)*var(x2))/(n1+n2-2);
    if sp2<=0 || ~isfinite(sp2), t_val=0; return; end
    se=sqrt(sp2*(1/n1+1/n2));
    t_val=(mean(x1)-mean(x2))/se;
end

function [d_val,d_low,d_high]=cohen_d_and_ci(x1,x2,t_obs,ci_level)
    n1=numel(x1); n2=numel(x2);
    sp2=((n1-1)*var(x1)+(n2-1)*var(x2))/(n1+n2-2);
    if sp2<=0 || ~isfinite(sp2)
        d_val=NaN; d_low=NaN; d_high=NaN; return;
    end
    d_val=(mean(x1)-mean(x2))/sqrt(sp2);
    [d_low,d_high]=cohen_d_ci_nct(t_obs,n1,n2,ci_level);
end

function [d_low,d_high]=cohen_d_ci_nct(t_obs,n1,n2,ci_level)
    df=n1+n2-2;
    alpha_ci=1-ci_level;
    f_lower=@(delta) nctcdf(t_obs,df,delta)-(1-alpha_ci/2);
    f_upper=@(delta) nctcdf(t_obs,df,delta)-alpha_ci/2;
    try
        delta_low=fzero(f_lower,[-100,100]);
        delta_high=fzero(f_upper,[-100,100]);
    catch
        warning('Could not compute noncentral-t CI for t = %.4f.',t_obs);
        d_low=NaN; d_high=NaN; return;
    end
    scale=sqrt(1/n1+1/n2);
    d_low=delta_low*scale; d_high=delta_high*scale;
    if d_low>d_high, [d_low,d_high]=deal(d_high,d_low); end
end

function plot_7band_heatmaps_vector(T_obs,P_FWER,roi_labels,band_labels,network_name,alpha_level,figure_folder,show_values)
% TRUE-VECTOR HEATMAPS:
% Each heatmap cell is a MATLAB rectangle object, rather than imagesc.
% This prevents the colored matrix itself from being rasterized in PDF/EPS.

    n_roi=size(T_obs,1);
    n_bands=size(T_obs,3);
    upper=triu(true(n_roi),1);

    max_abs_t=0;
    for b=1:n_bands
        T=squeeze(T_obs(:,:,b));
        max_abs_t=max(max_abs_t,max(abs(T(upper)),[],'omitnan'));
    end
    if ~isfinite(max_abs_t) || max_abs_t==0, max_abs_t=1; end

    cmap=pastel_blue_purple(256);

    fig=figure('Color','w','Position',[60 60 1500 820]);
    fig.Renderer='painters';
    tl=tiledlayout(fig,2,4,'TileSpacing','compact','Padding','compact');

    for b=1:n_bands
        ax=nexttile(tl,b);
        hold(ax,'on');
        axis(ax,'equal');
        ax.Color=[0.985 0.985 0.99];

        T=squeeze(T_obs(:,:,b));
        P=squeeze(P_FWER(:,:,b));

        for i=1:n_roi-1
            for j=i+1:n_roi
                val=T(i,j);
                if ~isfinite(val), continue; end
                rgb=value_to_rgb(val,-max_abs_t,max_abs_t,cmap);
                rectangle(ax,'Position',[j-0.5 i-0.5 1 1], ...
                    'FaceColor',rgb,'EdgeColor',[0.96 0.96 0.98],'LineWidth',0.45);

                if show_values
                    text(ax,j,i,sprintf('%.2f',val), ...
                        'HorizontalAlignment','center','VerticalAlignment','middle', ...
                        'FontSize',6.5,'Color',[0.18 0.16 0.24]);
                end

                if P(i,j)<alpha_level
                    rectangle(ax,'Position',[j-0.49 i-0.49 0.98 0.98], ...
                        'FaceColor','none','EdgeColor',[0.25 0.16 0.36],'LineWidth',2.1);
                    text(ax,j,i,'*','HorizontalAlignment','center', ...
                        'VerticalAlignment','middle','FontSize',16,'FontWeight','bold', ...
                        'Color',[0.18 0.10 0.28]);
                end
            end
        end

        xlim(ax,[0.5 n_roi+0.5]); ylim(ax,[0.5 n_roi+0.5]);
        ax.YDir='reverse';
        ax.XTick=1:n_roi; ax.YTick=1:n_roi;
        ax.XTickLabel=roi_labels; ax.YTickLabel=roi_labels;
        ax.TickLabelInterpreter='none';
        ax.FontSize=8.5; ax.LineWidth=0.8; ax.TickLength=[0 0];
        xtickangle(ax,45);
        title(ax,band_labels{b},'FontWeight','bold','FontSize',11);
        box(ax,'off');
    end

    % Vector color scale built from rectangles (not imagesc).
    axc=nexttile(tl,8);
    hold(axc,'on');
    nbar=64;
    for k=1:nbar
        x0=(k-1)/nbar;
        rgb=cmap(round(1+(k-1)*(size(cmap,1)-1)/(nbar-1)),:);
        rectangle(axc,'Position',[x0 0 1/nbar 0.35], ...
            'FaceColor',rgb,'EdgeColor','none');
    end
    xlim(axc,[0 1]); ylim(axc,[0 1]);
    axc.XTick=[0 0.5 1];
    axc.XTickLabel={sprintf('%.2f',-max_abs_t),'0',sprintf('%.2f',max_abs_t)};
    axc.YTick=[]; axc.Box='off'; axc.TickLength=[0 0];
    xlabel(axc,'Observed t statistic (High-EXT - Low-EXT)','FontSize',9);
    text(axc,0.5,0.72,'* FWER-corrected p < .05', ...
        'HorizontalAlignment','center','FontSize',9,'Color',[0.25 0.16 0.36]);

    title(tl,sprintf('%s connectivity across seven frequency bands',network_name), ...
        'FontWeight','bold','FontSize',14);

    base=lower(network_name);
    export_figure_all_formats(fig,figure_folder,sprintf('%s_7band_heatmaps',base));
    close(fig);
end

function rgb=value_to_rgb(val,vmin,vmax,cmap)
    t=(val-vmin)/(vmax-vmin);
    t=min(max(t,0),1);
    idx=1+round(t*(size(cmap,1)-1));
    rgb=cmap(idx,:);
end

function cmap=pastel_blue_purple(n)
    if nargin<1, n=256; end
    blue=[0.55 0.72 0.92];
    center=[0.965 0.955 0.985];
    purple=[0.70 0.55 0.84];
    n1=floor(n/2); n2=n-n1;
    left=[linspace(blue(1),center(1),n1)',linspace(blue(2),center(2),n1)',linspace(blue(3),center(3),n1)'];
    right=[linspace(center(1),purple(1),n2)',linspace(center(2),purple(2),n2)',linspace(center(3),purple(3),n2)'];
    cmap=[left;right];
end

function export_figure_all_formats(fig,outdir,basename)
    if ~exist(outdir,'dir'), mkdir(outdir); end
    fig.Renderer='painters';
    png_file=fullfile(outdir,[basename '.png']);
    pdf_file=fullfile(outdir,[basename '.pdf']);
    eps_file=fullfile(outdir,[basename '.eps']);
    exportgraphics(fig,png_file,'Resolution',600);
    exportgraphics(fig,pdf_file,'ContentType','vector');
    print(fig,eps_file,'-depsc','-painters');
    fprintf('Figure saved as:\n  %s\n  %s\n  %s\n',png_file,pdf_file,eps_file);
end
