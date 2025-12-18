dataDir = 'data/R1/GEC';
all_files = dir(fullfile(dataDir, '*Baseline*_model.mat')); % Changed to match your output files

results_folder = 'R3/resultsassymmetry';
if ~exist(results_folder, 'dir'), mkdir(results_folder); end

% Reordering indices
LH_idx_orig = 1:2:89; 
RH_idx_orig = 90:-2:1; 
reorder_idx = [LH_idx_orig RH_idx_orig];

% Region indices after reordering
LH_indices = 1:45;
RH_indices = 46:90;

% Pre-allocate for 5 upper triangle metrics only
nFiles = length(all_files);
regional_asymmetry = zeros(nFiles, 5); % Only upper triangle metrics
group_labels = cell(nFiles, 1);
included_subjects = false(nFiles, 1); % Track which subjects meet criteria

% ASYMMETRY THRESHOLD (from paper)
val = 0.1; 

% Load and process each file
valid_count = 0;
for i = 1:nFiles
   % Load results from your step_02 output
   data = load(fullfile(all_files(i).folder, all_files(i).name));
   
   % Extract from LIN_HOPF_INDIV structure
   if isfield(data, 'results') && isfield(data.results, 'LIN_HOPF_INDIV')
       GEC_orig = data.results.LIN_HOPF_INDIV.GEC;
       fittFC = data.results.LIN_HOPF_INDIV.fittFC;
       fittCVtau = data.results.LIN_HOPF_INDIV.fittCVtau;
       
       % Check if both fitness measures are > 0.4
       if fittFC > 0.3 && fittCVtau > 0.3
           valid_count = valid_count + 1;
           included_subjects(i) = true;
           
           % Reorder to [LH RH]
           GEC = GEC_orig(reorder_idx, reorder_idx);
           
           % Extract group label from filename (e.g., AD_pat_123_model.mat -> AD)
           [~, fname, ~] = fileparts(all_files(i).name);
           parts = strsplit(fname, '_');
           group_labels{i} = parts{1}; % First part should be AD, CN, etc.
           
           % Calculate regional means - UPPER TRIANGLE ONLY
           % Upper triangle masks
           upper_mask = triu(true(90), 1);
           LH_upper_mask = false(90); LH_upper_mask(LH_indices, LH_indices) = triu(true(45), 1);
           RH_upper_mask = false(90); RH_upper_mask(RH_indices, RH_indices) = triu(true(45), 1);
           Inter_upper_mask = false(90); Inter_upper_mask(LH_indices, RH_indices) = true;
           Homo_upper_mask = false(90);
           for k = 1:45
               Homo_upper_mask(LH_indices(k), RH_indices(46-k)) = true;
           end
           
           % Calculate asymmetry using upper triangle of GEC matrix only
           EC_upper = triu(abs(GEC - GEC'), 1); % Only upper triangle
           threshold = val * nanmean(EC_upper(EC_upper > 0)); % Mean of non-zero upper triangle
           
           EC_upper(EC_upper < threshold) = 0;

           % Calculate asymmetry for each region combination - UPPER TRIANGLE ONLY
           regional_asymmetry(i, 1) = sum(EC_upper(LH_upper_mask) > 0) / sum(LH_upper_mask(:));     % LH upper
           regional_asymmetry(i, 2) = sum(EC_upper(Inter_upper_mask) > 0) / sum(Inter_upper_mask(:)); % Inter upper
           regional_asymmetry(i, 3) = sum(EC_upper(RH_upper_mask) > 0) / sum(RH_upper_mask(:));     % RH upper
           regional_asymmetry(i, 4) = sum(EC_upper(Homo_upper_mask) > 0) / sum(Homo_upper_mask(:)); % Homo upper
           regional_asymmetry(i, 5) = sum(EC_upper(upper_mask) > 0) / sum(upper_mask(:));           % Full upper
           
           if mod(valid_count, 10) == 0
                fprintf('Processed %d valid subjects. Subject %s (fittFC=%.3f, fittCVtau=%.3f): %s\n', ...
                    valid_count, fname, fittFC, fittCVtau, mat2str(regional_asymmetry(i, :), 4));
           end
       else
           fprintf('Skipping %s: fittFC=%.3f, fittCVtau=%.3f (criteria not met)\n', ...
               all_files(i).name, fittFC, fittCVtau);
       end
   else
       fprintf('Warning: Invalid structure in file %s\n', all_files(i).name);
   end
end

% Remove subjects that didn't meet criteria
regional_asymmetry = regional_asymmetry(included_subjects, :);
group_labels = group_labels(included_subjects);

fprintf('\nTotal subjects processed: %d\n', length(group_labels));
fprintf('Subjects meeting criteria (fittFC > 0.4 AND fittCVtau > 0.4): %d\n', sum(included_subjects));

% Plot titles and labels - UPPER TRIANGLE ONLY
plot_titles = {'LH Upper', 'Inter Upper', 'RH Upper', 'Homo Upper', 'Full Upper'};

% Group setup
desired_groups = {'CN', 'EMCI', 'LMCI', 'AD'};
colors = [0.2 0.5 0.8; 0.2 0.8 0.5; 0.9 0.7 0.1; 0.8 0.3 0.3];

remove_outliers = @(x) x(x >= quantile(x, 0.25) & x <= quantile(x, 0.75));

% Create violin plots with significance - UPPER TRIANGLE ONLY
for metric = 1:5  % Only 5 metrics now
   figure('Name', plot_titles{metric}, 'Position', [100, 100, 800, 600]);
   hold on;
   
   fprintf('\n=== %s ===\n', plot_titles{metric});
   
   % Prepare data for each group and remove outliers
   plot_data = cell(1, 4);
   for g = 1:4
       group_mask = strcmp(group_labels, desired_groups{g});
       raw_data = regional_asymmetry(group_mask, metric);
       plot_data{g} = remove_outliers(raw_data);
       fprintf('%s: n=%d->%d (after outlier removal), mean=%.4f\n', ...
           desired_groups{g}, length(raw_data), length(plot_data{g}), mean(plot_data{g}));
   end
   
   % Plot using al_goodplot
   max_y = -inf;
   min_y = inf;
   for g = 1:4
       if ~isempty(plot_data{g})
           al_goodplot(plot_data{g}, g, 0.4, colors(g,:), 'bilateral', [], [], 0.05);
           max_y = max(max_y, max(plot_data{g}));
           min_y = min(min_y, min(plot_data{g}));
       end
   end
   
   % Calculate data range for proper spacing
   data_range = max_y - min_y;
   
   % Pairwise significance testing
   % Pairwise significance testing
    group_pairs = nchoosek(1:4, 2);
    y_offset = data_range * 0.05;

    % Count actual significant comparisons
    n_significant_annotations = 0;
    
    % Collect all p-values first for FDR correction
    all_p_vals = [];
    for pair_idx = 1:size(group_pairs, 1)
        g1 = group_pairs(pair_idx, 1);
        g2 = group_pairs(pair_idx, 2);
        
        if ~isempty(plot_data{g1}) && ~isempty(plot_data{g2})
            [p_val, ~] = ranksum(plot_data{g1}, plot_data{g2});
            all_p_vals = [all_p_vals; p_val];
        else
            all_p_vals = [all_p_vals; 1]; % Non-testable comparisons get p=1
        end
    end
    
    % Apply FDR correction (Benjamini-Hochberg)
    [~, ~, ~, fdr_corrected_p] = fdr_bh(all_p_vals, 0.05, 'pdep');
    
    fprintf('Pairwise comparisons (FDR corrected α = 0.05):\n');
    for pair_idx = 1:size(group_pairs, 1)
        g1 = group_pairs(pair_idx, 1);
        g2 = group_pairs(pair_idx, 2);
        
        if ~isempty(plot_data{g1}) && ~isempty(plot_data{g2})
            p_val = all_p_vals(pair_idx);
            fdr_p = fdr_corrected_p(pair_idx);
            
            fprintf('%s vs %s: p = %.6f, FDR p = %.6f', desired_groups{g1}, desired_groups{g2}, p_val, fdr_p);

            % Determine significance markers
            if p_val < 0.001
                marker = '***';
            elseif p_val < 0.01
                marker = '**';
            elseif p_val < 0.05
                marker = '*';
            else
                marker = 'ns';
            end

            % Check FDR significance
            if fdr_p < 0.05
                fprintf(' (%s) - FDR SIGNIFICANT\n', marker);
                marker_color = 'r';
            else
                fprintf(' (%s)\n', marker);
                marker_color = 'k';
            end

            % Add significance annotation only if FDR significant
            if fdr_p < 0.05
                n_significant_annotations = n_significant_annotations + 1;
                y_pos = max_y + y_offset * n_significant_annotations;
                plot([g1, g2], [y_pos, y_pos], '-', 'Color', marker_color, 'LineWidth', 1);
                plot([g1, g1], [y_pos-y_offset*0.2, y_pos+y_offset*0.2], '-', 'Color', marker_color, 'LineWidth', 1);
                plot([g2, g2], [y_pos-y_offset*0.2, y_pos+y_offset*0.2], '-', 'Color', marker_color, 'LineWidth', 1);
                
                text(mean([g1, g2]), y_pos + y_offset*0.1, marker, ...
                    'HorizontalAlignment', 'center', 'FontWeight', 'bold', 'Color', marker_color);
            end
        end
    end
   
   % Set ylim with proper calculation
   if n_significant_annotations > 0
       annotation_space = y_offset * (n_significant_annotations + 0.5);
       ylim([min_y - data_range * 0.02, max_y + annotation_space]);
   else
       ylim([min_y - data_range * 0.02, max_y + data_range * 0.02]);
   end
   
   % Format plot
   title(sprintf('%s (n=%d subjects)', plot_titles{metric}, length(group_labels)));
   ylabel('Proportion of Asymmetric Connections');
   xlabel('Group');
   xticks(1:4);
   xticklabels(desired_groups);
   xlim([0.5, 4.5]);
   grid on; box on;
   saveas(gcf, fullfile(results_folder, [plot_titles{metric}, '.png']));
   hold off;
end


function [h, crit_p, adj_ci_cvrg, adj_p] = fdr_bh(pvals, q, method, report)
% Benjamini & Hochberg (1995) procedure for controlling the false discovery rate (FDR)
if nargin < 4, report = 'no'; end
if nargin < 3, method = 'pdep'; end
if nargin < 2, q = 0.05; end

pvals = pvals(:);
s = length(pvals);
[pvals_sorted, sort_ids] = sort(pvals);

if strcmpi(method,'pdep')
    % BH procedure for independence or positive dependence
    thresh = (1:s)'*q/s;
    wtd_p = pvals_sorted;
elseif strcmpi(method,'dep')
    % BH procedure for any dependency structure
    denom = s*sum(1./(1:s));
    thresh = (1:s)'*q/denom;
    wtd_p = pvals_sorted;
end

rej = wtd_p <= thresh;
max_id = find(rej, 1, 'last');

if isempty(max_id)
    crit_p = 0;
    h = pvals <= crit_p;
else
    crit_p = pvals_sorted(max_id);
    h = pvals <= crit_p;
end

adj_p = nan(s,1);
adj_p(sort_ids) = min(1, pvals_sorted .* s ./ (1:s)');

% Ensure adjusted p-values are monotonic
for i = s-1:-1:1
    adj_p(sort_ids(i)) = min(adj_p(sort_ids(i)), adj_p(sort_ids(i+1)));
end

adj_ci_cvrg = 1 - q;

end