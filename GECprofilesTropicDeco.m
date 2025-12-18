dataDir = 'data/R1/GEC';
all_files = dir(fullfile(dataDir, '*_model.mat')); % Changed to match your output files

results_folder = 'data/R1/resultsTrophicCoherence';
if ~exist(results_folder, 'dir'), mkdir(results_folder); end

% Reordering indices


% Pre-allocate for hierarchical levels and trophic coherence
nFiles = length(all_files);
trophic_coherence = zeros(nFiles, 1);
hierarchical_levels = zeros(nFiles, 90); % 90 regions
group_labels = cell(nFiles, 1);
included_subjects = false(nFiles, 1);

% Load and process each file
valid_count = 0;
for i = 1:nFiles
    data = load(fullfile(all_files(i).folder, all_files(i).name));
    
    if isfield(data, 'results') && isfield(data.results, 'LIN_HOPF_INDIV')
        GEC_orig = data.results.LIN_HOPF_INDIV.GEC;
        fittFC = data.results.LIN_HOPF_INDIV.fittFC;
        fittCVtau = data.results.LIN_HOPF_INDIV.fittCVtau;
        
        if fittFC > 0.3 && fittCVtau > 0.3
            valid_count = valid_count + 1;
            included_subjects(i) = true;
            
            GEC = GEC_orig;
            
            [~, fname, ~] = fileparts(all_files(i).name);
            parts = strsplit(fname, '_');
            group_labels{i} = parts{1};
            
            % CALCULATE TROPHIC COHERENCE AND HIERARCHICAL LEVELS
            try
                A = GEC';
                d = sum(A)';
                delta = sum(A, 2);
                u = d + delta;
                v = d - delta;
                Lambda = diag(u) - A - A';
                Lambda(1, 1) = 0;
                
                % Solve linear system
                gamma = linsolve(Lambda, v);
                gamma = gamma - min(gamma);
                
                % Store hierarchical levels for this patient
                hierarchical_levels(i, :) = gamma';
                
                % Calculate trophic coherence
                H = (meshgrid(gamma) - meshgrid(gamma)' - 1).^2;
                F0 = sum(sum((A .* H))) / sum(sum(A));
                trophic_coherence(i, 1) = 1 - F0;
                
            catch ME
                fprintf('Warning: Calculation failed for file %d: %s\n', i, ME.message);
                trophic_coherence(i, 1) = NaN;
                hierarchical_levels(i, :) = NaN;
            end
            
            if mod(valid_count, 10) == 0
                fprintf('Processed %d valid subjects. Subject %s (fittFC=%.3f, fittCVtau=%.3f)\n', ...
                    valid_count, fname, fittFC, fittCVtau);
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
trophic_coherence = trophic_coherence(included_subjects, :);
hierarchical_levels = hierarchical_levels(included_subjects, :);
group_labels = group_labels(included_subjects);

fprintf('\nTotal subjects processed: %d\n', length(group_labels));
fprintf('\nTotal subjects processed: %d\n', length(group_labels));
fprintf('Subjects meeting criteria (fittFC > 0.4 AND fittCVtau > 0.4): %d\n', sum(included_subjects));
fprintf('\nTotal subjects processed: %d\n', length(group_labels));
fprintf('Subjects meeting criteria: %d\n', sum(included_subjects));

% Group setup
desired_groups = {'CN', 'EMCI', 'LMCI', 'AD'};
colors = [0.2 0.5 0.8; 0.2 0.8 0.5; 0.9 0.7 0.1; 0.8 0.3 0.3];

% Calculate group averages for hierarchical levels
group_hierarchical_levels = struct();
for g = 1:length(desired_groups)
    group_name = desired_groups{g};
    group_mask = strcmp(group_labels, group_name);
    
    if sum(group_mask) > 0
        % Average hierarchical levels across subjects in this group
        group_data = hierarchical_levels(group_mask, :);
        % Remove rows with NaN values
        valid_rows = ~any(isnan(group_data), 2);
        group_data = group_data(valid_rows, :);
        
        if size(group_data, 1) > 0
            group_hierarchical_levels.(group_name) = mean(group_data, 1);
            fprintf('%s: n=%d subjects, mean hierarchical level range: [%.3f, %.3f]\n', ...
                group_name, size(group_data, 1), ...
                min(group_hierarchical_levels.(group_name)), ...
                max(group_hierarchical_levels.(group_name)));
        end
    end
end

% save hierarchical levels in data/R1/hierarchical_levels.mat
save(fullfile(results_folder, 'hierarchical_levels.mat'), ...
     'hierarchical_levels', 'group_labels', 'group_hierarchical_levels');
% Group setup
desired_groups = {'CN', 'EMCI', 'LMCI', 'AD'};
colors = [0.2 0.5 0.8; 0.2 0.8 0.5; 0.9 0.7 0.1; 0.8 0.3 0.3];

remove_outliers = @(x) x(x >= quantile(x, 0.25) & x <= quantile(x, 0.75));

% Create single violin plot for whole graph trophic coherence
figure('Name', 'Whole Graph Trophic Coherence', 'Position', [100, 100, 800, 600]);
hold on;

fprintf('\n=== Whole Graph Trophic Coherence ===\n');

% Prepare data for each group and remove outliers
plot_data = cell(1, 4);
for g = 1:4
    group_mask = strcmp(group_labels, desired_groups{g});
    raw_data = trophic_coherence(group_mask, 1);
    % Remove NaN values
    raw_data = raw_data(~isnan(raw_data));
    plot_data{g} = remove_outliers(raw_data);
    fprintf('%s: n=%d->%d (after outlier removal), mean trophic coherence=%.4f ± %.4f\n', ...
        desired_groups{g}, length(raw_data), length(plot_data{g}), ...
        mean(plot_data{g}), std(plot_data{g}));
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
group_pairs = nchoosek(1:4, 2);
y_offset = data_range * 0.05;
alpha_corrected = 0.05 / size(group_pairs, 1);

% Count actual significant comparisons
n_significant_annotations = 0;

fprintf('\nPairwise comparisons (Bonferroni corrected α = %.4f):\n', alpha_corrected);
for pair_idx = 1:size(group_pairs, 1)
    g1 = group_pairs(pair_idx, 1);
    g2 = group_pairs(pair_idx, 2);
    
    if ~isempty(plot_data{g1}) && ~isempty(plot_data{g2})
        [p_val, ~] = ranksum(plot_data{g1}, plot_data{g2});
        
        % Calculate effect size (Cohen's d)
        pooled_std = sqrt(((length(plot_data{g1})-1)*var(plot_data{g1}) + ...
                          (length(plot_data{g2})-1)*var(plot_data{g2})) / ...
                          (length(plot_data{g1}) + length(plot_data{g2}) - 2));
        cohens_d = (mean(plot_data{g2}) - mean(plot_data{g1})) / pooled_std;
        
        fprintf('%s vs %s: p = %.6f, Cohen''s d = %.3f', ...
                desired_groups{g1}, desired_groups{g2}, p_val, cohens_d);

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

        % Check Bonferroni significance
        if p_val < alpha_corrected && p_val < 0.05
            fprintf(' (%s) - BONFERRONI SIGNIFICANT\n', marker);
            marker_color = 'r';
        else
            fprintf(' (%s)\n', marker);
            marker_color = 'k';
        end

        % Add significance annotation only if significant
        if p_val < 0.05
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
    % Space needed for annotations
    annotation_space = y_offset * (n_significant_annotations + 0.5);
    ylim([min_y - data_range * 0.02, max_y + annotation_space]);
else
    % No annotations needed - minimal margins
    ylim([min_y - data_range * 0.02, max_y + data_range * 0.02]);
end

% Format plot
title(sprintf('Whole Graph Trophic Coherence (n=%d subjects)', length(group_labels)));
ylabel('Trophic Coherence');
xlabel('Group');
xticks(1:4);
xticklabels(desired_groups);
xlim([0.5, 4.5]);
grid on; box on;
saveas(gcf, fullfile(results_folder, 'whole_graph_trophic_coherence.png'));
hold off;

% Save results
save(fullfile(results_folder, 'trophic_coherence_results.mat'), ...
     'trophic_coherence', 'group_labels');

fprintf('\nWhole graph trophic coherence analysis completed. Results saved to %s\n', results_folder);

% Print summary statistics
fprintf('\nSummary Statistics:\n');
for g = 1:4
    if ~isempty(plot_data{g})
        fprintf('%s: n=%d, mean=%.4f, std=%.4f, range=[%.4f, %.4f]\n', ...
                desired_groups{g}, length(plot_data{g}), mean(plot_data{g}), ...
                std(plot_data{g}), min(plot_data{g}), max(plot_data{g}));
    end
end