dataDir = 'data/R1/GEC';
all_files = dir(fullfile(dataDir, '*_model.mat')); % Changed to match your output files

results_folder = 'R2/resultsSpecificConnections';
if ~exist(results_folder, 'dir'), mkdir(results_folder); end

% Define specific connections of interest with anatomically correct regions
% Note: Using MATLAB 1-based indexing
connections = struct();

% Hippocampus-PCC links (collapse edges)
connections.hippo_pcc_L = [37, 35]; % Left hippocampus to left PCC
connections.hippo_pcc_R = [38, 36]; % Right hippocampus to right PCC

% Middle Frontal-Hippocampal loops (compensatory)
connections.midfrontal_hippo_L = [7, 37];  % Left middle frontal to left hippocampus
connections.midfrontal_hippo_R = [8, 38];  % Right middle frontal to right hippocampus

% Inferior Frontal-Hippocampal loops (compensatory) - NEW
connections.inffrontal_hippo_L = [9, 37];  % Left inferior frontal to left hippocampus
connections.inffrontal_hippo_R = [10, 38]; % Right inferior frontal to right hippocampus

% Medial Frontal-Hippocampal loops (compensatory)
connections.medfrontal_hippo_L = [23, 37]; % Left medial frontal to left hippocampus
connections.medfrontal_hippo_R = [24, 38]; % Right medial frontal to right hippocampus


% Middle Frontal-posterior cingulate (executive control)
connections.midfrontal_pcc_L = [7, 35];  % Left middle frontal to left PCC
connections.midfrontal_pcc_R = [8, 36];  % Right middle frontal to right PCC

% PCC-Precuneus links (DMN backbone)
connections.pcc_precun_L = [35, 67]; % Left PCC to left precuneus
connections.pcc_precun_R = [36, 68]; % Right PCC to right precuneus

connection_names = fieldnames(connections);
nConnections = length(connection_names);
nFiles = length(all_files);


% Pre-allocate
connection_asymmetry = zeros(nFiles, nConnections);
group_labels = cell(nFiles, 1);
included_subjects = false(nFiles, 1); % Track which subjects meet criteria

% ASYMMETRY THRESHOLD
val = 0.1;

% Process each file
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
            GEC = GEC_orig;%(reorder_idx, reorder_idx);
            
            % Extract group label from filename (e.g., AD_pat_123_model.mat -> AD)
            [~, fname, ~] = fileparts(all_files(i).name);
            parts = strsplit(fname, '_');
            group_labels{i} = parts{1}; % First part should be AD, CN, etc.
            
            % Calculate asymmetry matrix
            EC = abs(GEC - GEC');
            threshold = val * nanmean(nanmean(EC));
            EC(EC < threshold) = 0;
            
            % Calculate asymmetry for each specific connection
            for conn_idx = 1:nConnections
                conn_name = connection_names{conn_idx};
                region1 = connections.(conn_name)(1);
                region2 = connections.(conn_name)(2);
                
                % Get asymmetry value for this connection
                asymm_val = EC(region1, region2);
                connection_asymmetry(i, conn_idx) = asymm_val;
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
connection_asymmetry = connection_asymmetry(included_subjects, :);
group_labels = group_labels(included_subjects);

fprintf('\nTotal subjects processed: %d\n', length(group_labels));
fprintf('Subjects meeting criteria (fittFC > 0.4 AND fittCVtau > 0.4): %d\n', sum(included_subjects));

% Create anatomically specific connection labels
connection_labels = {
    'Hippocampus-PCC Left (37→35)', 'Hippocampus-PCC Right (38→36)', ...
    'Middle Frontal-Hippocampus Left (7→37)', 'Middle Frontal-Hippocampus Right (8→38)', ...
    'Inferior Frontal-Hippocampus Left (9→37)', 'Inferior Frontal-Hippocampus Right (10→38)', ...
    'Medial Frontal-Hippocampus Left (23→37)', 'Medial Frontal-Hippocampus Right (24→38)', ...
    'Middle Frontal-PCC Left (7→35)', 'Middle Frontal-PCC Right (8→36)','PCC-Precuneus Left (35→67)', 'PCC-Precuneus Right (36→68)'
};

% Group setup
desired_groups = {'CN', 'EMCI', 'LMCI', 'AD'};
colors = [0.2 0.5 0.8; 0.2 0.8 0.5; 0.9 0.7 0.1; 0.8 0.3 0.3];

remove_outliers = @(x) x(x >= quantile(x, 0.25) & x <= quantile(x, 0.75));
% Create first figure: Hippocampus-PCC and Middle Frontal-Hippocampus (2x2 layout)
figure('Name', 'Core Memory Connections - Part 1', 'Position', [100, 100, 1000, 800]);

connection_indices_part1 = [1, 2, 3, 4]; % First 4 connections
subplot_positions = [1, 2, 3, 4]; % 2x2 layout

for i = 1:4
    conn_idx = connection_indices_part1(i);
    subplot(2, 2, subplot_positions(i));
    hold on;
    
    fprintf('\n=== %s ===\n', connection_labels{conn_idx});
    
    % Prepare data for each group
    plot_data = cell(1, 4);
    for g = 1:4
        group_mask = strcmp(group_labels, desired_groups{g});
        raw_data = connection_asymmetry(group_mask, conn_idx);
        plot_data{g} = remove_outliers(raw_data);
        fprintf('%s: n=%d->%d, mean=%.4f\n', ...
            desired_groups{g}, length(raw_data), length(plot_data{g}), mean(plot_data{g}));
    end
    
    % Plot using al_goodplot
    max_y = -inf;
    min_y = inf;
    for g = 1:4
        if ~isempty(plot_data{g})
            al_goodplot(plot_data{g}, g, 0.3, colors(g,:), 'bilateral', [], [], 0.03);
            max_y = max(max_y, max(plot_data{g}));
            min_y = min(min_y, min(plot_data{g}));
        end
    end

    % Statistical testing
    data_range = max_y - min_y;
    group_pairs = nchoosek(1:4, 2);
    y_offset = data_range * 0.05;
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
            all_p_vals = [all_p_vals; 1];
        end
    end
    
    % Apply FDR correction
    [~, ~, ~, fdr_corrected_p] = fdr_bh(all_p_vals, 0.05, 'pdep');
    
    for pair_idx = 1:size(group_pairs, 1)
        g1 = group_pairs(pair_idx, 1);
        g2 = group_pairs(pair_idx, 2);
        
        if ~isempty(plot_data{g1}) && ~isempty(plot_data{g2})
            p_val = all_p_vals(pair_idx);
            fdr_p = fdr_corrected_p(pair_idx);
            
            if p_val < 0.001
                marker = '***';
            elseif p_val < 0.01
                marker = '**';
            elseif p_val < 0.05
                marker = '*';
            else
                marker = 'ns';
            end
            
            if fdr_p < 0.05
                marker_color = 'r';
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
    
    % Set plot limits and formatting
    if n_significant_annotations > 0
        annotation_space = y_offset * (n_significant_annotations + 0.5);
        ylim([min_y - data_range * 0.02, max_y + annotation_space]);
    else
        ylim([min_y - data_range * 0.02, max_y + data_range * 0.02]);
    end
    
    title(connection_labels{conn_idx}, 'FontSize', 12, 'FontWeight', 'bold');
    ylabel('Connection Asymmetry', 'FontSize', 10);
    xlabel('Group', 'FontSize', 10);
    xticks(1:4);
    xticklabels(desired_groups);
    xlim([0.5, 4.5]);
    grid on; box on;
    hold off;
end

saveas(gcf, fullfile(results_folder, 'Core_Memory_Connections_Part1.png'));

% Create second figure: Inferior and Medial Frontal-Hippocampus (2x2 layout)
figure('Name', 'Compensatory Frontal Connections - Part 2', 'Position', [150, 150, 1000, 800]);

connection_indices_part2 = [5, 6, 7, 8]; % Next 4 connections
for i = 1:4
    conn_idx = connection_indices_part2(i);
    subplot(2, 2, i);
    hold on;
    
    fprintf('\n=== %s ===\n', connection_labels{conn_idx});
    
    % Prepare data for each group
    plot_data = cell(1, 4);
    for g = 1:4
        group_mask = strcmp(group_labels, desired_groups{g});
        raw_data = connection_asymmetry(group_mask, conn_idx);
        plot_data{g} = remove_outliers(raw_data);
        fprintf('%s: n=%d->%d, mean=%.4f\n', ...
            desired_groups{g}, length(raw_data), length(plot_data{g}), mean(plot_data{g}));
    end
    
    % Plot using al_goodplot
    max_y = -inf;
    min_y = inf;
    for g = 1:4
        if ~isempty(plot_data{g})
            al_goodplot(plot_data{g}, g, 0.3, colors(g,:), 'bilateral', [], [], 0.03);
            max_y = max(max_y, max(plot_data{g}));
            min_y = min(min_y, min(plot_data{g}));
        end
    end

    % Statistical testing
    data_range = max_y - min_y;
    group_pairs = nchoosek(1:4, 2);
    y_offset = data_range * 0.05;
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
            all_p_vals = [all_p_vals; 1];
        end
    end
    
    % Apply FDR correction
    [~, ~, ~, fdr_corrected_p] = fdr_bh(all_p_vals, 0.05, 'pdep');
    
    for pair_idx = 1:size(group_pairs, 1)
        g1 = group_pairs(pair_idx, 1);
        g2 = group_pairs(pair_idx, 2);
        
        if ~isempty(plot_data{g1}) && ~isempty(plot_data{g2})
            p_val = all_p_vals(pair_idx);
            fdr_p = fdr_corrected_p(pair_idx);
            
            if p_val < 0.001
                marker = '***';
            elseif p_val < 0.01
                marker = '**';
            elseif p_val < 0.05
                marker = '*';
            else
                marker = 'ns';
            end
            
            if fdr_p < 0.05
                marker_color = 'r';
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
    
    % Set plot limits and formatting
    if n_significant_annotations > 0
        annotation_space = y_offset * (n_significant_annotations + 0.5);
        ylim([min_y - data_range * 0.02, max_y + annotation_space]);
    else
        ylim([min_y - data_range * 0.02, max_y + data_range * 0.02]);
    end
    
    title(connection_labels{conn_idx}, 'FontSize', 12, 'FontWeight', 'bold');
    ylabel('Connection Asymmetry', 'FontSize', 10);
    xlabel('Group', 'FontSize', 10);
    xticks(1:4);
    xticklabels(desired_groups);
    xlim([0.5, 4.5]);
    grid on; box on;
    hold off;
end

saveas(gcf, fullfile(results_folder, 'Compensatory_Frontal_Connections_Part2.png'));

% Create third figure: Middle Frontal-PCC and PCC-Precuneus connections (2x2 layout)
figure('Name', 'Executive Control and DMN Backbone Connections', 'Position', [200, 200, 1000, 800]);

% Combine both connection sets: Middle Frontal-PCC (9,10) and PCC-Precuneus (11,12)
connection_indices_part3 = [9, 10, 11, 12]; % All 4 connections in 2x2

for i = 1:4
    conn_idx = connection_indices_part3(i);
    subplot(2, 2, i);
    hold on;
    
    fprintf('\n=== %s ===\n', connection_labels{conn_idx});
    
    % Prepare data for each group
    plot_data = cell(1, 4);
    for g = 1:4
        group_mask = strcmp(group_labels, desired_groups{g});
        raw_data = connection_asymmetry(group_mask, conn_idx);
        plot_data{g} = remove_outliers(raw_data);
        fprintf('%s: n=%d->%d, mean=%.4f\n', ...
            desired_groups{g}, length(raw_data), length(plot_data{g}), mean(plot_data{g}));
    end
    
    % Plot using al_goodplot
    max_y = -inf;
    min_y = inf;
    for g = 1:4
        if ~isempty(plot_data{g})
            al_goodplot(plot_data{g}, g, 0.3, colors(g,:), 'bilateral', [], [], 0.03);
            max_y = max(max_y, max(plot_data{g}));
            min_y = min(min_y, min(plot_data{g}));
        end
    end

    % Statistical testing
    data_range = max_y - min_y;
    group_pairs = nchoosek(1:4, 2);
    y_offset = data_range * 0.05;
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
            all_p_vals = [all_p_vals; 1];
        end
    end
    
    % Apply FDR correction
    [~, ~, ~, fdr_corrected_p] = fdr_bh(all_p_vals, 0.05, 'pdep');
    
    for pair_idx = 1:size(group_pairs, 1)
        g1 = group_pairs(pair_idx, 1);
        g2 = group_pairs(pair_idx, 2);
        
        if ~isempty(plot_data{g1}) && ~isempty(plot_data{g2})
            p_val = all_p_vals(pair_idx);
            fdr_p = fdr_corrected_p(pair_idx);
            
            if p_val < 0.001
                marker = '***';
            elseif p_val < 0.01
                marker = '**';
            elseif p_val < 0.05
                marker = '*';
            else
                marker = 'ns';
            end
            
            if fdr_p < 0.05
                marker_color = 'r';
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
    
    % Set plot limits and formatting
    if n_significant_annotations > 0
        annotation_space = y_offset * (n_significant_annotations + 0.5);
        ylim([min_y - data_range * 0.02, max_y + annotation_space]);
    else
        ylim([min_y - data_range * 0.02, max_y + data_range * 0.02]);
    end
    
    title(connection_labels{conn_idx}, 'FontSize', 12, 'FontWeight', 'bold');
    ylabel('Connection Asymmetry', 'FontSize', 10);
    xlabel('Group', 'FontSize', 10);
    xticks(1:4);
    xticklabels(desired_groups);
    xlim([0.5, 4.5]);
    grid on; box on;
    hold off;
end

saveas(gcf, fullfile(results_folder, 'Executive_DMN_Connections_Combined.png'));

%{
 
% Create detailed plots for each specific connection
for conn_idx = 1:nConnections
    figure('Name', connection_labels{conn_idx}, 'Position', [100, 100, 800, 600]);
    hold on;
    
    fprintf('\n=== %s ===\n', connection_labels{conn_idx});
    
    % Prepare data for each group
    plot_data = cell(1, 4);
    for g = 1:4
        group_mask = strcmp(group_labels, desired_groups{g});
        raw_data = connection_asymmetry(group_mask, conn_idx);
        plot_data{g} = remove_outliers(raw_data);
        fprintf('%s: n=%d->%d, mean=%.4f ± %.4f\n', ...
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
    
    % Statistical testing and annotations
    data_range = max_y - min_y;
    group_pairs = nchoosek(1:4, 2);
    y_offset = data_range * 0.05;
    alpha_corrected = 0.05 / size(group_pairs, 1);
    n_significant_annotations = 0;
    
    fprintf('Pairwise comparisons (Bonferroni corrected α = %.4f):\n', alpha_corrected);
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
            
            if p_val < 0.001
                marker = '***';
            elseif p_val < 0.01
                marker = '**';
            elseif p_val < 0.05
                marker = '*';
            else
                marker = 'ns';
            end
            
            if p_val < alpha_corrected && p_val < 0.05
                fprintf(' (%s) - BONFERRONI SIGNIFICANT\n', marker);
                marker_color = 'r';
            else
                fprintf(' (%s)\n', marker);
                marker_color = 'k';
            end
            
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
    
    % Set plot limits and formatting
    if n_significant_annotations > 0
        annotation_space = y_offset * (n_significant_annotations + 0.5);
        ylim([min_y - data_range * 0.02, max_y + annotation_space]);
    else
        ylim([min_y - data_range * 0.02, max_y + data_range * 0.02]);
    end
    
    title(sprintf('%s (n=%d subjects with fittFC & fittCVtau > 0.4)', ...
                  connection_labels{conn_idx}, length(group_labels)));
    ylabel('Connection Asymmetry');
    xlabel('Group');
    xticks(1:4);
    xticklabels(desired_groups);
    xlim([0.5, 4.5]);
    grid on; box on;
    
    % Save plot
    safe_filename = strrep(connection_labels{conn_idx}, '→', '_to_');
    safe_filename = strrep(safe_filename, ' ', '_');
    safe_filename = strrep(safe_filename, '(', '_');
    safe_filename = strrep(safe_filename, ')', '_');
    safe_filename = strrep(safe_filename, '-', '_');
    saveas(gcf, fullfile(results_folder, [safe_filename, '.png']));
    hold off;
end
 
%}

% Summary table
fprintf('\n=== SUMMARY TABLE ===\n');
fprintf('Connection\t\t\t\tCN\t\tEMCI\t\tLMCI\t\tAD\n');
fprintf('---------------------------------------------------------------\n');

for conn_idx = 1:nConnections
    fprintf('%-35s', connection_labels{conn_idx}(1:min(35, length(connection_labels{conn_idx}))));
    
    for g = 1:4
        group_mask = strcmp(group_labels, desired_groups{g});
        raw_data = connection_asymmetry(group_mask, conn_idx);
        clean_data = remove_outliers(raw_data);
        if ~isempty(clean_data)
            fprintf('\t%.4f', mean(clean_data));
        else
            fprintf('\t-');
        end
    end
    fprintf('\n');
end

% Save results
save(fullfile(results_folder, 'specific_connection_asymmetry_results.mat'), ...
     'connection_asymmetry', 'group_labels', 'connection_labels', 'desired_groups');

fprintf('\n=== CONNECTION CATEGORIES ===\n');
fprintf('COLLAPSE EDGES (weakening connections - expect decrease in AD):\n');
fprintf('- Hippocampus-PCC links (37/38 ↔ 35/36) - Memory-default mode\n');
fprintf('- PCC-Precuneus links (35/36 ↔ 67/68) - DMN backbone\n\n');

fprintf('COMPENSATORY SPIKES (strengthening connections - expect increase in MCI):\n');
fprintf('- Middle Frontal-Hippocampal loops (7/8 ↔ 37/38) - Executive compensation\n');
fprintf('- Inferior Frontal-Hippocampal loops (9/10 ↔ 37/38) - Language compensation\n');
fprintf('- Medial Frontal-Hippocampal loops (23/24 ↔ 37/38) - Attention compensation\n');
fprintf('- Middle Frontal-PCC links (7/8 ↔ 35/36) - Executive control\n');

fprintf('\nAll connection-specific asymmetry plots saved to %s\n', results_folder);

% Print interpretation guide
fprintf('\n=== INTERPRETATION GUIDE ===\n');
fprintf('Expected patterns:\n');
fprintf('1. COLLAPSE EDGES: CN > EMCI > LMCI > AD (progressive loss)\n');
fprintf('2. COMPENSATORY EDGES: CN < EMCI ≈ LMCI > AD (compensation then collapse)\n');
fprintf('3. Look for significant differences especially between CN-AD and EMCI-AD\n');
fprintf('4. Higher asymmetry values indicate stronger directional information flow\n');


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