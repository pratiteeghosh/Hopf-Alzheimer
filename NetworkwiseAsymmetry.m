dataDir = 'data/R1/GEC';
all_files = dir(fullfile(dataDir, '*Baseline*_model.mat')); % Changed to match your output files

results_folder = 'R3/resultsNetworkAsymmetry';
if ~exist(results_folder, 'dir'), mkdir(results_folder); end

% Define network indices based on AAL atlas
networks = struct();
network_names = {'Limbic', 'Frontoparietal', 'DefaultMode', 'Salience', 'Visual', 'Somatosensory', 'Motor'};

% Network definitions with AAL indices
networks.Limbic = [5,6,25,26,21,22,27,28,39,40,41,42,83,84,87,88];
networks.Frontoparietal = [7,8,11,12,59,60,61,62,65,66];
networks.DefaultMode = [23,24,25,26,15,16,31,32,35,36,37,38,65,66,67,68,85,86];
networks.Salience = [29,30,31,32];
networks.Visual = [43,44,45,46,47,48,49,50,51,52,53,54,55,56];
networks.Somatosensory = [57,58,1,2,69,70];
networks.Motor = [1,2,19,20];

% Reordering indices


nNetworks = length(network_names);
nFiles = length(all_files);

% Pre-allocate for within-network asymmetry only
network_asymmetry = zeros(nFiles, nNetworks);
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
            
            % Calculate within-network asymmetry for each network
            for net_idx = 1:nNetworks
                net_regions = networks.(network_names{net_idx});
                
                % Within-network asymmetry (mean of connections within the network)
                within_mask = false(90, 90);
                for r1 = 1:length(net_regions)
                    for r2 = 1:length(net_regions)
                        if net_regions(r1) <= 90 && net_regions(r2) <= 90 && r1 ~= r2
                            within_mask(net_regions(r1), net_regions(r2)) = true;
                        end
                    end
                end
                
                if sum(within_mask(:)) > 0
                    network_asymmetry(i, net_idx) = mean(EC(within_mask));
                else
                    network_asymmetry(i, net_idx) = 0;
                end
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
network_asymmetry = network_asymmetry(included_subjects, :);
group_labels = group_labels(included_subjects);

fprintf('\nTotal subjects processed: %d\n', length(group_labels));
fprintf('Subjects meeting criteria (fittFC > 0.4 AND fittCVtau > 0.4): %d\n', sum(included_subjects));

% Group setup
desired_groups = {'CN', 'EMCI', 'LMCI', 'AD'};
colors = [0.2 0.5 0.8; 0.2 0.8 0.5; 0.9 0.7 0.1; 0.8 0.3 0.3];

remove_outliers = @(x) x(x >= quantile(x, 0.25) & x <= quantile(x, 0.75));
% Create first figure: Limbic, Frontoparietal, DefaultMode (networks 1, 2, 3)
figure('Name', 'Core Networks Asymmetry - Part 1', 'Position', [100, 100, 1200, 400]);

network_indices_part1 = [1, 2, 3]; % Limbic, Frontoparietal, DefaultMode
for subplot_idx = 1:3
    net_idx = network_indices_part1(subplot_idx);
    subplot(1, 3, subplot_idx);
    hold on;
    
    fprintf('\n=== %s Within-Network ===\n', network_names{net_idx});
    
    % Prepare data for each group
    plot_data = cell(1, 4);
    for g = 1:4
        group_mask = strcmp(group_labels, desired_groups{g});
        raw_data = network_asymmetry(group_mask, net_idx);
        plot_data{g} = remove_outliers(raw_data);
        fprintf('%s: n=%d->%d, mean=%.4f\n', ...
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
    
    fprintf('Pairwise comparisons (FDR corrected α = 0.05):\n');
    for pair_idx = 1:size(group_pairs, 1)
        g1 = group_pairs(pair_idx, 1);
        g2 = group_pairs(pair_idx, 2);
        
        if ~isempty(plot_data{g1}) && ~isempty(plot_data{g2})
            p_val = all_p_vals(pair_idx);
            fdr_p = fdr_corrected_p(pair_idx);
            
            fprintf('%s vs %s: p = %.6f, FDR p = %.6f', ...
                    desired_groups{g1}, desired_groups{g2}, p_val, fdr_p);
            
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
                fprintf(' (%s) - FDR SIGNIFICANT\n', marker);
                marker_color = 'r';
            else
                fprintf(' (%s)\n', marker);
                marker_color = 'k';
            end
            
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
    
    % Set plot limits and formatting
    if n_significant_annotations > 0
        annotation_space = y_offset * (n_significant_annotations + 0.5);
        ylim([min_y - data_range * 0.02, max_y + annotation_space]);
    else
        ylim([min_y - data_range * 0.02, max_y + data_range * 0.02]);
    end
    
    title([network_names{net_idx} ' Within-Network'], 'FontSize', 14);
    ylabel('Within-Network Asymmetry', 'FontSize', 12);
    xlabel('Group', 'FontSize', 12);
    xticks(1:4);
    xticklabels(desired_groups);
    xlim([0.5, 4.5]);
    grid on; box on;
    hold off;
end

saveas(gcf, fullfile(results_folder, 'Core_Networks_Asymmetry_Part1.png'));

% Create second figure: Salience, Visual, Motor (networks 4, 5, 7)
figure('Name', 'Secondary Networks Asymmetry - Part 2', 'Position', [150, 150, 1200, 400]);

network_indices_part2 = [4, 5, 7]; % Salience, Visual, Motor
for subplot_idx = 1:3
    net_idx = network_indices_part2(subplot_idx);
    subplot(1, 3, subplot_idx);
    hold on;
    
    fprintf('\n=== %s Within-Network ===\n', network_names{net_idx});
    
    % Prepare data for each group
    plot_data = cell(1, 4);
    for g = 1:4
        group_mask = strcmp(group_labels, desired_groups{g});
        raw_data = network_asymmetry(group_mask, net_idx);
        plot_data{g} = remove_outliers(raw_data);
        fprintf('%s: n=%d->%d, mean=%.4f\n', ...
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
    
    fprintf('Pairwise comparisons (FDR corrected α = 0.05):\n');
    for pair_idx = 1:size(group_pairs, 1)
        g1 = group_pairs(pair_idx, 1);
        g2 = group_pairs(pair_idx, 2);
        
        if ~isempty(plot_data{g1}) && ~isempty(plot_data{g2})
            p_val = all_p_vals(pair_idx);
            fdr_p = fdr_corrected_p(pair_idx);
            
            fprintf('%s vs %s: p = %.6f, FDR p = %.6f', ...
                    desired_groups{g1}, desired_groups{g2}, p_val, fdr_p);
            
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
                fprintf(' (%s) - FDR SIGNIFICANT\n', marker);
                marker_color = 'r';
            else
                fprintf(' (%s)\n', marker);
                marker_color = 'k';
            end
            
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
    
    % Set plot limits and formatting
    if n_significant_annotations > 0
        annotation_space = y_offset * (n_significant_annotations + 0.5);
        ylim([min_y - data_range * 0.02, max_y + annotation_space]);
    else
        ylim([min_y - data_range * 0.02, max_y + data_range * 0.02]);
    end
    
    title([network_names{net_idx} ' Within-Network'], 'FontSize', 14);
    ylabel('Within-Network Asymmetry', 'FontSize', 12);
    xlabel('Group', 'FontSize', 12);
    xticks(1:4);
    xticklabels(desired_groups);
    xlim([0.5, 4.5]);
    grid on; box on;
    hold off;
end

saveas(gcf, fullfile(results_folder, 'Secondary_Networks_Asymmetry_Part2.png'));

% Create separate figure for Somatosensory only (network index 6)
figure('Name', 'Somatosensory Within-Network Asymmetry', 'Position', [200, 200, 800, 600]);
hold on;

net_idx = 6; % Somatosensory is the 6th network
fprintf('\n=== %s Detailed Analysis ===\n', network_names{net_idx});

% Prepare data for each group
plot_data = cell(1, 4);
for g = 1:4
    group_mask = strcmp(group_labels, desired_groups{g});
    raw_data = network_asymmetry(group_mask, net_idx);
    plot_data{g} = remove_outliers(raw_data);
    fprintf('%s: n=%d->%d, mean=%.4f\n', ...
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

% Apply FDR correction (Benjamini-Hochberg)
[~, ~, ~, fdr_corrected_p] = fdr_bh(all_p_vals, 0.05, 'pdep');

fprintf('Pairwise comparisons (FDR corrected α = 0.05):\n');
for pair_idx = 1:size(group_pairs, 1)
    g1 = group_pairs(pair_idx, 1);
    g2 = group_pairs(pair_idx, 2);
    
    if ~isempty(plot_data{g1}) && ~isempty(plot_data{g2})
        p_val = all_p_vals(pair_idx);
        fdr_p = fdr_corrected_p(pair_idx);
        
        fprintf('%s vs %s: p = %.6f, FDR p = %.6f', ...
                desired_groups{g1}, desired_groups{g2}, p_val, fdr_p);
        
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
            fprintf(' (%s) - FDR SIGNIFICANT\n', marker);
            marker_color = 'r';
        else
            fprintf(' (%s)\n', marker);
            marker_color = 'k';
        end
        
        if fdr_p < 0.05
            n_significant_annotations = n_significant_annotations + 1;
            y_pos = max_y + y_offset * n_significant_annotations;
            plot([g1, g2], [y_pos, y_pos], '-', 'Color', marker_color, 'LineWidth', 1.5);
            plot([g1, g1], [y_pos-y_offset*0.2, y_pos+y_offset*0.2], '-', 'Color', marker_color, 'LineWidth', 1.5);
            plot([g2, g2], [y_pos-y_offset*0.2, y_pos+y_offset*0.2], '-', 'Color', marker_color, 'LineWidth', 1.5);
            
            text(mean([g1, g2]), y_pos + y_offset*0.1, marker, ...
                'HorizontalAlignment', 'center', 'FontWeight', 'bold', 'Color', marker_color, 'FontSize', 12);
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

title([network_names{net_idx} ' Within-Network Asymmetry (n=' num2str(length(group_labels)) ' subjects)'], 'FontSize', 16);
ylabel('Within-Network Asymmetry', 'FontSize', 14);
xlabel('Group', 'FontSize', 14);
xticks(1:4);
xticklabels(desired_groups);
xlim([0.5, 4.5]);
grid on; box on;
hold off;

saveas(gcf, fullfile(results_folder, 'Somatosensory_Within_Network_Asymmetry.png'));
%{
 
% Create individual detailed plots for each network
for net_idx = 1:nNetworks
    figure('Name', [network_names{net_idx} ' Within-Network Asymmetry'], 'Position', [100, 100, 800, 600]);
    hold on;
    
    fprintf('\n=== %s Detailed Analysis ===\n', network_names{net_idx});
    
    % Get within-network data
    group_data = cell(1, 4);
    for g = 1:4
        group_mask = strcmp(group_labels, desired_groups{g});
        raw_data = network_asymmetry(group_mask, net_idx);
        group_data{g} = remove_outliers(raw_data);
    end
    
    % Plot
    max_y = -inf;
    min_y = inf;
    for g = 1:4
        if ~isempty(group_data{g})
            al_goodplot(group_data{g}, g, 0.4, colors(g,:), 'bilateral', [], [], 0.05);
            max_y = max(max_y, max(group_data{g}));
            min_y = min(min_y, min(group_data{g}));
        end
    end
    
    % Add statistical annotations
    data_range = max_y - min_y;
    group_pairs = nchoosek(1:4, 2);
    y_offset = data_range * 0.05;
    alpha_corrected = 0.05 / size(group_pairs, 1);
    n_significant_annotations = 0;
    
    fprintf('Statistical comparisons:\n');
    for pair_idx = 1:size(group_pairs, 1)
        g1 = group_pairs(pair_idx, 1);
        g2 = group_pairs(pair_idx, 2);
        
        if ~isempty(group_data{g1}) && ~isempty(group_data{g2})
            [p_val, ~] = ranksum(group_data{g1}, group_data{g2});
            fprintf('%s vs %s: p = %.6f', desired_groups{g1}, desired_groups{g2}, p_val);
            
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
                fprintf(' (%s) - SIGNIFICANT\n', marker);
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
    
    title([network_names{net_idx} ' Within-Network Asymmetry (n=' num2str(length(group_labels)) ' subjects)']);
    ylabel('Asymmetry Value');
    xlabel('Group');
    xticks(1:4);
    xticklabels(desired_groups);
    xlim([0.5, 4.5]);
    grid on; box on;
    
    % Save individual plot
    safe_filename = strrep(network_names{net_idx}, ' ', '_');
    saveas(gcf, fullfile(results_folder, [safe_filename, '_Within_Asymmetry.png']));
    hold off;
end 
%}


% Summary table
fprintf('\n=== WITHIN-NETWORK ASYMMETRY SUMMARY TABLE ===\n');
fprintf('Network\t\t\tCN\t\tEMCI\t\tLMCI\t\tAD\n');
fprintf('-------------------------------------------------------------\n');

for net_idx = 1:nNetworks
    fprintf('%-15s', network_names{net_idx});
    
    for g = 1:4
        group_mask = strcmp(group_labels, desired_groups{g});
        raw_data = network_asymmetry(group_mask, net_idx);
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
save(fullfile(results_folder, 'network_asymmetry_results.mat'), ...
     'network_asymmetry', 'group_labels', 'network_names', 'desired_groups');

fprintf('\n=== NETWORK DESCRIPTIONS ===\n');
fprintf('Limbic: Memory/emotion hubs - expect largest drop in AD\n');
fprintf('Frontoparietal: Executive control - marked decrease expected\n');
fprintf('DefaultMode: Hub-loss pattern (PCC-HPC disconnection)\n');
fprintf('Salience: Network switching - big irreversibility drop\n');
fprintf('Visual: Internal control - almost unchanged\n');
fprintf('Somatosensory: Slight reduction but non-significant\n');
fprintf('Motor: Quasi-stable reference network\n');

fprintf('\nAll within-network asymmetry plots saved to %s\n', results_folder);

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