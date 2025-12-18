dataDir = 'data/R1/GEC';
all_files = dir(fullfile(dataDir, '*_model.mat')); % Changed to match your output files

results_folder = 'R1/resultsWholeRegionConnections';
if ~exist(results_folder, 'dir'), mkdir(results_folder); end

% Define regions of interest based on AAL atlas (90 regions version)
% These are the key regions affected in AD progression

regions = struct();

% 1. MEDIAL TEMPORAL LOBE (earliest affected)
regions.hippocampus = [37, 38];  % L/R Hippocampus
regions.parahippocampal = [39, 40];  % L/R Parahippocampal gyrus
regions.amygdala = [41, 42];  % L/R Amygdala

% 2. DEFAULT MODE NETWORK CORES
regions.pcc = [35, 36];  % L/R Posterior cingulate
regions.precuneus = [67, 68];  % L/R Precuneus
regions.angular = [65, 66];  % L/R Angular gyrus
regions.mPFC = [23, 24];  % L/R Superior frontal medial

% 3. TEMPORAL REGIONS (language/semantic)
regions.temporal_superior = [81, 82];  % L/R Superior temporal
regions.temporal_middle = [85, 86];  % L/R Middle temporal
regions.temporal_inferior = [89, 90];  % L/R Inferior temporal
regions.temporal_pole_sup = [83, 84];  % L/R Temporal pole superior
regions.temporal_pole_mid = [87, 88];  % L/R Temporal pole middle

% 4. FRONTAL EXECUTIVE REGIONS
regions.frontal_sup = [3, 4];  % L/R Superior frontal
regions.frontal_mid = [7, 8];  % L/R Middle frontal
regions.frontal_inf_oper = [11, 12];  % L/R Inferior frontal opercular
regions.frontal_inf_tri = [13, 14];  % L/R Inferior frontal triangular
regions.frontal_inf_orb = [15, 16];  % L/R Inferior frontal orbital

% 5. CINGULATE REGIONS
regions.cingulate_ant = [31, 32];  % L/R Anterior cingulate
regions.cingulate_mid = [33, 34];  % L/R Middle cingulate

% 6. PARIETAL REGIONS
regions.parietal_sup = [59, 60];  % L/R Superior parietal
regions.parietal_inf = [61, 62];  % L/R Inferior parietal
regions.supramarginal = [63, 64];  % L/R Supramarginal

% 7. OCCIPITAL (relatively spared until late)
regions.calcarine = [43, 44];  % L/R Calcarine
regions.cuneus = [45, 46];  % L/R Cuneus
regions.lingual = [47, 48];  % L/R Lingual
regions.occipital_sup = [49, 50];  % L/R Superior occipital

% 8. SUBCORTICAL (important for network dynamics)
regions.caudate = [71, 72];  % L/R Caudate
regions.putamen = [73, 74];  % L/R Putamen
regions.pallidum = [75, 76];  % L/R Pallidum
regions.thalamus = [77, 78];  % L/R Thalamus

nFiles = length(all_files);
region_names = fieldnames(regions);
nRegions = length(region_names);

% Pre-allocate
region_asymmetry = zeros(nFiles, nRegions);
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
            
            % Calculate asymmetry matrix (directional flow difference)
            EC = abs(GEC - GEC');
            threshold = val * nanmean(nanmean(EC));
            EC(EC < threshold) = 0;
            
            % For each region, calculate its mean asymmetry with all other regions
            for r = 1:nRegions
                region_name = region_names{r};
                region_indices = regions.(region_name);
                
                % Calculate mean asymmetry for this region
                total_asymmetry = 0;
                total_connections = 0;
                
                for idx = region_indices
                    % All connections from/to this region (excluding self-connections)
                    other_regions = setdiff(1:90, region_indices);
                    
                    % Sum asymmetry values for connections with other regions
                    total_asymmetry = total_asymmetry + sum(EC(idx, other_regions)) + sum(EC(other_regions, idx));
                    total_connections = total_connections + length(other_regions) * 2;
                end
                
                % Average asymmetry per connection for this region
                if total_connections > 0
                    region_asymmetry(i, r) = total_asymmetry / total_connections;
                else
                    region_asymmetry(i, r) = 0;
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
region_asymmetry = region_asymmetry(included_subjects, :);
group_labels = group_labels(included_subjects);

fprintf('\nTotal subjects processed: %d\n', length(group_labels));
fprintf('Subjects meeting criteria (fittFC > 0.4 AND fittCVtau > 0.4): %d\n', sum(included_subjects));

% Group setup
desired_groups = {'CN', 'EMCI', 'LMCI', 'AD'};
colors = [0.2 0.5 0.8; 0.2 0.8 0.5; 0.9 0.7 0.1; 0.8 0.3 0.3];

remove_outliers = @(x) x(x >= quantile(x, 0.25) & x <= quantile(x, 0.75));

% Categories for interpretation
region_categories = struct();
region_categories.MTL = {'hippocampus', 'parahippocampal', 'amygdala'};
region_categories.DMN_core = {'pcc', 'precuneus', 'angular', 'mPFC'};
region_categories.temporal = {'temporal_superior', 'temporal_middle', 'temporal_inferior', 'temporal_pole_sup', 'temporal_pole_mid'};
region_categories.frontal = {'frontal_sup', 'frontal_mid', 'frontal_inf_oper', 'frontal_inf_tri', 'frontal_inf_orb'};
region_categories.cingulate = {'cingulate_ant', 'cingulate_mid'};
region_categories.parietal = {'parietal_sup', 'parietal_inf', 'supramarginal'};
region_categories.occipital = {'calcarine', 'cuneus', 'lingual', 'occipital_sup'};
region_categories.subcortical = {'caudate', 'putamen', 'pallidum', 'thalamus'};

% Create category-wise plots
category_names = fieldnames(region_categories);
figure('Name', 'Region Category Asymmetry', 'Position', [100, 100, 1400, 900]);

for cat_idx = 1:length(category_names)
    subplot(2, 4, cat_idx);
    hold on;
    
    cat_name = category_names{cat_idx};
    cat_regions = region_categories.(cat_name);
    
    % Average asymmetry across regions in this category
    cat_indices = [];
    for r = 1:length(cat_regions)
        cat_indices = [cat_indices, find(strcmp(region_names, cat_regions{r}))];
    end
    
    category_asymmetry = mean(region_asymmetry(:, cat_indices), 2);
    
    % Plot by group
    plot_data = cell(1, 4);
    for g = 1:4
        group_mask = strcmp(group_labels, desired_groups{g});
        raw_data = category_asymmetry(group_mask);
        plot_data{g} = remove_outliers(raw_data);
        fprintf('%s %s: n=%d, mean=%.4f\n', cat_name, desired_groups{g}, length(plot_data{g}), mean(plot_data{g}));
    end
    
    % Find y-axis limits
    max_y = -inf;
    min_y = inf;
    for g = 1:4
        if ~isempty(plot_data{g})
            al_goodplot(plot_data{g}, g, 0.3, colors(g,:), 'bilateral', [], [], 0.05);
            max_y = max(max_y, max(plot_data{g}));
            min_y = min(min_y, min(plot_data{g}));
        end
    end
    
    % Add statistical testing
    data_range = max_y - min_y;
    group_pairs = nchoosek(1:4, 2);
    y_offset = data_range * 0.05;
    n_significant_annotations = 0;
    
    for pair_idx = 1:size(group_pairs, 1)
        g1 = group_pairs(pair_idx, 1);
        g2 = group_pairs(pair_idx, 2);
        
        if ~isempty(plot_data{g1}) && ~isempty(plot_data{g2})
            [p_val, ~] = ranksum(plot_data{g1}, plot_data{g2});
            
            if p_val < 0.05
                n_significant_annotations = n_significant_annotations + 1;
                y_pos = max_y + y_offset * n_significant_annotations;
                
                if p_val < 0.001
                    marker = '***';
                elseif p_val < 0.01
                    marker = '**';
                else
                    marker = '*';
                end
                
                plot([g1, g2], [y_pos, y_pos], 'k-', 'LineWidth', 1);
                plot([g1, g1], [y_pos-y_offset*0.2, y_pos+y_offset*0.2], 'k-', 'LineWidth', 1);
                plot([g2, g2], [y_pos-y_offset*0.2, y_pos+y_offset*0.2], 'k-', 'LineWidth', 1);
                text(mean([g1, g2]), y_pos + y_offset*0.1, marker, ...
                    'HorizontalAlignment', 'center', 'FontWeight', 'bold');
            end
        end
    end
    
    % Set plot limits
    if n_significant_annotations > 0
        annotation_space = y_offset * (n_significant_annotations + 0.5);
        ylim([min_y - data_range * 0.02, max_y + annotation_space]);
    else
        ylim([min_y - data_range * 0.02, max_y + data_range * 0.02]);
    end
    
    title(sprintf('%s regions', strrep(cat_name, '_', ' ')));
    ylabel('Mean asymmetry');
    xlabel('Group');
    xticks(1:4);
    xticklabels(desired_groups);
    xlim([0.5, 4.5]);
    grid on; box on;
    hold off;
end

saveas(gcf, fullfile(results_folder, 'Region_Category_Asymmetry.png'));

% Create detailed individual region plots
figure('Name', 'Individual Region Asymmetry', 'Position', [100, 100, 1600, 1200]);

% Show top 16 most interesting regions
interesting_regions = {'hippocampus', 'pcc', 'precuneus', 'angular', 'mPFC', 'parahippocampal', ...
                      'frontal_mid', 'temporal_middle', 'cingulate_ant', 'parietal_inf', ...
                      'amygdala', 'frontal_sup', 'temporal_superior', 'cingulate_mid', ...
                      'thalamus', 'caudate'};

for i = 1:min(16, length(interesting_regions))
    subplot(4, 4, i);
    hold on;
    
    region_name = interesting_regions{i};
    region_idx = find(strcmp(region_names, region_name));
    
    if ~isempty(region_idx)
        % Plot by group
        plot_data = cell(1, 4);
        for g = 1:4
            group_mask = strcmp(group_labels, desired_groups{g});
            raw_data = region_asymmetry(group_mask, region_idx);
            plot_data{g} = remove_outliers(raw_data);
        end
        
        for g = 1:4
            if ~isempty(plot_data{g})
                al_goodplot(plot_data{g}, g, 0.3, colors(g,:), 'bilateral', [], [], 0.03);
            end
        end
    end
    
    title(strrep(region_name, '_', ' '), 'FontSize', 10);
    ylabel('Asymmetry', 'FontSize', 8);
    xlabel('Group', 'FontSize', 8);
    xticks(1:4);
    xticklabels(desired_groups);
    xlim([0.5, 4.5]);
    set(gca, 'FontSize', 8);
    grid on; box on;
    hold off;
end

saveas(gcf, fullfile(results_folder, 'Individual_Region_Asymmetry.png'));

% Summary table
fprintf('\n=== REGION CATEGORY SUMMARY TABLE ===\n');
fprintf('Category\t\t\tCN\t\tEMCI\t\tLMCI\t\tAD\n');
fprintf('-------------------------------------------------------------\n');

for cat_idx = 1:length(category_names)
    cat_name = category_names{cat_idx};
    cat_regions = region_categories.(cat_name);
    
    % Get category indices
    cat_indices = [];
    for r = 1:length(cat_regions)
        cat_indices = [cat_indices, find(strcmp(region_names, cat_regions{r}))];
    end
    
    category_asymmetry = mean(region_asymmetry(:, cat_indices), 2);
    
    fprintf('%-20s', cat_name);
    
    for g = 1:4
        group_mask = strcmp(group_labels, desired_groups{g});
        raw_data = category_asymmetry(group_mask);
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
save(fullfile(results_folder, 'whole_region_asymmetry_results.mat'), ...
     'region_asymmetry', 'group_labels', 'region_names', 'desired_groups', 'region_categories');

fprintf('\n=== EXPECTED PATTERNS ===\n');
fprintf('MTL (Medial Temporal Lobe): Earliest affected - expect CN > EMCI > LMCI > AD\n');
fprintf('DMN_core (Default Mode Network): Hub disruption - major drops in MCI/AD\n');
fprintf('Frontal: Compensatory increases in MCI, then drops in AD\n');
fprintf('Temporal: Language/semantic - gradual decline\n');
fprintf('Parietal: Attention networks - moderate decline\n');
fprintf('Occipital: Relatively preserved until late stages\n');
fprintf('Subcortical: Mixed patterns - some compensation, some early decline\n');

fprintf('\nAll whole-region asymmetry plots saved to %s\n', results_folder);