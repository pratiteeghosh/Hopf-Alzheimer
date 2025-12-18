%% Preprocess Structural Connectivity Matrix
% This script performs two operations on a structural connectivity (SC) matrix:
%   1. Applies a threshold to mask values below 1000
%   2. Sets all homotopic connections to half of the maximum value in the matrix
%
% Homotopic connections are those between corresponding regions in left and right
% hemispheres, following the AAL-90 ordering where regions are ordered as 
% [Left Hemisphere, Right Hemisphere]

clear; clc; close all;

%% Load the SC matrix
% Specify path to your SC matrix file
scFilePath = 'data/SC_aal.mat';

SC_data = load(scFilePath);
    
SC_orig = SC_data.mat;
    
% Ensure matrix is square
if size(SC_orig, 1) ~= size(SC_orig, 2)
    error('SC matrix must be square. Current dimensions: %dx%d', size(SC_orig, 1), size(SC_orig, 2));
end

% Check for 90x90 matrix (AAL-90)
n = size(SC_orig, 1);
if n ~= 90
    warning('Expected 90x90 matrix for AAL-90 parcellation. Got %dx%d.', n, n);
    fprintf('Proceeding with assumption that first half are left hemisphere regions and second half are right hemisphere.\n');
end

%% Step 1: Set values below threshold to zero
threshold = 0;
SC_thresholded = SC_orig;
SC_thresholded(SC_orig < threshold) = 0;

% Count how many connections were set to zero
masked_count = sum(sum(SC_orig > 0 & SC_orig < threshold));
above_threshold_count = sum(sum(SC_orig >= threshold));
total_nonzero = sum(sum(SC_orig > 0));

fprintf('Applied threshold of %d to SC matrix:\n', threshold);
fprintf('  - Original non-zero connections: %d\n', total_nonzero);
fprintf('  - Connections set to zero: %d (%.1f%%)\n', masked_count, 100*masked_count/total_nonzero);
fprintf('  - Connections above threshold: %d (%.1f%%)\n', above_threshold_count, 100*above_threshold_count/total_nonzero);

%% Step 2: Set homotopic connections to half of maximum value
% Find maximum value in the original matrix
max_value = max(SC_orig(:));
homotopic_value = max_value / 8;

fprintf('Setting homotopic connections to %.1f (half of max value: %.1f)\n', homotopic_value, max_value);

% Create final SC matrix with both operations
SC_final = SC_thresholded;

% For AAL-90 parcellation with standard ordering:
% Region pairs (1,2), (3,4), (5,6), etc. are homotopic pairs
% where odd indices are left hemisphere and even indices are right hemisphere
num_pairs = n/2;  % Assuming n is even (90 for AAL-90)

% Check if n is even (expected for AAL-90 with n=90)
if mod(n, 2) == 0
    homotopic_count = 0;
    for i = 1:2:n-1  % Loop through odd indices (1,3,5,...)
        j = i + 1;   % Corresponding even index (2,4,6,...)
        
        % Set bidirectional connections (i→j and j→i)
        SC_final(i, j) = homotopic_value;
        SC_final(j, i) = homotopic_value;
        homotopic_count = homotopic_count + 1;
    end
    
    fprintf('Set %d pairs of homotopic connections (regions [1,2], [3,4], etc.)\n', homotopic_count);
else
    warning('Matrix size is odd. Cannot determine homotopic pairs accurately.');
end

%% Visualize the changes
figure('Position', [50, 50, 1200, 400]);

% Original SC matrix
subplot(1, 3, 1);
imagesc(SC_orig);
colorbar;
title('Original SC Matrix');
axis square;
colormap(hot);

% Thresholded matrix
subplot(1, 3, 2);
imagesc(SC_thresholded);
colorbar;
title(sprintf('Thresholded SC Matrix (>= %d)', threshold));
axis square;

% Final matrix with homotopic connections
subplot(1, 3, 3);
imagesc(SC_final);
colorbar;
title('Final SC Matrix with Homotopic Connections');
axis square;

%% Save the processed matrix
output_file = 'data/SC_aal_processed4.mat';
SC = SC_final;  % Use standard variable name for saving
save(output_file, 'SC');
fprintf('Processed SC matrix saved to %s\n', output_file);

% Optional: Display sparsity of final matrix
nonzero_final = sum(sum(SC_final > 0));
sparsity = 1 - (nonzero_final / (n*n));
fprintf('Final matrix sparsity: %.2f%%\n', sparsity*100);

%% Additional analysis: Compare connectivity patterns
% Check distribution of values
figure('Position', [50, 500, 1200, 400]);

% Original values histogram
subplot(1, 3, 1);
hist_edges = logspace(0, log10(max_value*1.1), 50);
histogram(SC_orig(SC_orig > 0), hist_edges);
set(gca, 'XScale', 'log');
title('Original SC Values (Non-zero)');
xlabel('Connection Strength (log scale)');
ylabel('Count');
% Add threshold line
hold on;
line([threshold, threshold], ylim, 'Color', 'g', 'LineWidth', 2, 'LineStyle', '--');
text(threshold*1.1, 0.9*max(ylim), 'Threshold', 'Color', 'g', 'FontWeight', 'bold');

% Thresholded values
subplot(1, 3, 2);
histogram(SC_thresholded(SC_thresholded > 0), hist_edges);
set(gca, 'XScale', 'log');
title(sprintf('Thresholded SC Values (>= %d)', threshold));
xlabel('Connection Strength (log scale)');
ylabel('Count');

% Final matrix values
subplot(1, 3, 3);
histogram(SC_final(SC_final > 0), hist_edges);
set(gca, 'XScale', 'log');
title('Final SC Values');
xlabel('Connection Strength (log scale)');
ylabel('Count');
hold on;
% Add line for homotopic value
if homotopic_value > 0
    line([homotopic_value, homotopic_value], ylim, 'Color', 'r', 'LineWidth', 2, 'LineStyle', '--');
    text(homotopic_value*1.1, 0.9*max(ylim), 'Homotopic', 'Color', 'r', 'FontWeight', 'bold');
end