% calculation of empirical frequency for each node, in each subject, in
% each condition

dataFolder = fullfile('data', 'ADNI_AAL116');
outFolder = fullfile('data','R1','F_diff');

if ~exist(outFolder, 'dir')
    mkdir(outFolder);
end
files    =  dir(fullfile(dataFolder,'*.mat'));
fprintf('Number of baseline files: %d\n', length(files));

patients = erase({files.name}','.mat');

TR = 3;

for i = 1:length(files)
        pt = patients{i};
        filePath = fullfile(dataFolder,[pt,'.mat']);
       
        fprintf('Loading Data for %s\n', pt);
        data = load(filePath);
        ts = data.fMRI_parcel(1:90, 20:120);
    
        clear signal_filt Power_Areas;
    
        
        
        % Number of Nodes (N), Number of Timepoint after reduction
        [N, Tmax]=size(ts);
            
        Ts = Tmax*TR;                % The time length of the scan
        freq = (0:Tmax/2-1)/Ts;      % Frequency of the scan
        nfreqs=length(freq);         % Half of the total timepoints

        for seed=1:N
            % At node level computing the discrete Fourier transform after the
            % zscore normalisation of the timeseries and take only the absolute
            % values
            pw = abs(fft(zscore(ts(seed, :))));
    
            % This is taking the first half of the timepoints and elevating
            % every number to the power of 2/frequency(TT/TR)
            PowSpect = pw(1:floor(Tmax/2)).^2/(Tmax/TR);
    
            % Applying gaussian filter to the Power Spectra
            Power_Areas = gaussfilt(freq, PowSpect, 0.005);
            
            % Obtaining the Brain Areas that possess the max Power
            [~, index] = max(Power_Areas); % look for index of the the maximum power
            index = squeeze(index);
            
            % Saving per subject and seed the freq value associated with the max
            % Power Area
            F_diff_blocks(1, seed) = freq(index); % save the frequency which has highest power
            fprintf('  Subject %s, Node %d, Frequency: %.4f Hz\n', pt, seed, F_diff_blocks(1, seed));
        
        end
        
        % Save results
        disp('  Save data_blocks + f_blocks')
        save(fullfile(outFolder, [pt,'_f_diff.mat']), 'F_diff_blocks', 'ts');
    
end