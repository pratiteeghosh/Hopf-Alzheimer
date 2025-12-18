%% Linear hopf model optimisation script - PER SUBJECT

% This script will optimise the structural connectivity connectivity through iterative
% learning, leading to a minimised error between the empirical FC and the
% simulated FC PER SUBJECT
clear all;
clc;

dataFolder = fullfile('data', 'R1', 'F_diff');
outDir = fullfile('data', 'R1','GEC');

if ~exist(outDir, 'dir')
    mkdir(outDir);
end

% ------------------------------------------------------------------------
% Dataset parameters
N = 90;    % number of nodes
TR = 3;     % s 
tau = 1;    % s

% Structural connectivity
C = load('data/SC_aal_processed4.mat');
C = C.SC;

maxC = 0.2;
C = C/max(max(C))*maxC; 

% Parameters of the model
sigma = 0.01;
epsFC = 0.0004;
epsCOV = 0.0001;

% Get list of patients
files    = dir(fullfile(dataFolder,'*.mat'));
fprintf('Number of baseline files: %d\n', length(files));
nPats    = numel(files);
patients = erase({files.name}','_f_diff.mat');

for i = 1:nPats
    pt = patients{i};
    filePath = fullfile(dataFolder,[pt,'_f_diff.mat']);

    % skip if save file already exists
    if exist(fullfile(outDir, [pt,'_model.mat']), 'file')
        fprintf('File already exists for %s, skipping...\n', pt);
        continue; % Skip to the next patient
    end

    fprintf('Loading Data for %s\n', pt);
    data = load(filePath);
    results = struct;

    % Working with the Timepoints x Nodes (tst)   
    tst = data.ts';
    
    % Number of time points
    Tm=size(tst, 1); 
    
            
    
    
    % Computing Functional Connectivity
    FCemp=corrcoef(tst); % tst is ts transposed
    
    % Covariation of the timeseries analysis Timepoints x Nodes
    COVemp = cov(tst);
    
    for s=1:N
        for j=1:N
            sigratio(s,j)=1/sqrt(COVemp(s,s))/sqrt(COVemp(j,j));
            % Compute the cross-covariance between two brain areas at all
            % timepoints with a lag tau
            [clag lags] = xcov(tst(:,s),tst(:,j),tau); 
            indx=find(lags==tau);
            % Normalizing the empirical cross covariation between two brain
            % areas across time
            COVtauemp(s,j)=clag(indx)/size(tst,1);
        end
    end
    % Multiplying the empirical COV matrix per subject times the sigratio
    COVtauemp = COVtauemp.*sigratio;
    COVtauemp = COVtauemp;
    
    %%%%%%%% MODEL OPTIMISATION
    Cnew = C;   % // structural connectivity
    olderror=100000;
    
    disp(['       Starting model optimization'])
    tic
            
    for iter=1:5000
    
        % Linear Hopf FC
        [FCsim, COVsim, COVsimtotal, A] = hopf_int(Cnew, data.F_diff_blocks, sigma); 
        COVtausim = expm((tau*TR)*A)*COVsimtotal;
        COVtausim = COVtausim(1:N,1:N);
            
        for s=1:N
            for j=1:N
                sigratiosim(s,j)=1/sqrt(COVsim(s,s))/sqrt(COVsim(j,j));
            end
        end
                
        COVtausim=COVtausim.*sigratiosim;
        results.LIN_HOPF_INDIV.errorFC(iter)=mean(mean((FCemp-FCsim).^2));
        results.LIN_HOPF_INDIV.errorCOVtau(iter)=mean(mean((COVtauemp-COVtausim).^2));
    
        if mod(iter,100)<0.1
            errornow=mean(mean((FCemp-FCsim).^2)) + mean(mean((COVtauemp-COVtausim).^2));
            results.LIN_HOPF_INDIV.errornow_hist(iter)=errornow;
            if  (olderror-errornow)/errornow<0.001
                % break;
            end
            if  olderror<errornow
                break
            end
            olderror=errornow;
        end
    
        for s=1:N  %% learning
            for j=1:N
                if (C(s,j)>0 || j==N/2+s)   
                    Cnew(s,j)=Cnew(s,j)+epsFC*(FCemp(s,j)-FCsim(s,j)) ...
                        +epsCOV*(COVtauemp(s,j)-COVtausim(s,j));
                    if Cnew(s,j)<0
                        Cnew(s,j)=0;
                    end
                end
            end
        end
        Cnew = Cnew/max(max(Cnew))*maxC;
    end
    
    %%%%%%%%%%% RESULTS
    
    toc
    GEC=Cnew;
    results.LIN_HOPF_INDIV.GEC = GEC;
    [FCsim, COVsim, COVsimtotal, A] = hopf_int(GEC, data.F_diff_blocks, sigma);
    COVtausim = expm((tau*TR)*A)*COVsimtotal;
    COVtausim = COVtausim(1:N, 1:N);
            
    for s=1:N
        for j=1:N
            sigratiosim(s,j) = 1/sqrt(COVsim(s,s))/sqrt(COVsim(j,j));
        end
    end

    COVtausim = COVtausim.*sigratiosim;
    results.LIN_HOPF_INDIV.COVtausim= COVtausim;
    results.LIN_HOPF_INDIV.fittFC = corr2(FCemp, FCsim);
    results.LIN_HOPF_INDIV.fittCVtau = corr2(COVtauemp, COVtausim);
    

    disp('       Save results')    
    
    % Save results 
    save(fullfile(outDir, [pt,'_model.mat']), 'results');
    
end
disp('All done!');