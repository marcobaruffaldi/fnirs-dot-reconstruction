clc
clear all
close all
load('S117_Color.nirs','-mat');
addpath(genpath('homer2'))
%% 1 Plot array configuration
nCh = size(SD.MeasList,1)/2;
figure;
plot3(SD.SrcPos(:,1),SD.SrcPos(:,2),SD.SrcPos(:,3),'.r','MarkerSize',10)
hold on;
plot3(SD.DetPos(:,1),SD.DetPos(:,2),SD.DetPos(:,3),'.b','MarkerSize',10)
for i = 1:nCh
    src = SD.SrcPos(SD.MeasList(i,1),:);
    det = SD.DetPos(SD.MeasList(i,2),:);
    plot3([src(1) det(1)],[src(2) det(2)],[src(3) det(3)],'g')
end

%% 2
% Compute source-detector distance and plot it as histogram
distCh = zeros(nCh,1);
for i = 1:nCh
    src = SD.SrcPos(SD.MeasList(i,1),:);
    det = SD.DetPos(SD.MeasList(i,2),:);
    distCh(i) = sqrt(sum((src-det).^2));
end
figure;
histogram(distCh,20)
xlabel('SD distance [mm]')
ylabel('N of channels')
%% 3 Identify bad channels
dRange = [0.03 3];
SNRrange = 7;
SD.MeasListAct = removeNoisyChannels(d,dRange,SNRrange); 
% Plot array configuration
figure;
plot3(SD.SrcPos(:,1),SD.SrcPos(:,2),SD.SrcPos(:,3),'.r','MarkerSize',10)
hold on;
plot3(SD.DetPos(:,1),SD.DetPos(:,2),SD.DetPos(:,3),'.b','MarkerSize',10)
for i = 1:nCh
    src = SD.SrcPos(SD.MeasList(i,1),:);
    det = SD.DetPos(SD.MeasList(i,2),:);
    if SD.MeasListAct(i) == 0
        plot3([src(1) det(1)],[src(2) det(2)],[src(3) det(3)],'m')
    else
        plot3([src(1) det(1)],[src(2) det(2)],[src(3) det(3)],'g')
    end
end
xlabel('x')
ylabel('y')
zlabel('z')
% There are 2 bad channels for each wave lengths
figure;
plot3(SD.SrcPos(:,1),SD.SrcPos(:,2),SD.SrcPos(:,3),'.r','MarkerSize',10)
hold on;
plot3(SD.DetPos(:,1),SD.DetPos(:,2),SD.DetPos(:,3),'.b','MarkerSize',10)
for i = 1:nCh
    src = SD.SrcPos(SD.MeasList(i,1),:);
    det = SD.DetPos(SD.MeasList(i,2),:);
    if SD.MeasListAct(i) == 1
        plot3([src(1) det(1)],[src(2) det(2)],[src(3) det(3)],'g')
   
    end
end
xlabel('x')
ylabel('y')
zlabel('z')
% data without bad channels
ODdRemoved = d;
ODdRemoved(:,SD.MeasListAct==0) = [];

figure; 
plot(t,ODdRemoved(:,1:end/2))
title('First Wavelength')
xlim([t(1) t(end)])
xlabel('Time [s]')
ylabel('Intensity [A.U.]')
figure; 
plot(t,ODdRemoved(:,end/2+1:end))
title('Second Wavelength')
xlim([t(1) t(end)])
xlabel('Time [s]')
ylabel('Intensity [A.U.]')

% Plot bad channels
badCh = d(:,SD.MeasListAct==0);
figure; 
plot(t,badCh(:,1:end/2))
title('Bad channels first wavelength')
xlim([t(1) t(end)])
xlabel('Time [s]')
ylabel('Intensity [A.U.]')
figure; 
plot(t,badCh(:,end/2+1:end))
title('Bad channels second wavelength')
xlim([t(1) t(end)])
xlabel('Time [s]')
ylabel('Intensity [A.U.]')
%% 4 Pre-process fNIRS data & Average optical density hemodynamic response
% Convert to optical density changes
meanValue = mean(d);
dOD = -log(abs(d)./meanValue);


% Motion artifact detection (to evaluate if wavelet is sufficient)

tMotion = 0.5;
tMask = 2;
SDThresh = 12;
AmpThresh = 0.3;
tIncMan = ones(length(t),1);
fs = 1/(t(2)-t(1));

[tInc, tIncCh] = hmrMotionArtifactByChannel(dOD, fs, SD, tIncMan, tMotion, tMask, SDThresh, AmpThresh);

% Displays artifacts in good channels, first wavelength
dodGood = dOD(:,SD.MeasListAct==1);  % only good channels

figure;
plot(t, dodGood(:, 1:end/2))  % first wavelenght
hold on;
for i = 1:length(tInc)
    if tInc(i) == 0
        lh = plot([t(i) t(i)], [-0.5 0.2], 'r', 'LineWidth', 0.5);
        lh.Color = [lh.Color 0.05]; 
    end
end
xlabel('Time [s]')
ylabel('\DeltaOD [A.U.]')
title('Motion Artifacts – Wavelength 1')
xlim([t(1) t(end)])


% How many timepoints are affected by MA
nMotionSamples = sum(tInc == 0);
percMotion = 100 * nMotionSamples / length(t);

fprintf('Motion artifact samples: %d / %d (%.2f%%)\n', nMotionSamples, length(t), percMotion);

%SPLINE motion correction - additional filtering for baseline shifts (Not
%explicitly requested)

p = 0.99;  % param for smoothing
dODSpline = hmrMotionCorrectSpline(dOD, t, SD, tIncCh, p);


%Wavelet motion correction
iqr = 0.5;
dodWavelet = hmrMotionCorrectWavelet(dODSpline,SD,iqr);

% Band-pass filter
fs = 1/(t(2)-t(1));
lowerCutOff = 0.01;
higherCutOff = 0.5;
dODFilt = hmrBandpassFilt(dodWavelet,fs,lowerCutOff,higherCutOff);

%d Block average
tRange = [-2 15]; % range of timimg around stimulus to define a trial
tHRF = tRange(1):1/fs:tRange(2); % time vector for the hemodynamic response (and trials)

numChannels=size(dODFilt,2);
numStimuli=sum(s); %s is a 3488 vector of 0 with 1 in the time instants at 
% which the stimulus is presented
numTimepointsHRF=length(tHRF);

sRange = fix(tRange*fs); % -10 to 78 --> we have 89 timepoints

% Check for presence of short-separation channels (<8 mm)

threshold_ss = 8;  % threshold for short-separation [mm]
shortCh_idx = find(distCh < threshold_ss);

fprintf('Number of short-separation channels (<%.1f mm): %d\n', threshold_ss, length(shortCh_idx));
%% Compute average hemodynamic response

stimulusTiming = find(s); %Returns the index of times when there is stimulus, 32
ytrial = zeros(numTimepointsHRF, numChannels, numStimuli); %(89,228,32) 
validTrial = 0;

for i = 1:numStimuli
    t1 = stimulusTiming(i) + sRange(1);
    t2 = stimulusTiming(i) + sRange(2);
    if t1 >= 1 && t2 <= length(t) % check if trials are in [1,3488]
        validTrial = validTrial + 1;
        ytrial(:,:,validTrial) = dODFilt(t1:t2, :);
        % in the validTrial position of the third dimension of ytrial, 
        % I insert the HRF 89x228 just extracted from dODFilt
    end
end

% point-by-point average over all valid trials
meanHRF = mean(ytrial(:,:,1:validTrial), 3); 
        % 89x228
% meanHRF = mean(ytrial, 3);  only if I'm sure I have all 32 valid

% baseline correction (average of 2 seconds)
baseline_range = 1:(-sRange(1)); % --10
for i = 1:numChannels
    baseline = mean(meanHRF(baseline_range, i));
    %calculate the average pre-stimulus value on channel i
    meanHRF(:, i) = meanHRF(:, i) - baseline;
    % subtract from all 89 timepoints of channel i alone the baseline
end


exampleCh = 10;
figure;
hold on;
% Plot individual HRFs (one per trial) with thin line
for i = 1:validTrial
    plot(tHRF, ytrial(:, exampleCh, i), 'Color', [0.7 0.7 0.7]) 
end
% Plot the average HRF with thick line
plot(tHRF, meanHRF(:,exampleCh), 'k', 'LineWidth', 2)  
xlabel('Time [s]')
ylabel('\DeltaOD [A.U.]')
title(['Block-averaged HRF – Channel ', num2str(exampleCh)])
legend('Single trials','Mean HRF')
xlim([-2 15])
%% 5 Sensitivity
% Load Jacobian
load('GRINP.jac','-mat')
addpath('iso2mesh-master')
addpath('MNI152_headModel')
load('vol2gm.mat')
load(fullfile('MNI152_headModel','HeadVolumeMesh.mat'))
load(fullfile('MNI152_headModel','GMSurfaceMesh.mat'))
load(fullfile('MNI152_headModel','ScalpSurfaceMesh.mat'))
load(fullfile('MNI152_headModel','TissueMask.mat'))

% Whole array sensitivity mapping on GM for λ1= 760nm

% Sum sensitivity across all channels
Jsum_all = sum(J{1}.vol, 1);

% Select good channels at λ1
goodCh_idx = find(SD.MeasListAct == 1 & SD.MeasList(:,4) == 1); % Good channels and first wavelength

% Sum sensitivity across good channels only
Jsum_good = sum(J{1}.vol(goodCh_idx,:), 1);

% Plot sensitivity (all channels) on GM 
HeadVolumeMesh.node(:,4) = Jsum_all;
figure;
plotmesh(HeadVolumeMesh.node, HeadVolumeMesh.elem(HeadVolumeMesh.elem(:,5) == 4, 1:4)); % 4=GM
title('Whole-array sensitivity on GM (λ1) - All channels');

colorbar;
colormap jet;
axis off;
caxis([-3 0])

% Plot sensitivity (good channels only) on GM 
HeadVolumeMesh.node(:,4) = Jsum_good;
figure;
plotmesh(HeadVolumeMesh.node, HeadVolumeMesh.elem(HeadVolumeMesh.elem(:,5) == 4, 1:4));
title('Whole-array sensitivity on GM (λ1) - Good channels only');
colorbar;
colormap jet;
axis off;
caxis([-3 0])  

% DIFFERENCE PLOT BETWEEN ALL CHANNELS AND GOOD CHANNELS (λ1) 

Jdiff = Jsum_all - Jsum_good;

% Assign to node values
HeadVolumeMesh.node(:,4) = Jdiff;

% Display difference on GM
figure;
plotmesh(HeadVolumeMesh.node, HeadVolumeMesh.elem(HeadVolumeMesh.elem(:,5) == 4, 1:4));
title('Sensitivity difference on GM (All channels - Good channels)');
caxis([min(Jdiff), max(Jdiff)]);  
colorbar;
colormap jet;
axis off;

%% 6 Reconstruction of HbO and HbR 

% Extract Jacobians for active channels, one per wavelength
for i = 1:length(SD.Lambda)
    tmp = J{i}.vol;
    JCropped{i} = tmp(SD.MeasListAct(SD.MeasList(:,4)==i)==1,:);
    % 112x218165 selected using a mask for good channels
end

% Compute regularized inverse (Tikhonov) of the Jacobians
lambda1 = 0.1;
invJ = cell(length(SD.Lambda),1);
for i = 1:length(SD.Lambda)
    Jtmp = JCropped{i};
    JJT = Jtmp * Jtmp';
    S = svd(JJT);         %Singular Value Decomposition--> eigenvalues
    invJ{i} = Jtmp' / (JJT + eye(length(JJT)) * (lambda1 * max(S)));
    % lambda x max(S) makes the level of regularization adaptive with respect to the amount of data.
end

% Data to reconstruct: average  delta OD time series (baseline corrected)
datarecon = -meanHRF; % OD (and so meanHRF) is computed as baseline - activation
% the inverse model requires delta_y = activation - baseline (=0)

% Preallocate result matrices
nNodeVol = size(HeadVolumeMesh.node,1);     % Number of volume mesh nodes
nNodeGM = size(GMSurfaceMesh.node,1);      % Number of GM surface mesh nodes
nFrames = size(datarecon,1);             % Time samples --> 89
nWavs = length(SD.Lambda);            % Wavelengths


% Allocate memory for HbO and HbR maps (volumetric and GM)
hbo.vol = zeros(nFrames,nNodeVol);
hbr.vol = zeros(nFrames,nNodeVol);
hbo.gm = zeros(nFrames,nNodeGM);
hbr.gm = zeros(nFrames,nNodeGM);

% Compute extinction coefficients epsilon
Eall = [];
for i = 1:nWavs
    Etmp = GetExtinctions(SD.Lambda(i)); 
    Etmp = Etmp(1:2); %HbO and HbR only
    Eall = [Eall; Etmp(1:2)./1e7]; %add a raw for each wavelength
end

% Reconstruction loop: for each condition and time point
    for frame = 1:nFrames %89
        muaImageAll = zeros(nWavs,nNodeVol);  % Absorption for each lambda, 218165

        for wav = 1:nWavs
            % delta_OD for current good chs, for current wavelength, at "frame" timepoint
            dataTmp = squeeze(datarecon(frame, SD.MeasList(:,4)==wav & SD.MeasListAct==1));
            % Apply inverse model to estimate absorption change
            tmp = invJ{wav} * dataTmp';
            muaImageAll(wav,:) = tmp;
        end

        % Convert absorption to HbO and HbR concentrations
        Eallinv = pinv(Eall); %2x2
        tmp = Eallinv * muaImageAll; 
        hbo_tmpVol = tmp(1,:);
        hbr_tmpVol = tmp(2,:);

        % Project onto grey matter surface
        hbo_tmpGM = vol2gm * hbo_tmpVol';
        hbr_tmpGM = vol2gm * hbr_tmpVol';

        % Store results
        hbo.vol(frame,:) = hbo_tmpVol;
        hbr.vol(frame,:) = hbr_tmpVol;
        hbo.gm(frame,:)  = hbo_tmpGM;
        hbr.gm(frame,:)  = hbr_tmpGM;
    end

% Plot maps for 3 selected time points (0, 7, 15 s)
tRecon = [0 7 15];                         
baseline = abs(tRange(1));                % Baseline seconds (for shift)
sRecon = fix(tRecon*fs) + fix(baseline*fs);  % Time indices
load greyJet                             

    for iT = 1:length(sRecon)

        % Plot HbO
        GMSurfaceMesh.node(:,4) = hbo.gm(sRecon(iT),:);
        figure;
        plotmesh(GMSurfaceMesh.node, GMSurfaceMesh.face);
        caxis([-0.05 0.05]); view([0 90]);
        title(['HbO  t = ' num2str(tRecon(iT)) ' s']);
        colormap(greyJet);
        hb = colorbar;
        hb.Label.String = {'\DeltaHbO [\muM]'};
        axis off;

        % Plot HbR
        GMSurfaceMesh.node(:,4) = hbr.gm(sRecon(iT),:);
        figure;
        plotmesh(GMSurfaceMesh.node, GMSurfaceMesh.face);
        view([0 90]); caxis([-0.05 0.05]);
        title(['HbR  t = ' num2str(tRecon(iT)) ' s']);
        colormap(greyJet);
        hb = colorbar;
        hb.Label.String = {'\DeltaHbR [\muM]'};
        axis off;
    end


%% 7 – Reconstruction of HbO and HbR using only short-distance channels (< 40 mm)

% Prepare short-distance channel indices for each wavelength
distChFull = repmat(distCh, 2, 1);           % [nChannels × 1] repeated for both wavelengths
idx_short = cell(nWavs,1);                   % To store indices of short-distance channels
JCropped_short = cell(nWavs,1);              % To store cropped Jacobians

for i = 1:nWavs
    % Find active channels of wavelength i with SD distance <= 40 mm
    idx_global = find(SD.MeasListAct == 1 & SD.MeasList(:,4) == i & distChFull <= 40);
    idx_all_i = find(SD.MeasList(:,4) == i);                 % All channels for this wavelength
    [~, idx_local] = ismember(idx_global, idx_all_i);        % Convert global indices to local
    JCropped_short{i} = J{i}.vol(idx_local,:);               % Crop Jacobian
    idx_short{i} = idx_global;                               % Store global indices for data access
end

% Compute regularized inverse of cropped Jacobians (Tikhonov regularization)
invJ_short = cell(nWavs,1);
for i = 1:nWavs
    Jtmp = JCropped_short{i};
    JJT = Jtmp * Jtmp';
    S = svd(JJT);
    invJ_short{i} = Jtmp' / (JJT + eye(length(JJT)) * (lambda1 * max(S)));
end

% Allocate result matrices for short-distance reconstruction
hbo.vol_short = zeros(nFrames, nNodeVol);
hbr.vol_short = zeros(nFrames, nNodeVol);
hbo.gm_short  = zeros(nFrames, nNodeGM);
hbr.gm_short  = zeros(nFrames, nNodeGM);

% Reconstruct for each time frame
for frame = 1:nFrames
    muaImageAll = zeros(nWavs, nNodeVol);  % Store variation of absorption coefficients per wavelength

    for wav = 1:nWavs
        % Extract delta_OD for this frame, wavelength, and short-distance channels
        dataTmp = squeeze(datarecon(frame, idx_short{wav}));
        tmp = invJ_short{wav} * dataTmp';
        muaImageAll(wav,:) = tmp;
    end

    % Convert variation of absorption coefficients to delta_[HbO] and delta_[HbR] using previously computed Eallinv
    tmp = Eallinv * muaImageAll; 
    hbo_tmpVol = tmp(1,:);
    hbr_tmpVol = tmp(2,:);

    % Project volumetric maps onto grey matter surface
    hbo_tmpGM = vol2gm * hbo_tmpVol';
    hbr_tmpGM = vol2gm * hbr_tmpVol';

    % Store results
    hbo.vol_short(frame,:) = hbo_tmpVol;
    hbr.vol_short(frame,:) = hbr_tmpVol;
    hbo.gm_short(frame,:)  = hbo_tmpGM;
    hbr.gm_short(frame,:)  = hbr_tmpGM;
end

% Plot reconstructed maps at selected time points
for iT = 1:length(sRecon)
    figure;
    sgtitle(['Short-distance only  t = ' num2str(tRecon(iT)) ' s'])

    subplot(1,2,1)
    GMSurfaceMesh.node(:,4) = hbo.gm_short(sRecon(iT),:);
    plotmesh(GMSurfaceMesh.node, GMSurfaceMesh.face)
    title('\DeltaHbO [\muM]')
    caxis([-0.05 0.05]); view([0 90]); colormap(greyJet); colorbar; axis off

    subplot(1,2,2)
    GMSurfaceMesh.node(:,4) = hbr.gm_short(sRecon(iT),:);
    plotmesh(GMSurfaceMesh.node, GMSurfaceMesh.face)
    title('\DeltaHbR [\muM]')
    caxis([-0.05 0.05]); view([0 90]); colormap(greyJet); colorbar; axis off
end


%% 8) Comparison between the reconstructions

for iT = 1:length(sRecon)
    figure;
    sgtitle(['t = ' num2str(tRecon(iT)) ' s'])

    subplot(2,2,1)
    GMSurfaceMesh.node(:,4) = hbo.gm(sRecon(iT),:);
    plotmesh(GMSurfaceMesh.node, GMSurfaceMesh.face)
    title('HbO - All channels')
    caxis([-0.05 0.05]); view([0 90]); colormap(greyJet); colorbar; axis off

    subplot(2,2,2)
    GMSurfaceMesh.node(:,4) = hbo.gm_short(sRecon(iT),:);
    plotmesh(GMSurfaceMesh.node, GMSurfaceMesh.face)
    title('HbO - Short channels')
    caxis([-0.05 0.05]); view([0 90]); colormap(greyJet); colorbar; axis off

    subplot(2,2,3)
    GMSurfaceMesh.node(:,4) = hbr.gm(sRecon(iT),:);
    plotmesh(GMSurfaceMesh.node, GMSurfaceMesh.face)
    title('HbR - All channels')
    caxis([-0.05 0.05]); view([0 90]); colormap(greyJet); colorbar; axis off

    subplot(2,2,4)
    GMSurfaceMesh.node(:,4) = hbr.gm_short(sRecon(iT),:);
    plotmesh(GMSurfaceMesh.node, GMSurfaceMesh.face)
    title('HbR - Short channels')
    caxis([-0.05 0.05]); view([0 90]); colormap(greyJet); colorbar; axis off
end