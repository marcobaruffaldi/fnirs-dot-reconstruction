%%PUNTI 1-4 REVISIONATI
clc
clear all
close all
load('S117_Color.nirs','-mat');
addpath(genpath('homer2'))
nCh = size(SD.MeasList,1)/2;
% Plot array configuration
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
% Compute SD distance and plot it as histogram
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
%% 3
% Remove noisy channels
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
% There were 2 bad channels for each wave lengths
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
%  fNIRS data without bad channels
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


%% 4
% Convert to optical density changes
meanValue = mean(d);
dOD = -log(abs(d)./meanValue);

figure; 
plot(t,d(:,1:end/2))
title('First Wavelength')
xlim([t(1) t(end)])
xlabel('Time [s]')
ylabel('\DeltaOD [A.U.]')
figure; 
plot(t,d(:,end/2+1:end))
title('Second Wavelength')
xlim([t(1) t(end)])
xlabel('Time [s]')
ylabel('\DeltaOD [A.U.]')

%b Wavelet motion correction
iqr = 0.5;
dodWavelet = hmrMotionCorrectWavelet(dOD,SD,iqr);
% Band-pass filter
fs = 1/(t(2)-t(1));
lowerCutOff = 0.01;
higherCutOff = 0.5;
dODFilt = hmrBandpassFilt(dodWavelet,fs,lowerCutOff,higherCutOff);

%d Block average
tRange = [-2 15]; % range of timimg around stimulus to define a trial
tHRF = tRange(1):1/fs:tRange(2); % time vector for the hemodynamic response (and trials)

numChannels=size(dODFilt,2);
numStimuli=sum(s); %s è un vettore 3488 di 0 con 1 negli istanti temporali in cui viene presentato lo stimolo
numTimepointsHRF=length(tHRF);

sRange = fix(tRange*fs); % -10 a 78 --> abbiamo 89 timepoints

%% Compute average hemodynamic response

stimulusTiming = find(s); %restituisce l'indice dei momenti in cui c'è lo stimolo, 32
ytrial = zeros(numTimepointsHRF, numChannels, numStimuli); %(89,228,32) 
% dcAvg = ytrial; potrebbe essere inutile
validTrial = 0;

for i = 1:numStimuli
    t1 = stimulusTiming(i) + sRange(1);
    t2 = stimulusTiming(i) + sRange(2);
    if t1 >= 1 && t2 <= length(t) % controllo che il trial stia nei limiti [1,3488]
        validTrial = validTrial + 1;
        ytrial(:,:,validTrial) = dODFilt(t1:t2, :);
        % nella posizione validTrial della terza dimensione di ytrial, 
        % inserisco l'HRF 89x228 appena estratta da dODFilt
    end
end

% Calcola la media punto per punto su tutti i trial validi
meanHRF = mean(ytrial(:,:,1:validTrial), 3); 
        % 89x228
% meanHRF = mean(ytrial, 3); questa solo se sono sicuro di avere tutti i 32 validi

% Correzione del baseline (media dei primi 2 secondi)
baseline_range = 1:(-sRange(1)); % --10
for i = 1:numChannels
    baseline = mean(meanHRF(baseline_range, i));
    %calcolo la media del valore pre-stimolo sul canale i
    meanHRF(:, i) = meanHRF(:, i) - baseline;
    % sottraggo a tutti gli 89 timepoint del solo canale i la baseline
end

% plot HRF per curiosità mia
exampleCh = 1;
figure;
plot(tHRF, meanHRF(:,exampleCh))
xlabel('Time [s]')
ylabel('\DeltaOD [A.U.]')
title(['Block-averaged HRF', num2str(exampleCh)])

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

% --- Whole-array sensitivity mapping on GM for λ1 ---

% Load Jacobian matrix for λ1
J_lambda1 = J{1}.vol;

% Sum sensitivity across all channels
Jsum_all = sum(J_lambda1, 1);

% Select good channels at λ1
goodCh_idx = find(SD.MeasListAct == 1 & SD.MeasList(:,4) == 1);

% Sum sensitivity across good channels only
Jsum_good = sum(J_lambda1(goodCh_idx,:), 1);

% Compute shared color range for comparison
combined_range = [min([Jsum_all Jsum_good]), max([Jsum_all Jsum_good])];

% --- Plot sensitivity (all channels) on GM ---
HeadVolumeMesh.node(:,4) = Jsum_all;
figure;
plotmesh(HeadVolumeMesh.node, HeadVolumeMesh.elem(HeadVolumeMesh.elem(:,5) == 4, 1:4));
title('Whole-array sensitivity on GM (λ1) - All channels');
caxis(combined_range);
colorbar;
colormap (greyJet);
axis off;
caxis([-3 0])  % per vedere solo le aree con maggiore sensibilità

% --- Plot sensitivity (good channels only) on GM ---
HeadVolumeMesh.node(:,4) = Jsum_good;
figure;
plotmesh(HeadVolumeMesh.node, HeadVolumeMesh.elem(HeadVolumeMesh.elem(:,5) == 4, 1:4));
title('Whole-array sensitivity on GM (λ1) - Good channels only');
caxis(combined_range);
colorbar;
colormap greyJet;
axis off;
caxis([-3 0])  % per vedere solo le aree con maggiore sensibilità

% === DIFFERENCE PLOT BETWEEN ALL CHANNELS AND GOOD CHANNELS (λ1) ===

% Make sure Jsum_all and Jsum_good are already computed as:
% Jsum_all  = sum(J{1}.vol, 1);             % All channels
% Jsum_good = sum(J{1}.vol(goodCh_idx,:), 1);  % Good channels only

% Compute difference
Jdiff = Jsum_all - Jsum_good;

% Assign to node values
HeadVolumeMesh.node(:,4) = Jdiff;

% Display difference on GM
figure;
plotmesh(HeadVolumeMesh.node, HeadVolumeMesh.elem(HeadVolumeMesh.elem(:,5) == 4, 1:4));
title('Differenza di sensibilità su GM (Tutti i canali - Canali buoni)');
caxis([min(Jdiff), max(Jdiff)]);  % oppure fissa tipo caxis([-0.2 0.2]) per simmetria
colorbar;
colormap greyJet;
axis off;

%% 6
for i = 1:length(SD.Lambda) % For each wavelength (we have two Js)
    tmp = J{i}.vol;
    JCropped{i} = tmp(SD.MeasListAct(SD.MeasList(:,4)==i)==1,:);
end

% Compute inverse of Jacobian
lambda1 = 0.1;
invJ = cell(length(SD.Lambda),1);
for i = 1:length(SD.Lambda) %for each Jacobian
    Jtmp = JCropped{i};
    JJT = Jtmp*Jtmp';
    S=svd(JJT);
    invJ{i} = Jtmp'/(JJT + eye(length(JJT))*(lambda1*max(S)));
end

% Data to reconstruct are optical density changes compared to a baseline.
% In our case the baseline is 0, therefore we want to reconstruct 0-our
% data
datarecon = -meanHRF;

% Inizialize matrices and load useful stuff
nNodeVol = size(HeadVolumeMesh.node,1);  %The node count of the volume mesh
nNodeGM = size(GMSurfaceMesh.node,1); %The node count of the GM mesh
nFrames = size(datarecon,1); % Number of samples to reconstruct
load('vol2gm.mat')
wavelengths = SD.Lambda; % wavelengths of the system
nWavs = length(SD.Lambda); % n of wavelengths
nCond = size(s,2); % number of condition

% Initialize final results matrices
hbo.vol = zeros(nFrames,nNodeVol,nCond);
hbr.vol = zeros(nFrames,nNodeVol,nCond);
hbo.gm = zeros(nFrames,nNodeGM,nCond);
hbr.gm = zeros(nFrames,nNodeGM,nCond);

% Obtain specific absorption coefficients
Eall = [];
for i = 1:nWavs
    Etmp = GetExtinctions(wavelengths(i));
    Etmp = Etmp(1:2); %HbO and HbR only
    Eall = [Eall; Etmp./1e7]; %This will be nWavs x 2;
end

% For each condition, perform reconstruction
for cond = 1:nCond
    
    % For each frame
    for frame = 1:nFrames
        
        % Reconstruct absorption changes
        muaImageAll = zeros(nWavs,nNodeVol);
        for wav = 1:nWavs
            dataTmp = squeeze(datarecon(frame,SD.MeasList(:,4)==wav & SD.MeasListAct==1,cond));
            invJtmp = invJ{wav};
            tmp = invJtmp * dataTmp';
            muaImageAll(wav,:) = tmp; %This will be nWavs * nNode
        end
        
        % Convert to concentration changes
        Eallinv = pinv(Eall);
        tmp = Eallinv*muaImageAll;
        hbo_tmpVol = tmp(1,:);
        hbr_tmpVol = tmp(2,:);
        
        % Map to GM surface mesh
        hbo_tmpGM = (vol2gm*hbo_tmpVol');
        hbr_tmpGM = (vol2gm*hbr_tmpVol');
        
        % Book-keeping and saving
        hbo.vol(frame,:,cond) = hbo_tmpVol;
        hbr.vol(frame,:,cond) = hbr_tmpVol;
        hbo.gm(frame,:,cond) = hbo_tmpGM;
        hbr.gm(frame,:,cond) = hbr_tmpGM;
        
    end
end

% Plot reconstructed images at different time points for each condition
tRecon = [0 7 15]; % time point 0 7 and 15 seconds
baseline = abs(tRange(1)); % two seconds of baseline
sRecon = fix(tRecon*fs)+fix(baseline*fs); % Convert to samples
load greyJet % load colormap to make better images
for iCond = 1:nCond
    for iT = 1:length(sRecon)
        % Assign image to fourth column of node
        GMSurfaceMesh.node(:,4) = hbo.gm(sRecon(iT),:,iCond);
        figure;
        plotmesh(GMSurfaceMesh.node,GMSurfaceMesh.face)
        caxis([-0.05 0.05]) % Set the limit of the colorbar
        view([0 90]) % Set the view angle
        title(['HbO cond ' num2str(iCond) ' t = ' num2str(tRecon(iT)) ' s'])
        colormap(greyJet) % set the loaded colormap
        hb = colorbar;
        hb.Label.String = {'\DeltaHbO [\muM]'}; % assign label to colorbar
        axis off % remove axis
        
        GMSurfaceMesh.node(:,4) = hbr.gm(sRecon(iT),:,iCond);
        figure;
        plotmesh(GMSurfaceMesh.node,GMSurfaceMesh.face)
        view([0 90])
        caxis([-0.05 0.05])
        title(['HbR cond ' num2str(iCond) ' t = ' num2str(tRecon(iT)) ' s'])
        colormap(greyJet)
        hb = colorbar;
        hb.Label.String = {'\DeltaHbR [\muM]'};
        axis off
    end
end

%% 7 - Reconstruct HbO and HbR using only short-distance channels (< 40 mm)

idx_short = cell(length(SD.Lambda),1);
JCropped_short = cell(length(SD.Lambda),1);
distChFull = repmat(distCh, 2, 1);  % [228×1]

for i = 1:length(SD.Lambda)
    idx_global = find(SD.MeasListAct == 1 & SD.MeasList(:,4) == i & distChFull <= 40);
    idx_all_i = find(SD.MeasList(:,4) == i);
    [~, idx_local] = ismember(idx_global, idx_all_i);
    JCropped_short{i} = J{i}.vol(idx_local,:);
    idx_short{i} = idx_global;
end

% Compute inverse of Jacobian
lambda1 = 0.1;
invJ = cell(length(SD.Lambda),1);
for i = 1:length(SD.Lambda) %for each Jacobian
    Jtmp = JCropped_short{i};
    JJT = Jtmp*Jtmp';
    S=svd(JJT);
    invJ{i} = Jtmp'/(JJT + eye(length(JJT))*(lambda1*max(S)));
end

% Data to reconstruct are optical density changes compared to a baseline.
% In our case the baseline is 0, therefore we want to reconstruct 0-our
% data
datarecon = -meanHRF;

% Inizialize matrices and load useful stuff
nNodeVol = size(HeadVolumeMesh.node,1);  %The node count of the volume mesh
nNodeGM = size(GMSurfaceMesh.node,1); %The node count of the GM mesh
nFrames = size(datarecon,1); % Number of samples to reconstruct
load('vol2gm.mat')
wavelengths = SD.Lambda; % wavelengths of the system
nWavs = length(SD.Lambda); % n of wavelengths
nCond = size(s,2); % number of condition

% Initialize final results matrices
hbo.vol_short = zeros(nFrames,nNodeVol,nCond);
hbr.vol_short = zeros(nFrames,nNodeVol,nCond);
hbo.gm_short = zeros(nFrames,nNodeGM,nCond);
hbr.gm_short = zeros(nFrames,nNodeGM,nCond);

% Obtain specific absorption coefficients
Eall = [];
for i = 1:nWavs
    Etmp = GetExtinctions(wavelengths(i));
    Etmp = Etmp(1:2); %HbO and HbR only
    Eall = [Eall; Etmp./1e7]; %This will be nWavs x 2;
end

% For each condition, perform reconstruction
for cond = 1:nCond
    
    % For each frame
    for frame = 1:nFrames
        
        % Reconstruct absorption changes
        muaImageAll = zeros(nWavs,nNodeVol);
        for wav = 1:nWavs
            dataTmp = squeeze(datarecon(frame, idx_short{wav}, cond));
            invJtmp = invJ{wav};
            tmp = invJtmp * dataTmp';
            muaImageAll(wav,:) = tmp; %This will be nWavs * nNode
        end
        
        % Convert to concentration changes
        Eallinv = pinv(Eall);
        tmp = Eallinv*muaImageAll;
        hbo_tmpVol = tmp(1,:);
        hbr_tmpVol = tmp(2,:);
        
        % Map to GM surface mesh
        hbo_tmpGM = (vol2gm*hbo_tmpVol');
        hbr_tmpGM = (vol2gm*hbr_tmpVol');
        
        % Book-keeping and saving
        hbo.vol_short(frame,:,cond) = hbo_tmpVol;
        hbr.vol_short(frame,:,cond) = hbr_tmpVol;
        hbo.gm_short(frame,:,cond) = hbo_tmpGM;
        hbr.gm_short(frame,:,cond) = hbr_tmpGM;
        
    end
end

% Plot reconstructed images at different time points for each condition
tRecon = [0 7 15]; % time point 0 7 and 15 seconds
baseline = abs(tRange(1)); % two seconds of baseline
sRecon = fix(tRecon*fs)+fix(baseline*fs); % Convert to samples
load greyJet % load colormap to make better images
for iCond = 1:nCond
    for iT = 1:length(sRecon)
        % Assign image to fourth column of node
        GMSurfaceMesh.node(:,4) = hbo.gm_short(sRecon(iT),:,iCond);
        figure;
        plotmesh(GMSurfaceMesh.node,GMSurfaceMesh.face)
        caxis([-0.05 0.05]) % Set the limit of the colorbar
        view([0 90]) % Set the view angle
        title(['HbO cond ' num2str(iCond) ' t = ' num2str(tRecon(iT)) ' s'])
        colormap(greyJet) % set the loaded colormap
        hb = colorbar;
        hb.Label.String = {'\DeltaHbO [\muM]'}; % assign label to colorbar
        axis off % remove axis
        
        GMSurfaceMesh.node(:,4) = hbr.gm_short(sRecon(iT),:,iCond);
        figure;
        plotmesh(GMSurfaceMesh.node,GMSurfaceMesh.face)
        view([0 90])
        caxis([-0.05 0.05])
        title(['HbR cond ' num2str(iCond) ' t = ' num2str(tRecon(iT)) ' s'])
        colormap(greyJet)
        hb = colorbar;
        hb.Label.String = {'\DeltaHbR [\muM]'};
        axis off
    end
end



%% 8) 

for iT = 1:length(sRecon)
    figure;
    sgtitle(['t = ' num2str(tRecon(iT)) ' s'])

    subplot(2,2,1)
    GMSurfaceMesh.node(:,4) = hbo.gm(sRecon(iT),:,1);
    plotmesh(GMSurfaceMesh.node, GMSurfaceMesh.face)
    title('HbO - All channels')
    caxis([-0.05 0.05]); view([0 90]); colormap(greyJet); colorbar; axis off

    subplot(2,2,2)
    GMSurfaceMesh.node(:,4) = hbo.gm_short(sRecon(iT),:,1);
    plotmesh(GMSurfaceMesh.node, GMSurfaceMesh.face)
    title('HbO - Short channels')
    caxis([-0.05 0.05]); view([0 90]); colormap(greyJet); colorbar; axis off

    subplot(2,2,3)
    GMSurfaceMesh.node(:,4) = hbr.gm(sRecon(iT),:,1);
    plotmesh(GMSurfaceMesh.node, GMSurfaceMesh.face)
    title('HbR - All channels')
    caxis([-0.05 0.05]); view([0 90]); colormap(greyJet); colorbar; axis off

    subplot(2,2,4)
    GMSurfaceMesh.node(:,4) = hbr.gm_short(sRecon(iT),:,1);
    plotmesh(GMSurfaceMesh.node, GMSurfaceMesh.face)
    title('HbR - Short channels')
    caxis([-0.05 0.05]); view([0 90]); colormap(greyJet); colorbar; axis off
end
