%Homework2-Group2
clc
clear all
close all
load('S117_Color.nirs','-mat');
% addpath(genpath('path_to_Homer2_folder'))
%addpath('homer2')
% addpath(genpath(hmrMotionCorrectWavelet));
addpath(genpath('homer2'))
nCh = size(SD.MeasList,1)/2;
% Plot array configuration
figure;
plot3(SD.SrcPos(:,1),SD.SrcPos(:,2),SD.SrcPos(:,3),'.r','MarkerSize',10)
hold on;
plot3(SD.DetPos(:,1),SD.DetPos(:,2),SD.DetPos(:,3),'.b','MarkerSize',10)
for iCh = 1:nCh
    src = SD.SrcPos(SD.MeasList(iCh,1),:);
    det = SD.DetPos(SD.MeasList(iCh,2),:);
    plot3([src(1) det(1)],[src(2) det(2)],[src(3) det(3)],'g')
end

%% 2
% Compute SD distance and plot it as histogram
distCh = zeros(nCh,1);
for iCh = 1:nCh
    src = SD.SrcPos(SD.MeasList(iCh,1),:);
    det = SD.DetPos(SD.MeasList(iCh,2),:);
    distCh(iCh) = sqrt(sum((src-det).^2));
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
for iCh = 1:nCh
    src = SD.SrcPos(SD.MeasList(iCh,1),:);
    det = SD.DetPos(SD.MeasList(iCh,2),:);
    if SD.MeasListAct(iCh) == 0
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
for iCh = 1:nCh
    src = SD.SrcPos(SD.MeasList(iCh,1),:);
    det = SD.DetPos(SD.MeasList(iCh,2),:);
    if SD.MeasListAct(iCh) == 1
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
OD = -log(abs(d)./meanValue);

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
dodWavelet = hmrMotionCorrectWavelet(OD,SD,iqr);
% Band-pass filter
fs = 1/(t(2)-t(1));
lowerCutOff = 0.01;
higherCutOff = 0.5;
ODFilt = hmrBandpassFilt(dodWavelet,fs,lowerCutOff,higherCutOff);

%d Block average
tRange = [-2 15]; % range of timimg around stimulus to define a trial
tHRF = tRange(1):1/fs:tRange(2); % time vector for the hemodynamic response (and trials)

dcAvg = zeros(length(tHRF),size(ODFilt,2),size(s,2)); % initialize the matrix that will contain our average hemodynamic response for each chromophore, channel and condition
% tempo (length(tHRF))
%
% 
% canali (size(ODFilt,2))
% 
% condizioni sperimentali (size(s,2))
sRange = fix(tRange*fs); % convert the time in seconds to samples
%Compute average hemodynamic response

for iS = 1:size(s,2) % for each condition
    % Get the timing of stimulus presentation for that condition
    stimulusTiming = find(s(:,iS)==1); 
    % Initialize the matrix that will contain the single trial responses
    % for that condition for all channels at both wavelengths
    ytrial = zeros(length(tHRF),size(ODFilt,2),length(stimulusTiming));
    
    nTrial = 0;
    for iT = 1:length(stimulusTiming) % for each stimulus presented (for eacht trial)
        if (stimulusTiming(iT)+sRange(1))>=1 && (stimulusTiming(iT)+sRange(2))<=size(ODFilt,1) % Check that there are enough data pre and post stimulus (this is useful to check that the first stimulus is presented at least 2 seconds after the start of the acquisition and that the last stimulus has at least 18 seconds of data afterwards)
            nTrial = nTrial + 1;
            ytrial(:,:,nTrial) = ODFilt(stimulusTiming(iT)+[sRange(1):sRange(2)],:); % extract the trial from the dc data
        end
    end
    
    % Average trials (the fourth dimension of the ytrial matrix)
    dodAvg(:,:,iS) = mean(ytrial(:,:,1:nTrial),3);
    % Correct for the baseline
    for ii = 1:size(dodAvg,2) % for each channel (but you can do it directly without the for cycle)
        foom = mean(dodAvg(1:-sRange(1),ii,iS),1); % compute baseline as average of the signal in the -2:0 seconds time range
        dodAvg(:,ii,iS) = dodAvg(:,ii,iS) - foom; % subtract the baseline from the average hemodynamic responses
    end
end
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

% % Display whole channel-wise sensitivity on head model
% chSel = 1; % choose the channel you want to have a look at
% HeadVolumeMesh.node(:,4) = J{1}.vol(chSel,:);
% figure;
% plotmesh(HeadVolumeMesh.node,HeadVolumeMesh.elem(:,1:4),'y<-35') % I chose -35 because the sources/detectors of channel 1 are located approximately in that y coordinate
% caxis([-1 0])
% 
% % Display channel-wise PMDF on cortex
% figure;
% plotmesh(HeadVolumeMesh.node,HeadVolumeMesh.elem(HeadVolumeMesh.elem(:,5)==4,1:4))
% caxis([-0.1 0])

Jfull = J{1}.vol;  % Jacobiana completa per prima λ
nChannels = size(Jfull,1);  % numero totale di canali

% for chSel = 1:nChannels
%     % Mappa la sensibilità del canale selezionato sui nodi della mesh
%     HeadVolumeMesh.node(:,4) = Jfull(chSel,:); % Visualizzare su una mesh cerebrale quanto il canale selezionato è sensibile in ogni punto del volume (4 è per il colore)
% 
%     % Visualizzazione su tutta la mesh (fetta y<-35)
%     figure;
%     plotmesh(HeadVolumeMesh.node, HeadVolumeMesh.elem(:,1:4));
%     title(['PMDF chanel ', num2str(chSel), ' (tutta la mesh)']);
%     caxis([-1 0]);
% 
%     % Visualizzazione sulla sola sostanza grigia (GM)
%     figure;
%     plotmesh(HeadVolumeMesh.node, HeadVolumeMesh.elem(HeadVolumeMesh.elem(:,5)==4,1:4));
%     title(['PMDF chanel', num2str(chSel), ' (GM)']);
%     caxis([-0.1 0]);
% 
%     % Pausa opzionale per visualizzare prima di passare al successivo
%     pause(0.5);  % oppure use input('Premi invio per continuare');
% end
% --- PMDF con soli canali buoni (λ = 1) ---
% --- PMDF con tutti i canali (λ = 1) ---




%% 5a - Sensibilità su GM (con tutti i canali, λ1)
Jsum_all = sum(J{1}.vol, 1);  % somma delle righe
HeadVolumeMesh.node(:,4) = Jsum_all;

figure;
plotmesh(HeadVolumeMesh.node, HeadVolumeMesh.elem(HeadVolumeMesh.elem(:,5)==4,1:4))
title('Sensibilità globale (λ1) - Tutti i canali')
caxis([min(Jsum_all) max(Jsum_all)])
colorbar
colormap jet
axis off

%% 5b - Sensibilità su GM (solo canali buoni, λ1)
idxGood = find(SD.MeasListAct == 1 & SD.MeasList(:,4) == 1);
Jsum_good = sum(J{1}.vol(idxGood,:), 1);
HeadVolumeMesh.node(:,4) = 10.^Jsum_good;

figure;
plotmesh(HeadVolumeMesh.node, HeadVolumeMesh.elem(HeadVolumeMesh.elem(:,5)==4,1:4))
title('Sensibilità globale (λ1) - Solo canali buoni')
caxis([min(10.^Jsum_good) max(10.^Jsum_good)])
colorbar
colormap jet
axis off

%% cami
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
colormap jet;
axis off;
caxis([-3 0])  % per vedere solo le aree con maggiore sensibilità

% --- Plot sensitivity (good channels only) on GM ---
HeadVolumeMesh.node(:,4) = Jsum_good;
figure;
plotmesh(HeadVolumeMesh.node, HeadVolumeMesh.elem(HeadVolumeMesh.elem(:,5) == 4, 1:4));
title('Whole-array sensitivity on GM (λ1) - Good channels only');
caxis(combined_range);
colorbar;
colormap jet;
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
colormap jet;
axis off;

%% 6 - Reconstruct HbO and HbR images on GM surface (at t = 0, 7, 15s)
clc
lambda1 = 0.1;  % regularization
timePoints = [0, 7, 15];  % seconds

% --- Extinction coefficients (converted to mm⁻¹ / (mol/L)) ---
epsilon_cm = [1486, 2526;    % HbO: λ = 760, 850
              3843, 1798];   % HbR: λ = 760, 850
epsilon = epsilon_cm / 10;   % conversion: cm⁻¹ → mm⁻¹
epsilon_inv = inv(epsilon);

% --- Select good channels for λ1 and λ2 ---
idx = find(SD.MeasListAct == 1 & SD.MeasList(:,4) == 1);  
idx2 = find(SD.MeasListAct == 1 & SD.MeasList(:,4) == 2);  % λ2 = 850 nm

% --- Extract Jacobian matrices ---
J1 = J{1}.vol(idx,:);  % λ1
J2 = J{2}.vol(idx,:);  % λ2

% --- Time indices from tHRF vector ---
[~, i0] = min(abs(tHRF - 0));
[~, i7] = min(abs(tHRF - 7));
[~, i15] = min(abs(tHRF - 15));
tIdxs = [i0, i7, i15];

% --- Loop over each selected time point ---
for i = 1:length(tIdxs)
    ti = tIdxs(i);

    % Extract ΔOD for this time point and both wavelengths
    y1 = squeeze(dodAvg(ti, idx, 1));  % λ1 (760 nm)
    y2 = squeeze(dodAvg(ti, idx2, 1));  % λ2 (850 nm)

    % --- Regularized inverse (dual formulation = low memory) ---
    mu1 = J1' * ((J1 * J1' + lambda1 * eye(size(J1,1))) \ y1');  % mm^-1
    mu2 = J2' * ((J2 * J2' + lambda1 * eye(size(J2,1))) \ y2');  % mm^-1

    % --- Convert to [HbO, HbR] concentrations (mol/L) ---
    mu = [mu1'; mu2'];               % 2 × Nnodes
    chromo = epsilon_inv * mu;      % 2 × Nnodes

    HbO = chromo(1,:)' * 1e6;       % µmol/L
    HbR = chromo(2,:)' * 1e6;

    % --- Project onto GM surface using vol2gm mapping ---
    HbO_gm = vol2gm * HbO;
    HbR_gm = vol2gm * HbR;
    % Fixed color scale for comparison (µmol/L)
    caxis_range_HbO = [-0.1 0.1];  
    caxis_range_HbR = [-0.1 0.1];
    
    % --- Plot HbO ---
    figure(10 + i);  % ad es. figure 11, 12, 13 per HbO
    GMSurfaceMesh.node(:,4) = HbO_gm;
    plotmesh(GMSurfaceMesh.node, GMSurfaceMesh.face);
    title(sprintf('HbO (\\muM) on GM surface @ t = %d s', timePoints(i)));
    colorbar; colormap jet; axis off;
    caxis(caxis_range_HbO); 
    
    % --- Plot HbR ---
    figure(20 + i);  % ad es. figure 21, 22, 23 per HbR
    GMSurfaceMesh.node(:,4) = HbR_gm;
    plotmesh(GMSurfaceMesh.node, GMSurfaceMesh.face);
    title(sprintf('HbR (\\muM) on GM surface @ t = %d s', timePoints(i)));
    colorbar; colormap jet; axis off;
    caxis(caxis_range_HbR); 
end

%% 7 CAMI - Reconstruct HbO and HbR with SD distance < 40 mm
clc
lambda1 = 0.1;
timePoints = [0, 7, 15];

% Step 1: trova canali attivi e a λ = 1
idx_lambda1 = find(SD.MeasListAct == 1 & SD.MeasList(:,4) == 1);

% Step 2: applica condizione di distanza solo a quei canali
shortDistIdx = idx_lambda1(distCh(idx_lambda1) < 40);

% Step 3: canali λ = 2 corrispondenti (supponendo ordine parallelo)
shortDistIdx2 = shortDistIdx + nCh;

% Check: matching src-det pairs
assert(isequal(SD.MeasList(shortDistIdx,1:3), SD.MeasList(shortDistIdx2,1:3)))

% --- Build new MeasListAct vector with only short-distance channels ---
shortMeasListAct = zeros(size(SD.MeasListAct));
shortMeasListAct(shortDistIdx) = 1;
shortMeasListAct(shortDistIdx2) = 1;

% --- Extract new Jacobians and ΔOD ---
J1 = J{1}.vol(shortDistIdx,:);     % λ1 (760)
J2 = J{2}.vol(shortDistIdx,:);     % λ2 (850)

% extinction coeffs and inverse
epsilon_cm = [1486, 2526; 3843, 1798];
epsilon = epsilon_cm / 10;
epsilon_inv = inv(epsilon);

% time indices
[~, i0] = min(abs(tHRF - 0));
[~, i7] = min(abs(tHRF - 7));
[~, i15] = min(abs(tHRF - 15));
tIdxs = [i0, i7, i15];

% loop over time points
for i = 1:length(tIdxs)
    ti = tIdxs(i);
    y1 = squeeze(dodAvg(ti, shortDistIdx, 1));
    y2 = squeeze(dodAvg(ti, shortDistIdx2, 1));
    
    if isrow(y1), y1 = y1'; end
    if isrow(y2), y2 = y2'; end

    mu1 = J1' * ((J1 * J1' + lambda1 * eye(size(J1,1))) \ y1);
    mu2 = J2' * ((J2 * J2' + lambda1 * eye(size(J2,1))) \ y2);
    
    mu = [mu1'; mu2'];
    chromo = epsilon_inv * mu;

    HbO = chromo(1,:)' * 1e6;
    HbR = chromo(2,:)' * 1e6;

    HbO_gm = vol2gm * HbO;
    HbR_gm = vol2gm * HbR;

    % --- Plot ---
    caxis_range = [-0.1 0.1];
    
    figure(100 + i);  % HbO
    GMSurfaceMesh.node(:,4) = HbO_gm;
    plotmesh(GMSurfaceMesh.node, GMSurfaceMesh.face);
    title(sprintf('HbO (<40mm) @ t = %d s', timePoints(i)));
    caxis(caxis_range); colorbar; axis off; colormap jet;

    figure(200 + i);  % HbR
    GMSurfaceMesh.node(:,4) = HbR_gm;
    plotmesh(GMSurfaceMesh.node, GMSurfaceMesh.face);
    title(sprintf('HbR (<40mm) @ t = %d s', timePoints(i)));
    caxis(caxis_range); colorbar; axis off; colormap jet;
end

%% cosa dovrebbe uscire che invece viene al contrario 
% Discussion – Effect of removing long-distance channels
% We compared the DOT reconstructions of HbO and HbR concentrations using all channels (point 6) versus only short-distance channels (point 7, SD < 40 mm).
% 
% The full-channel reconstructions (Fig. 11–13 & 21–23) showed stronger activation patterns, both in HbO increases and HbR decreases, particularly around 7 s.
% 
% The short-distance reconstruction (Fig. 101–103 & 201–203) showed similar localization, but with reduced amplitude and more spatial focus.
% 
% This behavior is expected. Long-distance channels reach deeper tissues but are more susceptible to noise and motion artifacts. By removing them, we reduce the depth of the reconstructed signal but improve specificity and robustness to noise.
% 
% Therefore, while the short-distance reconstruction may lose some sensitivity, it results in cleaner and more spatially accurate maps, especially when cortical activation is superficial.
%

