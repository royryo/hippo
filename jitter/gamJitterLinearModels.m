%%
clear
close all

%%
file = 'ec014.468';
xml = LoadPar([file '.xml']);

%%
dSamp = 1;
fs = xml.lfpSampleRate / dSamp; 

%%
fb = cwtfilterbank('SamplingFrequency', fs, ...
    'VoicesPerOctave', 2, ...
    'FrequencyLimits', [2 fs*0.5], ...
    'Wavelet', 'amor');
psis = wavelets(fb);
f = centerFrequencies(fb);

%%
load('KenjiData.mat','Beh')
T = str2double(Beh{strcmp(file, Beh(:,4)), 7});
lfpSamp = floor(fs * T);

%%
lfps = hipFieldPotentials(file, dSamp);

%%
bin = (dSamp * 1000) / fs;
[spikes, cellInfo] = hipSpikes(file, bin); 
cells = find((cellInfo.type == 1 | cellInfo.type == 2) & cellInfo.shank <= 8);
nCells = numel(cells);
Y = spikes(cells,:)';
Y(end+1,:) = 0;

%%
pos = importdata([file '.whl']);
thresh = 0.1;
[~, posd, isFast, runNum] = fixPos(pos, thresh);
[~, posd1, isFast1, runNum1] = interpPos(pos, posd, isFast, runNum, lfpSamp);

%%
[numCross, trainInds, testInds] = splitByRunningDirection(posd1(isFast1), runNum1(isFast1));

%%
nCols = 64;
gam = filtConvolve2(lfps(:,1:nCols), psis, f, 40);
[~, gamScore] = pca(gam, 'NumComponents', 1);

%%
scale = std(real(gamScore));

nSweeps = 10;
sweeps = linspace(0, 1, nSweeps);

jitteredY = zeros(lfpSamp, nCells);

lambdas = 10.^(-5:0);
nLambdas = numel(lambdas);

Ws = zeros(nSweeps, nLambdas, nCols, nCells);

corrCoef = zeros(nSweeps, nLambdas, nCells, numCross);
PLV = zeros(nSweeps, nLambdas, nCells, numCross);
PPC = zeros(nSweeps, nLambdas, nCells, numCross);

gam = gam(isFast1,:);

gamTrain = gam(trainInds,:);
gamTest1 = gam(testInds(:,1),:);
gamTest2 = gam(testInds(:,2),:);

for ii = 1:nSweeps

    for jj = 1:nCells
 
        jitteredY(:,jj) = gamma_peak_jitter(Y(:,jj), gamScore, fs, 40, sweeps(ii), ...
                'LFPScale', scale, 'Seed', 47, 'MaxDisplacementSeconds', 0.2);
      
    end

    temp = jitteredY;
    sp = temp(isFast1,:);
    spTest1 = sp(testInds(:,1),:);
    spTest2 = sp(testInds(:,2),:);

    gamSp = filtConvolve2(sp, psis, f, 40);
    gamSp = gamSp(isFast1,:);
    gamSpTrain = gamSp(trainInds,:);
    gamSpTest1 = gamSp(testInds(:,1),:);
    gamSpTest2 = gamSp(testInds(:,2),:);

    for jj = 1:nLambdas

        W = linearEstimator(gamTrain, gamSpTrain, lambdas(jj));
        
        Ws(ii,jj,:,:) = W;

        YPred1 = gamTest1 * W;
        YPred2 = gamTest2 * W;

        corrCoef(ii,jj,:,1) = diag(corr(YPred1, gamSpTest1));
        corrCoef(ii,jj,:,2) = diag(corr(YPred2, gamSpTest2));

        [PLV(ii,jj,:,1), PPC(ii,jj,:,1)] = spCoupl(angle(YPred1), spTest1);
        [PLV(ii,jj,:,2), PPC(ii,jj,:,2)] = spCoupl(angle(YPred2), spTest2);

    end

end

%%
figure
for ii = 1:2
    subplot(3,2,ii)
    plot(sweeps, squeeze(nanmean(real(corrCoef(:, 3, cellInfo.type(cells) == ii, 1)), 3)), 'r', 'LineWidth', 1.5)
    hold on
    plot(sweeps, squeeze(nanmean(real(corrCoef(:, 3, cellInfo.type(cells) == ii, 2)), 3)), 'b', 'LineWidth', 1.5)
    hold off
    % xlabel('Sweeps')
    if ii == 1
        ylabel('Correlation Coef. (\Re(r))')
        title(['Pyramidal Cells (n = ' num2str(sum(cellInfo.type(cells)==1)) ')'])
    end
    if ii == 2
        legend('In-Context', 'Out-of-Context')
        title(['Interneurons (n = ' num2str(sum(cellInfo.type(cells)==2)) ')'])
    end
end

for ii = 1:2
    subplot(3,2,ii+2)
    plot(sweeps, squeeze(nanmean(PLV(:, 3, cellInfo.type(cells) == ii, 1), 3)), 'r', 'LineWidth', 1.5)
    hold on
    plot(sweeps, squeeze(nanmean(PLV(:, 3, cellInfo.type(cells) == ii, 2), 3)), 'b', 'LineWidth', 1.5)
    hold off
    % xlabel('Sweeps')
    if ii == 1
        ylabel('Phase-Locking Value')
        % title(['Pyramidal Cells (n = ' num2str(sum(cellInfo.type(cells)==1)) ')'])
    end
    if ii == 2
        % legend('In-Context', 'Out-of-Context')
        % title(['Interneurons (n = ' num2str(sum(cellInfo.type(cells)==2)) ')'])
    end
end

for ii = 1:2
    subplot(3,2,ii+4)
    plot(sweeps, squeeze(nanmean(PPC(:, 3, cellInfo.type(cells) == ii, 1), 3)), 'r', 'LineWidth', 1.5)
    hold on
    plot(sweeps, squeeze(nanmean(PPC(:, 3, cellInfo.type(cells) == ii, 2), 3)), 'b', 'LineWidth', 1.5)
    hold off
    xlabel('Sweeps')
    if ii == 1
        ylabel('Pairwise Phase Consistency')
        % title(['Pyramidal Cells (n = ' num2str(sum(cellInfo.type(cells)==1)) ')'])
    end
    if ii == 2
        % legend('In-Context', 'Out-of-Context')
        % title(['Interneurons (n = ' num2str(sum(cellInfo.type(cells)==2)) ')'])
    end
end

%%
% save('gamma-spike-coupling-jittering.mat','Ws','corrCoef','PLV','PPC','lambdas','sweeps', 'cellInfo', 'cells', 'thresh')

%%
function W = linearEstimator(gamTrain, gamSpTrain, lambda)

XtX = gamTrain' * gamTrain;
XtY = gamTrain' * gamSpTrain;
W = (XtX + lambda * diag(max(1, diag(XtX)))) \ XtY;

end

%%
function [PLV, PPC] = spCoupl(phi, spikeCounts)

nSpikes = sum(spikeCounts);
resultant = sum(spikeCounts .* exp(1i * phi));

PLV = zeros(numel(nSpikes), 1);
PPC = zeros(numel(nSpikes), 1);

idx = nSpikes > 0;
PLV(idx) = abs(resultant(idx)) ./ nSpikes(idx);

idx = nSpikes > 1;
PPC(idx) = (abs(resultant(idx)).^2 - nSpikes(idx)) ./ (nSpikes(idx) .* (nSpikes(idx) - 1));

end