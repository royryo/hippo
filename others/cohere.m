%% PHASE CONSISTENCY
clear
close all

rng(47);

%%
file = 'ec014.468';
xml = LoadPar([file '.xml']);
dSamp = 1;

fs = xml.lfpSampleRate / dSamp; 

load('KenjiData.mat','Beh')
T = str2double(Beh{strcmp(file, Beh(:,4)), 7});
lfpSamp = floor(fs * T);

%%
lfps = hipFieldPotentials(file, dSamp);
X = lfps(:,1:96);

%%
bin = 1000 / fs;
[spikes, cellInfo, isi] = hipSpikes(file, bin); 

cells = find((cellInfo.type == 1 | cellInfo.type == 2) & cellInfo.shank <= 8);
numCells = numel(cells);
Y = spikes(cells,:)';

%%
pos = importdata([file '.whl']);

thresh = 0.1;
[~, posd, isFast, runNum] = fixPos(pos, thresh);
[~, posd1, isFast1, runNum1] = interpPos(pos, posd, isFast, runNum, lfpSamp);

%%
[trainInds, testInds] = direcSplit(posd1(isFast1), runNum1(isFast1), 1, 2, 1, 0);

%%
[f, psis] = makeWavelets(fs);

%%
Y = Y(isFast1,:);

%%
PLV = zeros(size(psis, 1), size(testInds, 2), size(Y, 2));
PPC = zeros(size(psis, 1), size(testInds, 2), size(Y, 2));

temp = runNum1(isFast1);
trials = unique(temp);

trialPLV = zeros(size(psis, 1), numel(unique(runNum1(isFast1))), size(Y, 2));
trialPPC = zeros(size(psis, 1), numel(unique(runNum1(isFast1))), size(Y, 2));

win = 1000;
start = 1:500:(size(Y, 1) - win + 1);

winPLV = zeros(size(psis, 1), numel(start), size(Y, 2));
winPPC = zeros(size(psis, 1), numel(start), size(Y, 2));

elecs = zeros(numel(cells), 1);

for ii = 1:numel(cells)
    channels = xml.ElecGp{cellInfo.shank(cells(ii))} + 1;
    elecs(ii) = channels(cellInfo.channel(cells(ii)));
end

for ii = 1:size(psis, 1)
    psi = psis(ii,:).'; 
    Xf = convolve2(X, psi, 'same');
    Xf = Xf(isFast1,:);
    
    phi = angle(Xf);
    
    for jj = 1:size(testInds, 2)
        ind = testInds(:,jj);
        for kk = 1:numel(cells)
            [PLV(ii,jj,kk), PPC(ii,jj,kk)] = coupl(phi(ind,elecs(kk)), Y(ind,kk));
        end
    end

    for jj = 1:numel(trials)
        ind = temp == trials(jj);
        for kk = 1:numel(cells)
            [trialPLV(ii,jj,kk), trialPPC(ii,jj,kk)] = coupl(phi(ind,elecs(kk)), Y(ind,kk));
        end
    end

     for jj = 1:numel(start)
         ind = start(jj):(start(jj) + win - 1);
         for kk = 1:numel(cells)
            [winPLV(ii,jj,kk), winPPC(ii,jj,kk)] = coupl(phi(ind,elecs(kk)), Y(ind,kk));
         end
     end
end

%%
figure
for ii = unique(cellInfo.type(cells)).'
    subplot(1, 2, ii)
    plot(f, squeeze(nanmean(PLV(:,1,cellInfo.type(cells) == ii), 3)), 'r')
    hold on
    plot(f, squeeze(nanmean(PLV(:,2,cellInfo.type(cells) == ii), 3)), 'b')
    hold off
    set(gca, 'XScale', 'log', 'XMinorTick', 'off', 'XTick', round(flip(f(1:2:end))))
    xlim([f(end) f(1)])
    xlabel('Hz')
    if ii == 1
        ylabel('PLV')
        title('Pyramidal Cells')
    else
        title('Interneurons')
    end
end

figure
for ii = unique(cellInfo.type(cells)).'
    subplot(1, 2, ii)
    plot(f, squeeze(nanmean(PPC(:,1,cellInfo.type(cells) == ii), 3)), 'r')
    hold on
    plot(f, squeeze(nanmean(PPC(:,2,cellInfo.type(cells) == ii), 3)), 'b')
    hold off
    set(gca, 'XScale', 'log', 'XMinorTick', 'off', 'XTick', round(flip(f(1:2:end))))
    xlim([f(end) f(1)])
    xlabel('Hz')
    if ii == 1
        ylabel('PPC')
        title('Pyramidal Cells')
    else
        title('Interneurons')
    end
end

%%
figure
imagesc(f, unique(temp), squeeze(nanmean(trialPLV(:,:,cellInfo.type(cells) == 1), 3)).')
set(gca, 'XScale', 'log', 'XTick', flip(round(f(1:2:end))), 'XMinorTick', 'off')
xlabel('Hz')
ylabel('Trial Number')

figure
imagesc(f, unique(temp), squeeze(nanmean(trialPPC(:,:,cellInfo.type(cells) == 1), 3)).')
set(gca, 'XScale', 'log', 'XTick', flip(round(f(1:2:end))), 'XMinorTick', 'off')
xlabel('Hz')
ylabel('Trial Number')

%%
figure
imagesc(f, numel(start), squeeze(nanmean(winPLV(:,:,cellInfo.type(cells) == 1), 3)).')
set(gca, 'XScale', 'log', 'XTick', flip(round(f(1:2:end))), 'XMinorTick', 'off')
xlabel('Hz')
ylabel('Windows')

figure
imagesc(f, numel(start), squeeze(nanmean(winPPC(:,:,cellInfo.type(cells) == 1), 3)).')
set(gca, 'XScale', 'log', 'XTick', flip(round(f(1:2:end))), 'XMinorTick', 'off')
xlabel('Hz')
ylabel('Windows')

%%
% windowed

%%
% save([file '-cohere-3.mat'], 'f', 'PLV', 'PPC', 'trialPLV', 'trialPPC', 'winPLV', 'winPPC')
