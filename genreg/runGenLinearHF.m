%%
clear
close all

rng(47);

%%
file = 'ec014.468';
xml = LoadPar([file '.xml']);
dSamp = 4;

fs = xml.lfpSampleRate / dSamp; 

load('KenjiData.mat','Beh')
T = str2double(Beh{strcmp(file, Beh(:,4)), 7});
lfpSamp = floor(fs * T);

%%
lfps = hipFieldPotentials(file, dSamp);
X = lfps(:,1:96);

%%
bin = 1000 / fs;
[spikes, cellInfo] = hipSpikes(file, bin); 

cells = find((cellInfo.type == 1 | cellInfo.type == 2) & cellInfo.shank <= 8);
numCells = numel(cells);
Y = spikes(cells,:)';

%%
pos = importdata([file '.whl']);

thresh = 0.1;
[~, posd, isFast, runNum] = fixPos(pos, thresh);
[~, pos, fastInds, trialNum] = interpPos(pos, posd, isFast, runNum, lfpSamp);

%%
[f, psis] = makeWavelets(fs, 1);
[fOut, psisOut] = makeWavelets(fs, 10);

%%
lambdas = logspace(-5, 5, 11);
fnlin = @softrect;

tic
[P, D] = ...
    glmHF(X, Y, lambdas, fnlin, psis(5,:), psisOut, pos, trialNum, fastInds, 1, xml, cellInfo, cells);
toc

%%
save([file '.GLM-Theta.mat'], 'f', 'fOut', 'lambdas', 'fnlin', 'P', 'D', 'cellInfo', 'cells', 'xml')

%%
A = load([file '.GLM-HF.mat']);
B = load([file '.GLM-HF-ABS.mat']);
C = load([file '.GLM-HF-PHASE.mat']);

%%
figure
subplot(1, 3, 1)
plot(fOut, squeeze(nanmean(real(A.P.cohere(1, :, cellInfo.type(cells) == 1)), 3)), 'r:')
hold on
plot(fOut, squeeze(nanmean(real(A.P.cohere(2, :, cellInfo.type(cells) == 1)), 3)), 'b:')
plot(fOut, squeeze(nanmean(real(A.D.cohere(1, :, cellInfo.type(cells) == 1)), 3)), 'r--')
plot(fOut, squeeze(nanmean(real(A.D.cohere(2, :, cellInfo.type(cells) == 1)), 3)), 'b--')
hold off
set(gca, 'XScale', 'log', 'XMinorTick', 'off', 'XTick', round(flip(fOut(1:10:end))))
xlim([fOut(end) fOut(1)])
xlabel('Hz')
ylabel('\Re(r)')
title('[\Re(X); \Im(X)]')

subplot(1, 3, 2)
plot(fOut, squeeze(nanmean(real(B.P.cohere(1, :, cellInfo.type(cells) == 1)), 3)), 'r:')
hold on
plot(fOut, squeeze(nanmean(real(B.P.cohere(2, :, cellInfo.type(cells) == 1)), 3)), 'b:')
plot(fOut, squeeze(nanmean(real(B.D.cohere(1, :, cellInfo.type(cells) == 1)), 3)), 'r--')
plot(fOut, squeeze(nanmean(real(B.D.cohere(2, :, cellInfo.type(cells) == 1)), 3)), 'b--')
hold off
set(gca, 'XScale', 'log', 'XMinorTick', 'off', 'XTick', round(flip(fOut(1:10:end))))
xlim([fOut(end) fOut(1)])
xlabel('Hz')
ylabel('\Re(r)')
title('|X|')

subplot(1, 3, 3)
plot(fOut, squeeze(nanmean(real(C.P.cohere(1, :, cellInfo.type(cells) == 1)), 3)), 'r:')
hold on
plot(fOut, squeeze(nanmean(real(C.P.cohere(2, :, cellInfo.type(cells) == 1)), 3)), 'b:')
plot(fOut, squeeze(nanmean(real(C.D.cohere(1, :, cellInfo.type(cells) == 1)), 3)), 'r--')
plot(fOut, squeeze(nanmean(real(C.D.cohere(2, :, cellInfo.type(cells) == 1)), 3)), 'b--')
hold off
set(gca, 'XScale', 'log', 'XMinorTick', 'off', 'XTick', round(flip(fOut(1:10:end))))
xlim([fOut(end) fOut(1)])
xlabel('Hz')
ylabel('\Re(r)')
title('[cos(angle(X)); sin(angle(X))]')
