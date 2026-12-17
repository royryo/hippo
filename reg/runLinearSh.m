%%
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
[spikes, cellInfo] = hipSpikes(file, bin); 

cells = find((cellInfo.type == 1 | cellInfo.type == 2) & cellInfo.shank <= 8);
numCells = numel(cells);
Y = spikes(cells,:)';

%%
pos = importdata([file '.whl']);

thresh = 0.1;
[~, posd, isFast, runNum] = fixPos(pos, thresh);
[~, posd1, isFast1, runNum1] = interpPos(pos, posd, isFast, runNum, lfpSamp);

%%
[f, psis] = makeWavelets(fs);

%%
lambdas = logspace(-5, 5, 11);
for ii = 1:2
    tic
    [P, D] = regressSweepSh(X, Y, lambdas, psis, posd1, runNum1, isFast1, ii, xml, cellInfo, cells);
    toc
    save([file '-' num2str(ii) '-Sh.mat'], 'f', 'P', 'D', 'cellInfo', 'cells', 'xml');
end

%%
LR = load([file '-1-Sh.mat']);
RL = load([file '-2-Sh.mat']);

%%
figure
subplot(1, 2, 1)
plot(f, squeeze(nanmean(real(LR.P.corrCoef(:,1,cellInfo.type(cells) == 1)), 3)), 'r:', 'LineWidth', 2)
hold on
plot(f, squeeze(nanmean(real(LR.P.corrCoef(:,2,cellInfo.type(cells) == 1)), 3)), 'b:', 'LineWidth', 2)
plot(f, squeeze(nanmean(real(LR.D.corrCoef(:,1,cellInfo.type(cells) == 1)), 3)), 'r--', 'LineWidth', 2)
plot(f, squeeze(nanmean(real(LR.D.corrCoef(:,2,cellInfo.type(cells) == 1)), 3)), 'b--', 'LineWidth', 2)
hold off
set(gca, 'XScale', 'log', 'XMinorTick', 'off', 'XTick', round(flip(f(1:2:end))))
xlim([f(end) f(1)])
xlabel('Hz')
ylabel('Re(r)')
title('L -> R')

subplot(1, 2, 2)
plot(f, squeeze(nanmean(real(RL.P.corrCoef(:,1,cellInfo.type(cells) == 1)), 3)), 'r:', 'LineWidth', 2)
hold on
plot(f, squeeze(nanmean(real(RL.P.corrCoef(:,2,cellInfo.type(cells) == 1)), 3)), 'b:', 'LineWidth', 2)
plot(f, squeeze(nanmean(real(RL.D.corrCoef(:,1,cellInfo.type(cells) == 1)), 3)), 'r--', 'LineWidth', 2)
plot(f, squeeze(nanmean(real(RL.D.corrCoef(:,2,cellInfo.type(cells) == 1)), 3)), 'b--', 'LineWidth', 2)
hold off
set(gca, 'XScale', 'log', 'XMinorTick', 'off', 'XTick', round(flip(f(1:2:end))))
xlim([f(end) f(1)])
xlabel('Hz')
title('R -> L')
