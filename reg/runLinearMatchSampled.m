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
[~, pos, fastInds, trialNum] = interpPos(pos, posd, isFast, runNum, lfpSamp);

%%
[f, psis] = makeWavelets(fs, 10);

%%
xml.AnatGrps = xml.AnatGrps(1:8);
lambdas = logspace(-5, 5, 11);
for ii = 1:2
    tic
    [Ws, WGood, lambdaGood, MSE, corrCoef] = regressSweepMatchedSampled(X, Y, lambdas, psis, pos, trialNum, fastInds, ii, xml, cellInfo, cells);
    toc
    save([file '-' num2str(ii) '-MatchSampled.mat'], 'f', 'Ws', 'WGood', 'lambdaGood', 'MSE', 'corrCoef', 'cellInfo', 'cells', 'xml', '-v7.3');
end

%%
LR = load([file '-1-MatchSampled.mat']);
RL = load([file '-2-MatchSampled.mat']);

%%
figure
for ii = 1:8
    cellInds = cellInfo.shank(cells) == ii;
    ax = subplot(2, 4, ii);
    plot(ax, f, squeeze(nanmean(real(LR.corrCoef(:, ii, 1, LR.cellInfo.type(LR.cells) == 1 & ~cellInds)), 4)), 'r')
    hold on
    plot(ax, f, squeeze(nanmean(real(LR.corrCoef(:, ii, 2, LR.cellInfo.type(LR.cells) == 1 & ~cellInds)), 4)), 'b')
    hold off
    set(ax, 'XScale', 'log', 'XMinorTick', 'off', 'XTick', round(flip(f(1:10:end))))
    grid on; box off;
    ax.GridAlpha = 0.15; ax.FontSize = 12;
    xlim([f(end) f(1)])
    xlabel('Hz')
    title(['Shank #' num2str(ii)])
end
sgtitle('Cells off the Shank')

%%
figure
for ii = 1:8
    cellInds = cellInfo.shank(cells) == ii;
    ax = subplot(2, 4, ii);
    plot(ax, f, squeeze(nanmean(real(LR.corrCoef(:, ii, 1, LR.cellInfo.type(LR.cells) == 1 & cellInds)), 4)), 'r')
    hold on
    plot(ax, f, squeeze(nanmean(real(LR.corrCoef(:, ii, 2, LR.cellInfo.type(LR.cells) == 1 & cellInds)), 4)), 'b')
    hold off
    set(ax, 'XScale', 'log', 'XMinorTick', 'off', 'XTick', round(flip(f(1:10:end))))
    grid on; box off;
    ax.GridAlpha = 0.15; ax.FontSize = 12;
    xlim([f(end) f(1)])
    xlabel('Hz')
    title(['Shank #' num2str(ii)])
end
sgtitle('Cells on the Shank')

%%
C1 = zeros(numel(f), 8);
C2 = zeros(numel(f), 8);
C3 = zeros(numel(f), 8);
C4 = zeros(numel(f), 8);

for ii = 1:8
    cellInds = cellInfo.shank(cells) == ii;
    inds = LR.cellInfo.type(LR.cells) == 1 & ~cellInds;

    C1(:,ii) = squeeze(nanmean(real(LR.corrCoef(:, ii, 1, inds)), 4));
    C2(:,ii) = squeeze(nanmean(real(LR.corrCoef(:, ii, 2, inds)), 4));
    
    inds = LR.cellInfo.type(LR.cells) == 1 & cellInds;
    C3(:,ii) = squeeze(nanmean(real(LR.corrCoef(:, ii, 1, inds)), 4));
    C4(:,ii) = squeeze(nanmean(real(LR.corrCoef(:, ii, 2, inds)), 4));
end

figure
ax = axes;
plot(ax, f, nanmean(C1, 2), 'r:')
hold on
plot(ax, f, nanmean(C2, 2), 'b:')
plot(ax, f, nanmean(C3, 2), 'r--')
plot(ax, f, nanmean(C4, 2), 'b--')
hold off

set(ax, 'XScale', 'log', 'XMinorTick', 'off', 'XTick', round(flip(f(1:10:end))))
grid on; box off
xlim([f(end) f(1)])
xlabel('Hz')
legend('Off the Shank (IC)', 'Off the Shank (OOC)', 'On the Shank (IC)', 'On the Shank (OOC)')
