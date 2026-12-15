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
lambdas = logspace(-5, 5, 11);
for ii = 1:2
    tic
    [f, Ws, optimWs, MSE, corrCoef] = ...
        regressSweep(X, Y, lambdas, fs, posd1, runNum1, isFast1, ii, cellInfo, cells);
    toc
    save([file '-' num2str(ii) '.mat'], 'f', 'Ws', 'optimWs', 'MSE', 'corrCoef');
end

%%
figure
subplot(1, 2, 1)
plot(lambdas, squeeze(nanmean(nanmean(MSE(13,:,:,cellInfo.type(cells) == 1), 4), 2)))
set(gca, 'XScale', 'log')
xlabel('\lambda')
ylabel('MSE')
title('Pyr')
subplot(1, 2, 2)
plot(lambdas, squeeze(nanmean(nanmean(MSE(13,:,:,cellInfo.type(cells) == 2), 4), 2)))
set(gca, 'XScale', 'log')
xlabel('\lambda')
title('Int')
sgtitle('\theta')

%%
figure
for ii = 1:2
    load([file '-' num2str(ii) '.mat'])
    subplot(1, 2, ii)
    plot(f, squeeze(nanmean(real(corrCoef(:,1,cellInfo.type(cells) == 1)), 3)), 'r')
    hold on
    plot(f, squeeze(nanmean(real(corrCoef(:,2,cellInfo.type(cells) == 1)), 3)), 'b')
    hold off
    set(gca, 'XScale', 'log', 'XMinorTick', 'off', 'XTick', round(flip(f(1:2:end))))
    xlim([f(end) f(1)])
    xlabel('Hz')
    if ii == 1
        ylabel('Re(r)')
        title('L -> R')
    else
        title('R -> L')
    end
end
