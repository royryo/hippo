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
Y(end+1,:) = 0;

%%
pos = importdata([file '.whl']);

thresh = 0.1;
[~, posd, isFast, runNum] = fixPos(pos, thresh);
[~, posd1, isFast1, runNum1] = interpPos(pos, posd, isFast, runNum, lfpSamp);

%%
[f, psis] = makeWavelets(fs);

%%
sweeps = linspace(0, 1, 21); % linspace(0, 1, 10);

%%
lambdas = logspace(-5, 5, 11);
for ii = 1:2
    tic
    [Ws, WGood, lambdaGood, MSE, corrCoef, PLV, PPC, sigma] = regressGamJitter(X, Y, lambdas, fs, sweeps, f, psis, posd1, runNum1, isFast1, ii, cellInfo, cells);
    toc
    save([file '-' num2str(ii) '-Gam.mat'], 'sweeps', 'f', 'Ws', 'WGood', 'lambdaGood', 'MSE', 'corrCoef', 'PLV', 'PPC', 'sigma', 'cellInfo', 'cells', 'xml');
end

%%
LR = load([file '-1-Gam.mat']);
RL = load([file '-2-Gam.mat']);

%%
figure
for ii = 1:2
    subplot(1, 2, ii)
    plot(sweeps, squeeze(nanmean(real(LR.corrCoef(:,1,LR.cellInfo.type(LR.cells) == ii)), 3)), 'r')
    hold on
    plot(sweeps, squeeze(nanmean(real(LR.corrCoef(:,2,LR.cellInfo.type(LR.cells) == ii)), 3)), 'b')
    hold off
    xlabel('Sweeps')
    if ii == 1
        title('Pyramidal Cells')
        ylabel('Re(r)')
    else
        title('Interneurons')
    end
end

figure
for ii = 1:2
    subplot(1, 2, ii)
    plot(sweeps, squeeze(nanmean(LR.PLV(:,1,LR.cellInfo.type(LR.cells) == ii), 3)), 'r')
    hold on
    plot(sweeps, squeeze(nanmean(LR.PLV(:,2,LR.cellInfo.type(LR.cells) == ii), 3)), 'b')
    hold off
    xlabel('Sweeps')
    if ii == 1
        title('Pyramidal Cells')
        ylabel('PLV')
    else
        title('Interneurons')
    end
end

figure
for ii = 1:2
    subplot(1, 2, ii)
    plot(sweeps, squeeze(nanmean(LR.PPC(:,1,cellInfo.type(LR.cells) == ii), 3)), 'r')
    hold on
    plot(sweeps, squeeze(nanmean(LR.PPC(:,2,cellInfo.type(LR.cells) == ii), 3)), 'b')
    hold off
    xlabel('Sweeps')
    if ii == 1
        title('Pyramidal Cells')
        ylabel('PPC')
    else
        title('Interneurons')
    end
end

%%
figure
for ii = 1:2
    subplot(1, 2, ii)
    plot(sweeps, squeeze(nanmean(real(RL.corrCoef(:,1,RL.cellInfo.type(RL.cells) == ii)), 3)), 'r')
    hold on
    plot(sweeps, squeeze(nanmean(real(RL.corrCoef(:,2,RL.cellInfo.type(RL.cells) == ii)), 3)), 'b')
    hold off
    xlabel('Sweeps')
    if ii == 1
        title('Pyramidal Cells')
        ylabel('Re(r)')
    else
        title('Interneurons')
    end
end

figure
for ii = 1:2
    subplot(1, 2, ii)
    plot(sweeps, squeeze(nanmean(RL.PLV(:,1,RL.cellInfo.type(RL.cells) == ii), 3)), 'r')
    hold on
    plot(sweeps, squeeze(nanmean(RL.PLV(:,2,RL.cellInfo.type(RL.cells) == ii), 3)), 'b')
    hold off
    xlabel('Sweeps')
    if ii == 1
        title('Pyramidal Cells')
        ylabel('PLV')
    else
        title('Interneurons')
    end
end

figure
for ii = 1:2
    subplot(1, 2, ii)
    plot(sweeps, squeeze(nanmean(RL.PPC(:,1,RL.cellInfo.type(RL.cells) == ii), 3)), 'r')
    hold on
    plot(sweeps, squeeze(nanmean(RL.PPC(:,2,RL.cellInfo.type(RL.cells) == ii), 3)), 'b')
    hold off
    xlabel('Sweeps')
    if ii == 1
        title('Pyramidal Cells')
        ylabel('PPC')
    else
        title('Interneurons')
    end
end
