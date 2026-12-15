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

posd = posd1(isFast1);
runNum = runNum1(isFast1);
isFast = isFast1;

%%
[f, psis] = makeWavelets(fs);

%%
indices = makeCross(posd, runNum);

%%
temp = runNum(indices{1}.trainInds);
cv = cvpartition(numel(temp), 'KFold', 5, 'GroupingVariables', temp);

lambdas = logspace(-5, 5, 11);
tic
[Ws, MSE] = regressSweepTrain(X, Y, lambdas, f, psis, isFast, indices{1}.trainInds, cv);
toc

%%
Ws2 = [];
for ii = 1:2
    cellInds = cellInfo.type(cells) == ii;
    [~, I] = min(nanmean(MSE(:,:,:,cellInds), [2 4]), [], 3);
    for jj = 1:size(Ws, 1)
        Ws2(jj,:,cellInds) = nanmean(Ws(jj,:,I(jj),:,cellInds), 2);
    end
end

%% 
tic
corrCoef = regressSweepTest(X, Y, W, f, psis, isFast, indices{1}.trainInds, indices{1}.testInds);
toc

%%
figure
plot(f, squeeze(nanmean(real(corrCoef(:,1,cellInfo.type(cells) == 1)), 3)), 'r')
hold on
plot(f, squeeze(nanmean(real(corrCoef(:,2,cellInfo.type(cells) == 1)), 3)), 'b')
hold off
set(gca, 'XScale', 'log', 'XMinorTick', 'off', 'XTick', round(flip(f)))
