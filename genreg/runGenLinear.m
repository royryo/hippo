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
[f, psis] = makeWavelets(fs, 1);
[fOut, psisOut] = makeWavelets(fs, 10);

%%
lambdas = logspace(-9, -2, 15); % logspace(-5, 5, 11);
fnlin = @softrect;

for ii = 1:2
    tic
     [P, D] = regressSweepPoisson(X, Y, lambdas, fnlin, ...
         psis, psisOut, pos, trialNum, fastInds, ii, xml, cellInfo, cells);
    toc
    save([file '-' num2str(ii) '.GLM.mat'], 'f', 'fOut', 'P', 'D', 'cellInfo', 'cells', 'xml')
end
