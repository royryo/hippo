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
fnlin = @softrect;

tic
[hf.Ws, hf.WGood, hf.nll, hf.info, hf.cohere] = ...
    glmHf(X, Y, lambdas, fnlin, psis(5,:), psis, posd1, runNum1, isFast1, 1, cellInfo, cells, 0);

[enve.Ws, enve.WGood, enve.nll, enve.info, enve.cohere] = ...
    glmHf(X, Y, lambdas, fnlin, psis(5,:), psis, posd1, runNum1, isFast1, 1, cellInfo, cells, 1);
toc

%%
