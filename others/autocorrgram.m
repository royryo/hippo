%%
% ISI not very clear 
% Autocorrelogram not enough samples for smooth curves if split by
% run epochs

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
[trainInds, testInds, cv] = makeCross(posd, runNum, 1);

%%
ml = floor(0.2 * fs);
A = zeros(numel(cells), 2 * ml + 1);
for ii = 1:numel(cells)
    y = Y(:,ii);
    [c, l] = xcorr(y, ml);
    c(l == 0) = 0;
    A(ii,:) = c ./ (sum(y) / fs); 
end

%%
figure
for ii = unique(cellInfo.type(cells)).'
    subplot(1, 2, ii)
    plot((l / fs) * 1000, nanmean(A(cellInfo.type(cells)==ii, :)))
    xlabel('ms')
    if ii == 1
        ylabel('Hz')
        title('Pyramidal Cells')
    else
        title('Interneurons')
    end
end
