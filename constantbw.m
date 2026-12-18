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
[trainInds, testInds] = direcSplit(posd1(isFast1), runNum1(isFast1), 1, 2, 1, 0);

%%
bw = 3;
f = 1:5:100;

%%
sigma = sqrt(log(2)) / (pi * bw);
halfWidth = ceil(4 * sigma * fs);
t = (-halfWidth:halfWidth) / fs;
g = exp(-0.5 * (t / sigma).^2);
g = g / sum(g);

POW = zeros(numel(f), size(Y, 2));
psis = zeros(numel(f), numel(t));
for ii = 1:numel(f)
    h = g .* exp(2i * pi * f(ii) * t);
    psis(ii, :) = h;
    Yf = convolve2(Y, h.', 'same');
    Yf = Yf(isFast1,:);
    POW(ii,:) = mean(abs(Yf(trainInds,:)).^2);
end

%%
ind = 5 <= f & f <= 12;
theta = f(ind);
[~, ind] = max(POW(ind,:));
f0 = theta(ind);

%%
n = 0.5:0.5:10.5;

POW2 = [];
for ii = 1:numel(cells)
    POW2(:,ii) = interp1(f, POW(:,ii), n * f0(ii));
end

%%
lambdas = logspace(-5, 5, 11);
tic
[Ws, WGood, MSE, corrCoef] = regressSweep(X, Y, lambdas, psis, posd1, runNum1, isFast1, 1, cellInfo, cells);
toc

%%
figure
for ii = 1:2
    cellInds = cellInfo.type(cells) == ii;
    subplot(1, 2, ii)
    plot(n * mean(f0(cellInds)), nanmean(POW2(:,cellInds), 2))
    xlabel('Hz')
    ylabel('POW')
    if ii == 1
        title('Pyr')
    else
        title('Int')
    end
end

%%
n = 0.5:0.5:10.5;

corrCoef2 = [];
for ii = 1:numel(cells)
    corrCoef2(:,:,ii) = interp1(f, real(corrCoef(:, :, ii)), n * f0(ii));
end

%%
figure
for ii = 1:2
    cellInds = cellInfo.type(cells) == ii;
    subplot(1, 2, ii)
    plot(n * mean(f0(cellInds)), squeeze(nanmean(corrCoef2(:, 1, cellInds), 3)), 'r')
    hold on
    plot(n * mean(f0(cellInds)), squeeze(nanmean(corrCoef2(:, 2, cellInds), 3)), 'b')
    hold off
    xlabel('Hz')
    ylabel('\Re(r)')
    if ii == 1
        title('Pyr')
    else
        title('Int')
    end
end

%%
save([file '-bw.mat'], 'bw', 'f', 'psis', 'MSE', 'Ws', 'WGood', 'corrCoef', ...
    'POW', 'POW2', 'corrCoef2', 'n', 'lambdas', 'cellInfo', 'cells', 'thresh')
