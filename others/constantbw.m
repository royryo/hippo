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
[trainInds, testInds] = makeCross(pos(fastInds), trialNum(fastInds), 1);

%%
bw = 3;
f = 2:2:100;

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
    Yf = Yf(fastInds,:);
    POW(ii,:) = mean(abs(Yf(trainInds,:)).^2);
end

%%
% ind = 5 <= f & f <= 12;
% theta = f(ind);
% [~, ind] = max(POW(ind,:));
% f0 = theta(ind);
% 
%%
% n = 0.5:0.5:10.5;
% 
% POW2 = [];
% for ii = 1:numel(cells)
%     POW2(:,ii) = interp1(f, POW(:,ii), n * f0(ii));
% end

%%
lambdas = logspace(-5, 5, 11);
tic
[Ws, WGood, lambdaGood, MSE, corrCoef] = regressSweep(X, Y, lambdas, psis, pos, trialNum, fastInds, 1, cellInfo, cells);
toc

%%
% figure
% for ii = 1:2
%     cellInds = cellInfo.type(cells) == ii;
%     subplot(1, 2, ii)
%     plot(n * mean(f0(cellInds)), nanmean(POW2(:,cellInds), 2))
%     xlabel('Hz')
%     ylabel('POW')
%     if ii == 1
%         title('Pyr')
%     else
%         title('Int')
%     end
% end

%%
% n = 0.5:0.5:10.5;
% 
% corrCoef2 = [];
% for ii = 1:numel(cells)
%     corrCoef2(:,:,ii) = interp1(f, real(corrCoef(:, :, ii)), n * f0(ii));
% end

%%
% figure
% for ii = 1:2
%     cellInds = cellInfo.type(cells) == ii;
%     subplot(1, 2, ii)
%     plot(n * mean(f0(cellInds)), squeeze(nanmean(corrCoef2(:, 1, cellInds), 3)), 'r')
%     hold on
%     plot(n * mean(f0(cellInds)), squeeze(nanmean(corrCoef2(:, 2, cellInds), 3)), 'b')
%     hold off
%     xlabel('Hz')
%     ylabel('\Re(r)')
%     if ii == 1
%         title('Pyr')
%     else
%         title('Int')
%     end
% end

%%
% save([file '-bw-2.mat'], 'bw', 'f', 'psis', 'MSE', 'Ws', 'WGood', 'corrCoef', ...
%     'POW', 'POW2', 'corrCoef2', 'n', 'lambdas', 'cellInfo', 'cells', 'thresh')

%%
figure
for ii = 1:2
    cellInds = cellInfo.type(cells) == ii;
    subplot(1, 2, ii)
    plot(f, squeeze(nanmean(real(corrCoef(:, 1, cellInds)), 3)), 'r')
    hold on
    plot(f, squeeze(nanmean(real(corrCoef(:, 2, cellInds)), 3)), 'b')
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
% save([file '-bw-3.mat'], 'bw', 'f', 'psis', 'MSE', 'Ws', 'WGood', 'corrCoef', ...
%     'POW', 'lambdas', 'cellInfo', 'cells', 'thresh')

%%
% Power spectrum of the 1st PC
% with different spacings, 1 Hz spacing up to 50 Hz, bw: 0.5 ~ 4 Hz
% Power spectrum of the cells. not aligned vs aligned (peak power)
% most sensitive harmonic and its neighbours

%%
[U, S, V] = SVD(X);
PC1 = X * V(:, 1);

%%
bws = exp(linspace(log(0.5), log(4), 5));
f = 1:50;

%%
POW1 = zeros(numel(bws), numel(f));
POW2 = zeros(numel(bws), numel(f), numel(cells));

for ii = 1:numel(bws)
    for jj = 1:numel(f)
        sigma = sqrt(log(2)) / (pi * bws(ii));
        halfWidth = ceil(4 * sigma * fs);
        t = (-halfWidth:halfWidth) / fs;
        g = exp(-0.5 * (t / sigma).^2);
        g = g / sum(g);

        h = g .* exp(2i * pi * f(jj) * t);

        temp = conv(PC1, h.', 'same');
        temp = temp(fastInds);

        POW1(ii, jj) = mean(abs(temp(trainInds)).^2);

        temp = convolve2(Y, h.', 'same');
        temp = temp(fastInds, :);

        POW2(ii, jj, :) = mean(abs(temp(trainInds, :)).^2);
    end
end

%%
ind = 5 <= f & f <= 12;
theta = f(ind);
[~, ind] = max(squeeze(POW2(:, ind, 67)), [], 2);
f0 = theta(ind);

n = 0.1:0.05:10;

% POW3 = zeros(numel(bws), numel(n));
POW4 = zeros(numel(bws), numel(n));
for ii = 1:numel(bws)
    temp = POW2(:, :, 67) ./ max(POW2(:, ind, 67), [], 2);
    POW4(ii,:) = interp1(f, squeeze(temp(ii, :)), n * f0(ii), 'linear', NaN);
    % POW3(ii,:) = interp1(f, squeeze(POW2(ii, :, 67)), n * f0(ii), 'linear', NaN);
end

%%
figure
ax = subplot(1, 3, 1);
temp = POW1 ./ max(POW1, [], 2);
plot(ax, f, temp.')
xlabel('Hz')
ylabel('Power')
xlim([5 50])
title('PC1 LFPs')
legendCell = cellstr(num2str(bws.', '%.2f'));
legendCell{1} = strcat('bw=', legendCell{1},' Hz');
legend(legendCell, 'Fontsize', 8, 'IconColumnWidth', 10)
colororder(["#0072B2", "#D55E00", "#009E73", "#CC79A7"]);
grid on; box off;
ax.GridAlpha = 0.15; ax.FontSize = 12;

ind = 5 <= f & f <= 12;

ax = subplot(1, 3, 2);
temp = POW2(:, :, 67) ./ max(POW2(:, ind, 67), [], 2);
plot(ax, f, temp.')
xlabel('Hz')
ylabel('Power')
xlim([5 50])
title('Unaligned (Cell #67)')
colororder(["#0072B2", "#D55E00", "#009E73", "#CC79A7"]);
grid on; box off;
ax.GridAlpha = 0.15; ax.FontSize = 12;

ax = subplot(1, 3, 3);
plot(ax, n, POW4.')
xlabel('n')
ylabel('Power')
xlim([0.5 5])
title('Aligned to Theta (Cell #67)')
colororder(["#0072B2", "#D55E00", "#009E73", "#CC79A7"]);
grid on; box off;
ax.GridAlpha = 0.15; ax.FontSize = 12;

%%
% save([file '-bw-4.mat'], 'bws', 'f', 'POW1', 'POW2', 'POW3', 'f0', 'n', 'cellInfo', 'cells')

