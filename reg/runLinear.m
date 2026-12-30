%%
clear
close all

rng(47);

%%
file = 'ec014.468';
xml = LoadPar([file '.xml']);
dSamp = 1;

fs = xml.lfpSampleRate / dSamp; 

load('KenjiData.mat', 'Beh')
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
lambdas = logspace(-5, 5, 11);
for ii = 1:2
    tic
    [Ws, WGood, lambdaGood, MSE, corrCoef, sigma] = regressSweep(X, Y, lambdas, fs, f, psis, pos, trialNum, fastInds, ii, cellInfo, cells);
    toc
    save([file '-' num2str(ii) '.FINAL.mat'], ...
        'f', 'Ws', 'WGood', 'lambdaGood', 'MSE', 'corrCoef', 'sigma', 'cellInfo', 'cells', 'xml');
end

%%
% A = load([file '-1.mat']);
% B = load([file '-2.mat']);
A = load([file '-1.FINAL.mat']);
B = load([file '-2.FINAL.mat']);

%%
plot(f, A.lambdaGood)
% hold on
% plot(f, B.lambdaGood)
% hold off
yline(lambdas([1 end]), 'r:')
set(gca, 'XScale', 'log', 'XMinorTick', 'off', 'XTick', round(flip(f(1:10:end))), ...
    'YScale', 'log', 'YMinorTick', 'off')
xlabel('Hz')
ylabel('\lambda')
legend('Pyr', 'Int')
xlim([f(end) f(1)])
ylim padded

%%
figure
subplot(1, 2, 1)
plot(f, squeeze(nanmean(real(A.corrCoef(:, 1, A.cellInfo.type(A.cells) == 1)), 3)), 'r')
hold on
plot(f, squeeze(nanmean(real(A.corrCoef(:, 2, A.cellInfo.type(A.cells) == 1)), 3)), 'b')
hold off
set(gca, 'XScale', 'log', 'XMinorTick', 'off', 'XTick', round(flip(f(1:10:end))))
xlim([f(end) f(1)])
xlabel('Hz')
ylabel('\Re(r)')
title('L -> R')

subplot(1, 2, 2)
plot(f, squeeze(nanmean(real(B.corrCoef(:, 1, B.cellInfo.type(B.cells) == 1)), 3)), 'r')
hold on
plot(f, squeeze(nanmean(real(B.corrCoef(:, 2, B.cellInfo.type(B.cells) == 1)), 3)), 'b')
hold off
set(gca, 'XScale', 'log', 'XMinorTick', 'off', 'XTick', round(flip(f(1:10:end))))
xlim([f(end) f(1)])
xlabel('Hz')
title('R -> L')

%%
LL = squeeze(real(A.corrCoef(:, 1, cellInfo.type(cells) == 1)));
LR = squeeze(real(A.corrCoef(:, 2, cellInfo.type(cells) == 1)));
RR = squeeze(real(B.corrCoef(:, 1, cellInfo.type(cells) == 1)));
RL = squeeze(real(B.corrCoef(:, 2, cellInfo.type(cells) == 1)));

%%
r = zeros(2, 2, numel(cells));
for ii = 1:2
    [trainInds, testInds] = makeCross(pos(fastInds), trialNum(fastInds), 2);
    r(ii,1,:) = mean(Y(trainInds,:));
    r(ii,2,:) = mean(Y(testInds,:));
end

%%
% Nx4 matrix (N cells), L->R (IC), L->R (OOC), R->L (IC), R->L (OOC)
% Sort the correlation in one direciton, plot the same 4 lines
% Scatter plot L->R (IC), R->L (IC); L->R (IC), L->R (OOC); R->L (IC), 
% R->L (OOC)
% L->R FR, L->R (IC); R->L FR, R->L (IC); R->L FR, L->R (OOC)

A = [LL(61, :); LR(61, :); RR(61, :); RL(61, :)];
[~, idx] = sort(A(1, :), 'descend');
B = A(:, idx);

figure
ax = subplot(1, 3, 1);
plot(ax, B.')
colororder(["#0072B2", "#D55E00", "#009E73", "#CC79A7"]);
grid on; box off;
ax.GridAlpha = 0.15; ax.FontSize = 12;
xlabel('Cell #')
ylabel('Correlation at Theta')
legend('L->R (IC)', 'L->R (OOC)', 'R->R (IC)', 'R->L (OOC)')
title('Sorted by L->R')

ax = subplot(1, 3, 2);
s(1) = scatter(ax, LL(61, :), RR(61, :));
hold on
s(2) = scatter(ax, LL(61, :), LR(61, :));
s(3) = scatter(ax, RR(61, :), RL(61, :));
hold off
set(s, 'MarkerFaceAlpha', 0.65, 'SizeData', 45);
colororder(["#0072B2", "#D55E00", "#009E73", "#CC79A7"]);
grid on; box off;
ax.GridAlpha = 0.15; ax.FontSize = 12;
% legend('L->R (IC) VS R->L (IC)', 'L->R (IC) VS L->R (OOC)', 'R->L (IC) VS R->L (OOC)')
legend('L->L VS R->R', 'L->L VS L->R', 'R->R VS R->L')
xlabel('Correlation at Theta')
ylabel('Correlation at Theta')

ax = subplot(1, 3, 3);
s(1) = scatter(ax, squeeze(r(1, 1, cellInfo.type(cells) == 1)), LL(61, :));
hold on
s(2) = scatter(ax, squeeze(r(2, 1, cellInfo.type(cells) == 1)), RR(61, :));
s(3) = scatter(ax, squeeze(r(2, 2, cellInfo.type(cells) == 1)), LR(61, :));
hold off
set(ax, 'XScale', 'log')
set(s, 'MarkerFaceAlpha', 0.65, 'SizeData', 45);
colororder(["#0072B2", "#D55E00", "#009E73", "#CC79A7"]);
grid on; box off;
ax.GridAlpha = 0.15; ax.FontSize = 12;
% legend('L->R (IC)', 'R->L (IC)', 'L->R (OOC)')
legend('L->L', 'R->R', 'L->R')
xlabel('Hz')
ylabel('Correlation at Theta')

%%
labels = {'L', 'R'};
figure
imagesc([nanmean(LL(61, :), 2), nanmean(LR(61, :), 2); ...
    nanmean(RL(61, :), 2), nanmean(RR(61, :), 2)])
set(gca, 'XTick', 1:2, 'YTick', 1:2, ...
    'XTickLabels', labels, 'YTickLabels', labels)
axis square
colorbar

%%
TAB = abs(LR - RR); % A->B - B->B
TBA = abs(RL - LL); % B->A - A->A

figure
bar({'L->R', 'R->L'}, [nanmean(TAB(61, :), 2), nanmean(TBA(61, :), 2)])
title('Normalized Difference in Re(r)')

%%
figure
plot(f, nanmean(TAB, 2))
hold on
plot(f, nanmean(TBA, 2))
hold off
set(gca, 'XScale', 'log', ...
    'XMinorTick', 'off', ...
    'XTick', round(flip(f(1:10:end))))
xlim([f(end) f(1)])
xlabel('Hz')
ylabel('Normalized Difference in Re(r)')
legend('L->R', 'R->L')

%%
fInds = [61, 11];
cellInds = [67, 3]; % [11, 21];

figure
tiledlayout(2, 2, 'TileSpacing', 'compact', 'Padding', 'tight')
for ii = 1:numel(cellInds)
    for jj = 1:numel(fInds)
        nexttile     

        im = reshape(squeeze(A.WGood(fInds(jj), 1:64, cellInds(ii)) ./ A.sigma(fInds(ii), 1:64)), [], 8);
        imagesc(complexIm(flipud(im)))
        set(gca, 'XTick', [], 'YTick', [])
        hold on
        scatter(cellInfo.shank(cells(cellInds(ii))), ...
            8 - cellInfo.channel(cells(cellInds(ii))) + 1, 'filled', 'r')
        hold off

        if ii == 1
            title([num2str(round(f(fInds(jj)))),' Hz'])
        end

        if ii == 1 && jj == 1
            ylabel({'\bf Pyramidal Cell','Channels'})
            set(gca, 'XTick', [], 'YTick', [])
        end

        if ii == 2 && jj == 1
            xlabel('Shanks')
            ylabel({'\bf Interneuron','Channels'})
            set(gca, 'XTick', [1 8], 'YTick', [1 8])
        end
        
        if ii == 2 && jj == 2
            xlabel('Shanks')
            set(gca, 'XTick', [1 8], 'YTick', [])
        end
    end
end

%%
figure
tiledlayout(2, 1, 'TileSpacing', 'compact', 'Padding', 'tight')
for ii = 1:numel(cellInds)
    nexttile

    im = squeeze(A.WGood(:, 1:64, cellInds(ii)) ./ A.sigma(fInds(ii), 1:64));
    imagesc(1:64, f, complexIm(im))
    ylim([f(end) f(5)])
    set(gca, 'XTick', [1 64])

    yTicks = round(f(1:10:end)); 
    set(gca, 'YDir', 'normal', 'YScale', 'log', 'YMinorTick', 'off', ...
        'YTick', flip(yTicks))

    which = xml.AnatGrps(cellInfo.shank(cells(cellInds(ii)))).Channels + 1;
    yl = ylim(gca);
    hold on
    plot([which(1) - 0.25 which(1) - 0.25], yl, 'w:', 'LineWidth', 2)
    plot([which(end) + 0.25 which(end) + 0.25], yl, 'w:', 'LineWidth', 2)
    hold off

    if ii == 1
        set(gca,'XTick',[])
        ylabel('Frequency (Hz)')
        % title('Pyramidal Cell')
    else
        xlabel('Channels')
        ylabel('Frequency (Hz)')
        % title('Interneuron')
    end
end 

%%
wTilde = zeros(numel(f), numel(cells), 16, 16); 
for ii = 1:numel(f)
    for jj = 1:numel(cells)
        m = reshape(squeeze(A.WGood(ii, 1:64, jj) ./ A.sigma(ii, 1:64)), [], 8);
        % m = reshape(squeeze(A.WGood(ii, 1:64, jj)), [], 8);
        wTilde(ii,jj,:,:) = centerMatrix(m, ...
            cellInfo.shank(jj), cellInfo.channel(jj));
    end
end

%%
fInds = [11, 21, 31, 41, 51, 61, 70];

figure
for ii = 1:2
    subplot(1, 2, ii)
    cellInds = cellInfo.type(cells) == ii;
    numCells = sum(cellInds);
    plot(-140:20:160, squeeze(nanmean(abs(wTilde(fInds, cellInds, 8, :)), 2)).')
    if ii == 1
        legendCell = cellstr(num2str(f(fInds), '%-0.0f'));
        legendCell{1} = strcat(legendCell{1},' Hz');
        legend(legendCell, 'Fontsize', 8, 'IconColumnWidth', 10)
        title(['Pyramidal Cells (n = ' num2str(numCells) ')'])
    else
        xlabel('Relative Position \mum')
        title(['Interneurons (n = ' num2str(numCells) ')'])
    end
end

%%
% Bprs.nBasis = 8; 
% Bprs.peakRange = [0, 0.2]; 
% Bprs.dt = 1 / 312.5; 
% % Bprs.logScaling = 'linear'; % 'log';
% % Bprs.logOffset = 0.02;
% Bprs.timeRange = [0 0.4];
% 
% [BB, tt] = makeRaisedCosBasis(Bprs); 
% 
% P = size(X, 2);
% K = size(BB, 2);

%%
% fInds = [1 3 5 7 9];
% 
% figure
% tiledlayout(3, numel(fInds))
% for ii = 1:numel(fInds)
%     W = reshape(squeeze(WGood(fInds(ii), :, 67)), P, K);
%     W = W ./ reshape(sigmaA(ii,:), P, K);
%     W = W ./ sigma(ii,:).';
%     BB1 = BB .* exp(1i * 2 * pi * f(fInds(ii)) * tt); 
%     H = BB1 * W.';
% 
%     nexttile(ii)
%     imagesc(tt, 1:P, real(H.'))
%     xlabel('Time (s)')
%     ylabel('Channels')
%     set(gca, 'YTick', [1 96])
%     title(['\Re(W), ' num2str(floor(f(fInds(ii)))) ' Hz'])
%     colorbar
% 
%     nexttile(numel(fInds) + ii)
%     imagesc(tt, 1:P, imag(H.'))
%     xlabel('Time (s)')
%     ylabel('Channels')
%     set(gca, 'YTick', [1 96])
%     title(['\Im(W), ' num2str(floor(f(fInds(ii)))) ' Hz'])
%     colorbar
% 
%     nexttile(2 * numel(fInds) + ii)
%     imagesc(tt, 1:P, abs(H.'))
%     xlabel('Time (s)')
%     ylabel('Channels')
%     set(gca, 'YTick', [1 96])
%     title(['|W|, ' num2str(floor(f(fInds(ii)))) ' Hz'])
%     colorbar
% end

%%
% figure
% tiledlayout(3, numel(fInds))
% for ii = 1:numel(fInds)
%     W = reshape(squeeze(WGood(fInds(ii), :, 67)), P, K);
%     W = W ./ reshape(sigmaA(ii,:), P, K);
%     W = W ./ sigma(ii,:).';
%     BB1 = BB .* exp(1i * 2 * pi * f(fInds(ii)) * tt); 
%     H = BB1 * W.';
% 
%     nexttile(ii)
%     plot(tt, nanmean(real(H), 2))
%     xlabel('Time (s)')
%     ylabel('\Re(W)')
%     title([num2str(floor(f(fInds(ii)))) ' Hz'])
% 
%     nexttile(numel(fInds) + ii)
%     plot(tt, nanmean(imag(H), 2))
%     xlabel('Time (s)')
%     ylabel('\Im(W)')
% 
%     nexttile(2 * numel(fInds) + ii)
%     plot(tt, nanmean(abs(H), 2))
%     xlabel('Time (s)')
%     ylabel('|W|')
% end

%%
% function B = centerMatrix(A,i,j)
% 
% [m, n] = size(A);
% x = ceil(m / 2); 
% y = ceil(n / 2); 
% 
% A = padarray(A, [x y], NaN, 'both');  
% 
% i = i + x;
% j = j + y; 
% 
% [m, n] = size(A); 
% B = circshift(A, [ceil(m / 2) - i, ceil(n / 2) - j]);
% 
% end
