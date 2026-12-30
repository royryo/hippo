%%
clear
close all

rng(47);

%%
file = 'ec014.723';

Par = LoadPar(file);

dSamp = 1;
fs = Par.lfpSampleRate / dSamp; 

%%
bin = 1000 / fs;
[spikes, cellInfo] = hipSpikes(file, bin);

%%
pos = fixPos2d([file '.whl']);
velx = [0; diff(pos(:,1))];
vely = [0; diff(pos(:,2))];
vel = sqrt(velx.^2 + vely.^2);
thresh = 0.1;
isFast = vel > (thresh * prctile(vel, 99));

%%
lfpSamp = size(spikes, 2);
t0 = 1:size(pos, 1);
t1 = linspace(1, size(pos, 1), lfpSamp);

isFast = interp1(t0, double(isFast), t1, 'nearest');
isFast = logical(round(isFast));

%%
[f, psis] = makeWavelets(fs);

lambdas = logspace(-5, 5, 11);

cells = find(cellInfo.type == 1 | cellInfo.type == 2);
Y = spikes(cells,:);

%%
x = floor(0.8 * size(Y, 2));
y = find(isFast);
trainInds = y <= x;
testInds = y > x;

K = 5;
cv = cvpartition(sum(trainInds), 'KFold', K);

%%
Yf = zeros(sum(isFast), numel(cells), numel(f));
for ii = 1:numel(f)
    psi = psis(ii,:);
    temp = convolve2(Y, psi, 'same');
    Yf(:,:,ii) = temp(:,isFast).';
end

%%
Ws = zeros(numel(cells), numel(f), K, numel(lambdas), 8);
WGood = zeros(numel(cells), numel(f), 8);
MSE = zeros(numel(cells), numel(f), K, numel(lambdas));
corrCoef = zeros(numel(cells), numel(f));

lambdaGood = zeros(2, numel(f));

%%
for ii = 1:numel(cells)
    S = load([file '.cell.' num2str(cellInfo.shank(cells(ii))) '.' num2str(cellInfo.clu(cells(ii))) '.mat'], 'rmX');
    rmX = S.rmX;

    for jj = 1:numel(f)
        psi = psis(jj,:);
        Xf = convolve2(rmX, psi, 'same');

        Xf = Xf(:,isFast).';
        yf = Yf(:,ii,jj); 

        [Ws(ii,jj,:,:,:), MSE(ii,jj,:,:)] = linearMdl( ...
            Xf(trainInds,:), yf(trainInds), lambdas, cv);
    end
end

%%
for ii = unique(cellInfo.type(cells)).'
    cellInds = cellInfo.type(cells) == ii;
    [~, ind] = min(squeeze(nanmean(nanmean(MSE(cellInds,:,:,:), 3))), [], 2);
    lambdaGood(ii,:) = lambdas(ind);
end

%%
for ii = 1:numel(cells)
    S = load([file '.cell.' num2str(cellInfo.shank(cells(ii))) '.' num2str(cellInfo.clu(cells(ii))) '.mat'], 'rmX');
    rmX = S.rmX;
    
    for jj = 1:numel(f)
        psi = psis(jj,:);
        Xf = convolve2(rmX, psi, 'same');

        Xf = Xf(:,isFast).';
        yf = Yf(:,ii,jj); 

        [WGood(ii,jj,:), yPred] = refit( ...
                Xf, yf, lambdaGood(cellInfo.type(cells(ii)),jj), trainInds, testInds);
        corrCoef(ii,jj) = complexCorr(yf(testInds), yPred);
    end
end

%%
save([file '.res.' '-interp.mat'], 'f', 'corrCoef', 'Ws', 'MSE', 'lambdas', 'cellInfo', 'cells')

%%
figure
for ii = 1:2
    subplot(1, 2, ii)
    plot(f, nanmean(real(corrCoef(cellInfo.type(cells) == ii,:))))
    set(gca, 'XScale', 'log', 'XMinorTick', 'off', 'XTick', flip(round(f(1:2:end))))
    xlim([f(end) f(1)])
    xlabel('Hz')
    if ii == 1
        ylabel('Re(r)')
        title('Pyramidal Cells')
    else
        title('Interneurons')
    end
end

%%
function [Ws, MSE] = linearMdl(X, y, lambdas, cv)

Ws = zeros(cv.NumTestSets, numel(lambdas), size(X, 2)); 
MSE = zeros(cv.NumTestSets, numel(lambdas));

for ii = 1:cv.NumTestSets
    trainInds = cv.training(ii); 
    XNorm = makeRegressors(X, trainInds);
    XTrain = XNorm(trainInds,:);
    yTrain = y(trainInds,:);
    
    [XtX, Xty] = sufficientStat(XTrain, yTrain);

    testInds = cv.test(ii);
    XTest = XNorm(testInds,:);
    yTest = y(testInds,:);

    for jj = 1:numel(lambdas)
        lambda = lambdas(jj);
        W = estimate(XtX, Xty, lambda);
        Ws(ii,jj,:) = W;
        yPred = XTest * W;
        MSE(ii,jj) = mean(abs(yTest - yPred).^2);
    end
end

end

%%
function [WGood, yPred] = refit(X, y, lambda, trainInds, testInds)

XNorm = makeRegressors(X, trainInds);

XTrain = XNorm(trainInds,:);
yTrain = y(trainInds);

[XtX, Xty] = sufficientStat(XTrain, yTrain);

WGood = estimate(XtX, Xty, lambda);
yPred = XNorm(testInds,:) * WGood;

end
