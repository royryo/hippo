%%
clear
close all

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

lambdas = 10.^(-5:0);

cells = find(cellInfo.type == 1 | cellInfo.type == 2);
Y = spikes(cells,:);

%%
spl = floor(0.5 * size(Y, 2));
trainInds = find(isFast) <= spl;
testInds = find(isFast) > spl;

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

for ii = 1:numel(cells)
    load([file '.cell.' num2str(cells(ii)) '.mat'])
    fprintf('Now at Cell #%d.\n', ii)
    for jj = 1:numel(f)
        fprintf('Now at: %.1f Hz.\n', f(jj))
        psi = psis(jj,:);
        Xf = convolve2(rmX, psi, 'same');
        Xf = Xf(:,isFast).';
        yf = Yf(:,ii,jj); 
        [Ws(ii,jj,:,:,:), MSE(ii,jj,:,:)] = linearMdl( ...
            Xf(trainInds,:), yf(trainInds), lambdas, cv);
        [WGood(ii,jj,:), yPred] = refit( ...
            Xf, yf, lambdas, squeeze(MSE(ii,jj,:,:)), trainInds, testInds);
        corrCoef(ii,jj) = complexCorr(yf(testInds), yPred);
    end
end

%%
save([file '.res.' 'mat'], 'f', 'corrCoef', 'Ws', 'MSE', 'lambdas', 'cellInfo', 'cells')

%%
plot(f, nanmean(real(corrCoef(cellInfo.type(cells) == 2,:))))
set(gca, 'XScale', 'log', 'XMinorTick', 'off', 'XTick', flip(round(f(1:2:end))))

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
function [WGood, yPred] = refit(X, y, lambdas, MSE, trainInds, testInds)

[~, ind] = min(nanmean(MSE));
XNorm = makeRegressors(X, trainInds);

XTrain = XNorm(trainInds,:);
yTrain = y(trainInds);

[XtX, Xty] = sufficientStat(XTrain, yTrain);

WGood = estimate(XtX, Xty, lambdas(ind));
yPred = XNorm(testInds,:) * WGood;

end
