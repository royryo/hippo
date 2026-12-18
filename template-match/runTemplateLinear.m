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
[psis, f] = makeWavelets(fs);

lambdas = 10.^(-5:0);

cells = find(cellInfo.type == 1 | cellInfo.type == 2);
Y = spikes(cells,:);

K = 5;
cv = cvpartition(sum(isFast), 'KFold', K);

%%
Yf = zeros(sum(isFast), numel(cells), numel(f));
for ii = 1:numel(f)
    temp = convolve2(Y, psis(ii,:).', 'same');
    Yf(:,:,ii) = temp(:,isFast)';
end

%%
Ws = zeros(numel(cells), numel(f), numel(lambdas), K, 8);
MSE = zeros(numel(cells), numel(f), numel(lambdas), K);
corrCoef = zeros(numel(cells), numel(f), numel(lambdas), K);

for ii = 1:numel(cells)
    load([file '.cell.' num2str(cells(ii)) '.mat'])
    fprintf('Now at Cell #%d.\n', ii)
    for jj = 1:numel(f)
        fprintf('Now at: %.1f Hz.\n', f(jj))
        Xf = convolve2(rmX, psis(jj,:).', 'same');
        Xf = Xf(isFast,:);
        yf = Yf(:,ii,jj); 
        [Ws(ii,jj,:,:,:), MSE(ii,jj,:,:)] = linearMdl(Xf, yf, lambdas, cv);
        WGood = refit(Xf, yf, lambdas, squeeze(MSE(ii,jj,:,:)));
        corrCoef(ii,jj,:,:) = complexCorr(yf, Xf * WGood);
    end
end

%%
save([file '.res.' 'mat'], 'corrCoef', 'W', 'lambdas', 'cellInfo', 'cells')

%%
function [Ws, MSE] = linearMdl(X, y, lambdas, cv)

Ws = zeros(cv.NumTestSets, numel(lambdas), size(X, 2)); 
MSE = zeros(cv.NumTestSets, numel(lambdas));

for ii = 1:cv.NumTestSets
    trainInds = cv.training(ii); 
    XNorm = makeRegressors(X, trainInds);
    XTrain = XNorm(trainInds,:);
    yTrain = y(trainInds,:);
    
    XtX = (XTrain' * XTrain) / size(X, 1);
    Xty = (XTrain' * yTrain) / size(X, 1);
    W = estimate(XtX, Xty, lambda);
    Ws(ii,jj,:) = W;
    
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
function WGood = refit(X, y, lambdas, MSE)

[~, ind] = min(nanmean(MSE, 2));
XNorm = makeRegressors(X, size(X, 1));
XtX = (XNorm' * XNorm) / size(X, 1);
Xty = (XNorm' * y) / size(X, 1);

WGood = estimate(XtX, Xty, lambdas(ind));

end
