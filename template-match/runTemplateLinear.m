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

cellInds = find(cellInfo.type == 1 | cellInfo.type == 2);
Y = spikes(cellInds,:);

cv = cvpartition(sum(isFast), 'KFold', 5);

corrCoef = zeros(numel(cells), numel(f), numel(lambdas), 5);
W = zeros(numel(cells), numel(f), numel(lambdas), 5, 8);

%%
Yf = zeros(sum(isFast), numel(cells), numel(f));
for ii = 1:numFreq
    temp = convolve2(Y, psis(ii,:).', 'same');
    Yf(:,:,ii) = temp(:,isFast)';
end

%%
for ii = 1:numel(cells)
    load([file '.cell.' num2str(ii) '.mat'])
    fprintf('Now at Cell #%d.\n', ii)
    for jj = 1:numel(f)
        fprintf('Now at: %.1f Hz.\n', f(jj))
        Xf = convolve2(rmX, psis(jj,:).', 'same');
        yf = Yf(:,ii,jj); 
        [corrCoef(ii,jj,:,:), W(ii,jj,:,:,:)] = linearMdl(Xf(isFast,:), yf, lambdas, cv);
    end
end

%%
save([file '.res.' 'mat'], 'corrCoef', 'W', 'lambdas', 'cellInfo', 'cells')

%%
function [Ws, MSE] = linearMdl(X, y, lambdas, cv)

Ws = zeros(numel(lambdas), cv.NumTestSets, size(X, 2)); 
MSE = zeros(numel(lambdas), cv.NumTestSets);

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
    
    yPred = XTest * W;

    for jj = 1:nLambdas
        lambda = lambdas(jj);
        Ws(ii,jj,:) = W;
        MSE(ii,jj) = mean(abs(yTest - yPred).^2);
    end
end

end
