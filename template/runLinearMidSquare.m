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
Y = spikes(cells,:)';

%%
lfps = hipFieldPotentials(file, dSamp);
X = lfps;

%%
x = floor(0.8 * lfpSamp);
y = find(isFast);
trainInds = y <= x;
testInds = y > x;

K = 5;
cv = cvpartition(sum(trainInds), 'KFold', K);

%%
Ws = zeros(numel(f), numel(cells), K, numel(lambdas), 8);
WGood = zeros(numel(f), numel(cells), 8);
MSE = zeros(numel(f), numel(cells), K, numel(lambdas));
corrCoef = zeros(numel(f), numel(cells));

lambdaGood = zeros(numel(f), 2);

for ii = 1:numel(f)
    psi = psis(ii,:).';
    Xf = makeComplex(X, psi, isFast);
    Yf = makeComplex(Y, psi, isFast);

    for jj = unique(cellInfo.shank(cells)).'
        channels = Par.ElecGp{jj} + 1;
        cellInds = cellInfo.shank(cells) == jj;
        
        Xj = Xf(:,channels);
        Yj = Yf(:,cellInds);

        [Ws(ii,cellInds,:,:,:), MSE(ii,cellInds,:,:)] = linearMdl( ...
            Xj(trainInds,:), Yj(trainInds,:), lambdas, cv);
    end

    for jj = unique(cellInfo.type(cells)).'
        cellInds = cellInfo.type(cells) == jj;

        [~, ind] = min(squeeze(nanmean(nanmean(MSE(ii,cellInds,:,:), 3), 2)));
        lambdaGood(ii,jj) = lambdas(ind);        
    end

    for jj = unique(cellInfo.shank(cells)).'
        channels = Par.ElecGp{jj} + 1;

        for kk = unique(cellInfo.type(cells)).' 
            cellInds = cellInfo.shank(cells) == jj & cellInfo.type(cells) == kk;
               
            Xj = Xf(:,channels);
            Yj = Yf(:,cellInds);

            [WGood(ii,cellInds,:), YPred] = refit( ...
                Xj, Yj, lambdaGood(ii,kk), trainInds, testInds);

            corrCoef(ii,cellInds) = complexCorr(Yj(testInds,:), YPred);     
        end
    end
end

%%
% save([file '.res.' 'midSq.mat'], 'f', 'corrCoef', 'Ws', 'MSE', 'lambdas', 'cellInfo', 'cells')

%%
figure
for ii = 1:2
    subplot(1, 2, ii)
    plot(f, nanmean(real(corrCoef(:,cellInfo.type(cells) == ii)), 2))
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
function Y = makeComplex(X, psi, isFast)

Y = convolve2(X, psi, 'same');
Y = Y(isFast,:);

end

%%
function [Ws, MSE] = linearMdl(X, Y, lambdas, cv)

Ws = zeros(size(Y, 2), cv.NumTestSets, numel(lambdas), size(X, 2)); 
MSE = zeros( size(Y, 2), cv.NumTestSets, numel(lambdas));

for ii = 1:cv.NumTestSets
    trainInds = cv.training(ii); 
    XNorm = makeRegressors(X, trainInds);
    XTrain = XNorm(trainInds,:);
    yTrain = Y(trainInds,:);
    
    [XtX, Xty] = sufficientStat(XTrain, yTrain);

    testInds = cv.test(ii);
    XTest = XNorm(testInds,:);
    YTest = Y(testInds,:);

    for jj = 1:numel(lambdas)
        lambda = lambdas(jj);
        W = estimate(XtX, Xty, lambda);
        Ws(:,ii,jj,:) = W.';
        YPred = XTest * W;
        MSE(:,ii,jj) = mean(abs(YTest - YPred).^2).';
    end
end

end

%%
function [WGood, YPred] = refit(X, Y, lambda, trainInds, testInds)

XNorm = makeRegressors(X, trainInds);

XTrain = XNorm(trainInds,:);
YTrain = Y(trainInds,:);

[XtX, Xty] = sufficientStat(XTrain, YTrain);

WGood = estimate(XtX, Xty, lambda);
YPred = XNorm(testInds,:) * WGood;

WGood = WGood.';

end
