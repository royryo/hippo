function [Ws, WGood, lambdaGood, MSE, corrCoef, PLV, PPC, sigma] = regressGamJitter(X, Y, lambdas, fs, sweeps, f, psis, posd, runNum, isFast, schemeNum, cellInfo, cells)

posd = posd(isFast);
runNum = runNum(isFast);

[trainInds, testInds, cv] = makeCross(posd, runNum, schemeNum);

[~, ind] = min(abs(f - 40));
gamWavelet = psis(ind,:).';

Xf = convolve2(X, gamWavelet, 'same');

[u, s, ~] = svds(Xf, 1);
score = u * s;
scale = std(real(score));

Xf = Xf(isFast,:);
[XfN, sigma] = makeRegressors(Xf, trainInds);

jitterY = zeros(size(Y));

Ws = complex(zeros(numel(sweeps), cv.NumTestSets, numel(lambdas), size(X, 2), size(Y, 2)));
MSE = zeros(numel(sweeps), cv.NumTestSets, numel(lambdas), size(Y, 2));
WGood = complex(zeros(numel(sweeps), size(X, 2), size(Y, 2)));
lambdaGood = zeros(numel(sweeps), numel(unique(cellInfo.type(cells))));
corrCoef = complex(zeros(numel(sweeps), size(testInds, 2), size(Y, 2)));

PLV = zeros(numel(sweeps), size(testInds, 2), size(Y, 2));
PPC = zeros(numel(sweeps), size(testInds, 2), size(Y, 2));

for ii = 1:numel(sweeps)
    for jj = 1:numel(cells)
        jitterY(:,jj) = gamma_peak_jitter(Y(:,jj), score, fs, 40, ...
            sweeps(ii), 'LFPScale', scale, 'Seed', 47, 'MaxDisplacementSeconds', 0.2);
    end

    Yf = convolve2(jitterY, gamWavelet, 'same');
    Yf = Yf(isFast,:);

    [Ws(ii,:,:,:,:), MSE(ii,:,:,:)] = modelCV(Xf(trainInds,:), Yf(trainInds,:), lambdas, cv);
    
    [WGood(ii,:,:), lambdaGood(ii,:)] = refit(XfN(trainInds,:), Yf(trainInds,:), squeeze(MSE(ii,:,:,:)), lambdas, cellInfo, cells);
    
    [corrCoef(ii,:,:), YPred] = modelTest(XfN, Yf, squeeze(WGood(ii,:,:)), testInds);
    
    YRaw = jitterY(isFast,:);
    for jj = 1:size(testInds, 2)
        [PLV(ii,jj,:), PPC(ii,jj,:)] = coupl(... 
            angle(YPred{jj}), YRaw(testInds(:,jj),:)); 
    end
end

end

%%
function [WGood, lambdaGood] = refit(X, Y, MSE, lambdas, cellInfo, cells)

[XtX, XtY] = sufficientStat(X, Y);

lambdaGood = zeros(numel(unique(cellInfo.type(cells))), 1);
WGood = complex(zeros(size(X, 2), size(Y, 2)));

for ii = unique(cellInfo.type(cells)).'
    cellInds = cellInfo.type(cells) == ii;
    [~, ind] = min(squeeze(nanmean(nanmean(MSE(:,:,cellInds), 3))));
    lambdaGood(ii) = lambdas(ind);
    WGood(:,cellInds) = estimate(XtX, XtY(:,cellInds), lambdas(ind));
end

end
