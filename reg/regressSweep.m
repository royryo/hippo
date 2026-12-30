% function [Ws, WGood, lambdaGood, MSE, corrCoef, sigma] = regressSweep(X, Y, lambdas, fs, f, psis, pos, trialNum, fastInds, contextNum, cellInfo, cells) 
function [Ws, WGood, lambdaGood, MSE, corrCoef, sigma, sigmaA] = regressSweep(X, Y, lambdas, fs, f, psis, pos, trialNum, fastInds, contextNum, cellInfo, cells) 

pos = pos(fastInds);
trialNum = trialNum(fastInds);

[trainInds, testInds, cv] = makeCross(pos, trialNum, contextNum);

% Ws = complex(zeros(size(psis, 1), cv.NumTestSets, numel(lambdas), size(X, 2) * 8, size(Y, 2)));
% WGood = complex(zeros(size(psis, 1), size(X, 2) * 8, size(Y, 2)));
Ws = complex(zeros(size(psis, 1), cv.NumTestSets, numel(lambdas), size(X, 2), size(Y, 2)));
WGood = complex(zeros(size(psis, 1), size(X, 2), size(Y, 2)));
lambdaGood = zeros(size(psis, 1), numel(unique(cellInfo.type(cells))));
MSE = zeros(size(psis, 1), cv.NumTestSets, numel(lambdas), size(Y, 2));
corrCoef = complex(zeros(size(psis, 1), size(testInds, 2), size(Y, 2)));

sigma = zeros(size(psis, 1), size(X, 2));
sigmaA = zeros(size(psis, 1), size(X, 2) * 8);

for ii = 1:size(psis, 1)
    psi = psis(ii,:).'; 
    Xf = makeComplex(X, psi, fastInds);
    Yf = makeComplex(Y, psi, fastInds);
    
    % [Ws(ii,:,:,:,:), MSE(ii,:,:,:)] = modelCV(Xf(trainInds,:), Yf(trainInds,:), ...
    %     lambdas, cv, f(ii));
    [Ws(ii,:,:,:,:), MSE(ii,:,:,:)] = modelCV(Xf(trainInds,:), Yf(trainInds,:), ...
        lambdas, cv);
    
    % [XfN, sigma(ii,:), sigmaA(ii,:)] = makeRegressors(Xf, trainInds, f(ii));
    [XfN, sigma(ii,:)] = makeRegressors(Xf, trainInds);

    [WGood(ii,:,:), lambdaGood(ii,:)] = refit(XfN(trainInds,:), Yf(trainInds,:), ...
        squeeze(MSE(ii,:,:,:)), lambdas, cellInfo, cells);

    corrCoef(ii,:,:) = modelTest(XfN, Yf, squeeze(WGood(ii,:,:)), testInds);
end

end


%%
function [WGood, lambdaGood] = refit(X, Y, MSE, lambdas, cellInfo, cells)

[XtX, XtY] = sufficientStat(X, Y);

WGood = complex(zeros(size(X, 2), size(Y, 2)));
lambdaGood = zeros(numel(unique(cellInfo.type(cells))), 1);

for ii = unique(cellInfo.type(cells)).'
    cellInds = cellInfo.type(cells) == ii;
    [~, ind] = min(squeeze(nanmean(nanmean(MSE(:,:,cellInds), 3))));
    lambdaGood(ii) = lambdas(ind);
    WGood(:,cellInds) = estimate(XtX, XtY(:,cellInds), lambdas(ind));
end

end
