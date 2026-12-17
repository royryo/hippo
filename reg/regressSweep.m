function [Ws, WGood, MSE, corrCoef] = regressSweep(X, Y, lambdas, psis, posd, runNum, isFast, schemeNum, cellInfo, cells) 

posd = posd(isFast);
runNum = runNum(isFast);

[trainInds, testInds, cv] = makeCross(posd, runNum, schemeNum);

Ws = complex(zeros(size(psis, 1), cv.NumTestSets, numel(lambdas), size(X, 2), size(Y, 2)));
WGood = complex(zeros(size(psis, 1), size(X, 2), size(Y, 2)));
MSE = zeros(size(psis, 1), cv.NumTestSets, numel(lambdas), size(Y, 2));
corrCoef = complex(zeros(size(psis, 1), size(testInds, 2), size(Y, 2)));

for ii = 1:size(psis, 1)
    psi = psis(ii,:).'; 
    Xf = makeComplex(X, psi, isFast);
    Yf = makeComplex(Y, psi, isFast);
    
    [Ws(ii,:,:,:,:), MSE(ii,:,:,:)] = modelCV(Xf(trainInds,:), Yf(trainInds,:), lambdas, cv);
    
    XfN = makeRegressors(Xf, trainInds);

    WGood(ii,:,:) = refit(XfN(trainInds,:), Yf(trainInds,:), squeeze(MSE(ii,:,:,:)), lambdas, cellInfo, cells);

    corrCoef(ii,:,:) = modelTest(XfN, Yf, squeeze(WGood(ii,:,:)), testInds);
end

end

%%
function Xf = makeComplex(X, psi, isFast)

Xf = convolve2(X, psi, 'same');
Xf = Xf(isFast,:);

end


%%
function WGood = refit(X, Y, MSE, lambdas, cellInfo, cells)

[XtX, XtY] = sufficientStat(X, Y);

WGood = complex(zeros(size(X, 2), size(Y, 2)));

for ii = unique(cellInfo.type(cells)).'
    cellInds = cellInfo.type(cells) == ii;
    [~, ind] = min(squeeze(nanmean(nanmean(MSE(:,:,cellInds), 3))));
    WGood(:,cellInds) = estimate(XtX, XtY(:,cellInds), lambdas(ind));
end

end
