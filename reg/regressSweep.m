function [f, Ws, optimW, MSE, corrCoef] = regressSweep(X, Y, lambdas, fs, posd, runNum, isFast, schemeNum, cellInfo, cells) 

posd = posd(isFast);
runNum = runNum(isFast);

[trainInds, testInds, cv] = makeCross(posd, runNum, schemeNum);

[f, psis] = makeWavelets(fs);

Ws = complex(zeros(numel(f), cv.NumTestSets, numel(lambdas), size(X, 2), size(Y, 2)));
optimWs = complex(zeros(numel(f), size(X, 2), size(Y, 2)));
MSE = zeros(numel(f), cv.NumTestSets, numel(lambdas), size(Y, 2));
corrCoef = complex(zeros(numel(f), 2, size(Y, 2)));

for ii = 1:numel(f)
    fprintf('Now at: %.1f Hz.\n', f(ii))

    psi = psis(ii,:).'; 
    Xf = makeComplex(X, psi, isFast);
    Yf = makeComplex(Y, psi, isFast);

    [W, temp] = modelCV(Xf(trainInds,:), Yf(trainInds,:), lambdas, cv);
    Ws(ii,:,:,:,:) = W;
    MSE(ii,:,:,:) = temp;
    
    XNo = makeRegressors(Xf, trainInds);

    optimW = refitWeights(XNo(trainInds,:), Yf(trainInds,:), temp, lambdas, cellInfo, cells);
    optimWs(ii,:,:) = optimW;

    corrCoef(ii,:,:) = modelTest(XNo, Yf, optimW, testInds);
end

end

%%
function Xf = makeComplex(X, psi, isFast)

Xf = convolve2(X, psi, 'same');
Xf = Xf(isFast,:);

end

%%
function optimW = refitWeights(X, Y, MSE, lambdas, cellInfo, cells)

[XtX, XtY, I] = suffStat(X, Y);

optimW = complex(zeros(size(X, 2), size(Y, 2)));

for ii = 1:2
    cellInds = cellInfo.type(cells) == ii;
    [~, lambdaInd] = min(squeeze(nanmean(nanmean(MSE(:,:,cellInds), 3))));
    optimW(:,cellInds) = (XtX + lambdas(lambdaInd) * I) \ XtY(:,cellInds);
end

end
