function [Ws, WGood, nll, info, cohere] = regressSweepPoisson(X, Y, lambdas, fnlin, psis, psisOut, posd, runNum, isFast, schemeNum, cellInfo, cells) 

posd = posd(isFast);
runNum = runNum(isFast);

[trainInds, testInds, cv] = makeCross(posd, runNum, schemeNum);

Ws = zeros(size(psis, 1), cv.NumTestSets, numel(lambdas), size(X, 2) * 2 + 1, size(Y, 2));
WGood = zeros(size(psis, 1), size(X, 2) * 2 + 1, size(Y, 2));
nll = zeros(size(psis, 1), cv.NumTestSets, numel(lambdas), size(Y, 2));
info = zeros(size(psis, 1), size(testInds, 2), size(Y, 2));
cohere = complex(zeros(size(psis, 1), size(testInds, 2), size(psisOut, 1), size(Y, 2)));

Y = Y(isFast,:);
mu0 = mean(Y(trainInds,:));

for ii = 1:size(psis, 1)
    psi = psis(ii,:).'; 
    Xf = makeComplex(X, psi, isFast);

    [Ws(ii,:,:,:,:), nll(ii,:,:,:)] = glmCV(Xf(trainInds,:), Y(trainInds,:), lambdas, fnlin, cv, 0);
    
    XfN = makeGLMRegressors(Xf, trainInds);

    WGood(ii,:,:) = refit(XfN(trainInds,:), Y(trainInds,:), squeeze(nll(ii,:,:,:)), lambdas, fnlin, cellInfo, cells);

    [info(ii,:,:), cohere(ii,:,:,:)] = glmTest(XfN, Y, squeeze(WGood(ii,:,:)), fnlin, testInds, mu0, psisOut);
end

end

%%
function Xf = makeComplex(X, psi, isFast)

Xf = convolve2(X, psi, 'same');
Xf = Xf(isFast,:);

end

%%
function WGood = refit(X, Y, nll, lambdas, fnlin, cellInfo, cells)

WGood = zeros(size(X, 2), size(Y, 2));

for ii = unique(cellInfo.type(cells)).'
    cellInds = find(cellInfo.type(cells) == ii);
    [~, lamInd] = min(squeeze(nanmean(nanmean(nll(:,:,cellInds), 3))));
    for jj = cellInds.'
        w = estimate(X, Y(:,jj), lambdas(lamInd), fnlin, 'quasi-newton', 'poisson');
        WGood(:,jj) = w.';
    end
end

end
