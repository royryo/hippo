function [Ws, WGood, nll, info, cohere] = glmHf(X, Y, lambdas, fnlin, psi, psisOut, posd, runNum, isFast, schemeNum, cellInfo, cells, flag) 

posd = posd(isFast);
runNum = runNum(isFast);

[trainInds, testInds, cv] = makeCross(posd, runNum, schemeNum);

Y = Y(isFast,:);
mu0 = mean(Y(trainInds,:));

Xf = makeComplex(X, psi, isFast);

[Ws, nll] = glmCV(Xf(trainInds,:), Y(trainInds,:), lambdas, fnlin, cv, flag);

XfN = makeGLMRegressors(Xf, trainInds, flag);

WGood = refit(XfN(trainInds,:), Y(trainInds,:), squeeze(nll(ii,:,:,:)), lambdas, fnlin, cellInfo, cells);

[info, cohere] = glmTest(XfN, Y, squeeze(WGood(ii,:,:)), fnlin, testInds, mu0, psisOut);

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
        w = estimate(X, Y(:,cellInds(jj)), lambdas(lamInd), fnlin, 'quasi-newton', 'poisson');
        WGood(:,jj) = w.';
    end
end

end
