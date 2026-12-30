function [P, D] = regressSweepPoisson(X, Y, lambdas, fnlin, psis, psisOut, pos, trialNum, fastInds, contextNum, xml, cellInfo, cells) 

pos = pos(fastInds);
trialNum = trialNum(fastInds);

[trainInds, testInds, cv] = makeCross(pos, trialNum, contextNum);

Ws1 = zeros(size(psis, 1), cv.NumTestSets, numel(lambdas), size(X, 2) * 2 + 1, size(Y, 2));
Ws2 = zeros(size(psis, 1), cv.NumTestSets, numel(lambdas), size(X, 2) * 2 + 1, size(Y, 2));
WGood1 = zeros(size(psis, 1), size(X, 2) * 2 + 1, size(Y, 2));
WGood2 = zeros(size(psis, 1), size(X, 2) * 2 + 1, size(Y, 2));
lambdaGood1 = zeros(size(psis, 1), numel(unique(cellInfo.type(cells))));
lambdaGood2 = zeros(size(psis, 1), numel(unique(cellInfo.type(cells))));
nll1 = zeros(size(psis, 1), cv.NumTestSets, numel(lambdas), size(Y, 2));
nll2 = zeros(size(psis, 1), cv.NumTestSets, numel(lambdas), size(Y, 2));
info1 = zeros(size(psis, 1), size(testInds, 2), size(Y, 2));
info2 = zeros(size(psis, 1), size(testInds, 2), size(Y, 2));
cohere1 = complex(zeros(size(psis, 1), size(testInds, 2), size(psisOut, 1), size(Y, 2)));
cohere2 = complex(zeros(size(psis, 1), size(testInds, 2), size(psisOut, 1), size(Y, 2)));

sigma = zeros(size(psis, 1), size(X, 2) * 2);

Y = Y(fastInds,:);
mu0 = mean(Y(trainInds,:));

for ii = 1:size(psis, 1)
    psi = psis(ii,:).'; 
    Xf = makeComplex(X, psi, fastInds);
    
    [Ws1(ii,:,:,:,:), Ws2(ii,:,:,:,:), nll1(ii,:,:,:), nll2(ii,:,:,:)] = ...
        glmCV(Xf(trainInds,:), Y(trainInds,:), lambdas, fnlin, cv, xml, cellInfo, cells);
    
    [XfN, sigma(ii,:)] = makeGLMRegressors(Xf, trainInds);

    [WGood1(ii,:,:), WGood2(ii,:,:), lambdaGood1(ii,:,:), lambdaGood2(ii,:,:)] = ...
        refit(XfN(trainInds,:), Y(trainInds,:), squeeze(nll1(ii,:,:,:)), squeeze(nll2(ii,:,:,:)), lambdas, fnlin, xml, cellInfo, cells);

    [info1(ii,:,:), info2(ii,:,:), cohere1(ii,:,:,:), cohere2(ii,:,:,:)] = ... 
        glmTest(XfN, Y, squeeze(WGood1(ii,:,:)), squeeze(WGood2(ii,:,:)), fnlin, testInds, mu0, psisOut);
end

P.Ws = Ws1;
P.WGood = WGood1;
P.lambdaGood = lambdaGood1;
P.nll = nll1;
P.info = info1;
P.cohere = cohere1;
P.sigma = sigma;

D.Ws = Ws2;
D.WGood = WGood2;
D.lambdaGood = lambdaGood2;
D.nll = nll2;
D.info = info2;
D.cohere = cohere2;
D.sigma = sigma;

end


%%
function [WGood1, WGood2, lambdaGood1, lambdaGood2] = refit(X, Y, nll1, nll2, lambdas, fnlin, xml, cellInfo, cells)

WGood1 = zeros(size(X, 2), size(Y, 2));
WGood2 = zeros(size(X, 2), size(Y, 2));
lambdaGood1 = zeros(numel(unique(cellInfo.type(cells))), 1);
lambdaGood2 = zeros(numel(unique(cellInfo.type(cells))), 1);

m = (size(X, 2) - 1) / 2;

for ii = unique(cellInfo.type(cells)).'
    cellInds = find(cellInfo.type(cells) == ii);
    [~, ind1] = min(squeeze(nanmean(nanmean(nll1(:,:,cellInds), 3))));
    [~, ind2] = min(squeeze(nanmean(nanmean(nll2(:,:,cellInds), 3))));

    lambdaGood1(ii) = lambdas(ind1);
    lambdaGood2(ii) = lambdas(ind2);

    for jj = cellInds.'
        channels = xml.AnatGrps(cellInfo.shank(cells(jj))).Channels + 1; 
        channels = [1, channels + 1, channels + m + 1];

        others = setdiff(1:size(X, 2), channels);
        others = [1, others(others ~= 1)];

        W = glmEstimate(X(:,channels), Y(:,jj), lambdas(ind1), fnlin, zeros(numel(channels), 1));
        WGood1(channels,jj) = W.';

        W = glmEstimate(X(:,others), Y(:,jj), lambdas(ind2), fnlin, zeros(numel(others), 1));
        WGood2(others,jj) = W.';
    end
end

end
