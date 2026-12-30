function [P, D] = glmHF(X, Y, lambdas, fnlin, psi, psisOut, pos, trialNum, fastInds, contextNum, xml, cellInfo, cells) 

pos = pos(fastInds);
trialNum = trialNum(fastInds);

Y = Y(fastInds,:);

Xf = makeComplex(X, psi, fastInds);

U = SVD(Xf);
POW = sqrt(mean(abs(U).^2, 2));
inds = zscore(POW) < 5;
Xf = Xf(inds,:);
Y = Y(inds,:);
pos = pos(inds);
trialNum = trialNum(inds);

[trainInds, testInds, cv] = makeCross(pos, trialNum, contextNum);

mu0 = mean(Y(trainInds,:));

[Ws1, Ws2, nll1, nll2] = ...
    glmCV(Xf(trainInds,:), Y(trainInds,:), lambdas, fnlin, cv, xml, cellInfo, cells);

[XfN, sigma] = makeGLMRegressors(Xf, trainInds);

[WGood1, WGood2, lambdaGood1, lambdaGood2] = ...
    refit(XfN(trainInds,:), Y(trainInds,:), nll1, nll2, lambdas, fnlin, xml, cellInfo, cells);

[info1, info2, cohere1, cohere2] = ... 
    glmTest(XfN, Y, WGood1, WGood2, fnlin, testInds, mu0, psisOut);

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

[XtX, XtY] = sufficientStat(X, Y);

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
        % channels = [1, channels + 1];

        others = setdiff(1:size(X, 2), channels);
        others = [1, others(others ~= 1)];
        
        W = glmEstimate(X(:,channels), Y(:,jj), lambdas(ind1), fnlin, XtX(channels, channels), XtY(channels, jj));
        WGood1(channels,jj) = W.';
        
        W = glmEstimate(X(:,others), Y(:,jj), lambdas(ind2), fnlin, XtX(others, others), XtY(others, jj));
        WGood2(others,jj) = W.';
    end
end

end

