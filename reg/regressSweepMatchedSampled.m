function [Ws, WGood, lambdaGood, MSE, corrCoef] = regressSweepMatchedSampled(X, Y, lambdas, psis, pos, trialNum, fastInds, contextNum, xml, cellInfo, cells) 

pos = pos(fastInds);
trialNum = trialNum(fastInds);

[trainInds, testInds, cv] = makeCross(pos, trialNum, contextNum);

Ws = complex(zeros(size(psis, 1), numel(xml.AnatGrps), cv.NumTestSets, numel(lambdas), size(X, 2), size(Y, 2)));
WGood = complex(zeros(size(psis, 1), numel(xml.AnatGrps), size(X, 2), size(Y, 2)));
lambdaGood = zeros(size(psis, 1), numel(unique(cellInfo.type(cells))));
MSE = zeros(size(psis, 1), numel(xml.AnatGrps), cv.NumTestSets, numel(lambdas), size(Y, 2));
corrCoef = complex(zeros(size(psis, 1), numel(xml.AnatGrps), size(testInds, 2), size(Y, 2)));

for ii = 1:size(psis, 1)
    psi = psis(ii,:).'; 
    Xf = makeComplex(X, psi, fastInds);
    Yf = makeComplex(Y, psi, fastInds);
    
    [Ws(ii,:,:,:,:,:), MSE(ii,:,:,:,:)] = ...
        modelCVMatchSampled(Xf(trainInds,:), Yf(trainInds,:), lambdas, cv, xml);
    
    XfN = makeRegressors(Xf, trainInds);

    WGood(ii,:,:,:) = refit(XfN(trainInds,:), Yf(trainInds,:), ...
        squeeze(MSE(ii,:,:,:,:)), lambdas, xml, cellInfo, cells);

    corrCoef(ii,:,:,:) = modelTestMatchSampled(XfN, Yf, ...
        squeeze(WGood(ii,:,:,:)), testInds, xml);

end

end


%%
function [WGood, lambdaGood] = refit(X, Y, MSE, lambdas, ...
    xml, cellInfo, cells)

[XtX, XtY] = sufficientStat(X, Y);

WGood = complex(zeros(numel(xml.AnatGrps), size(X, 2), size(Y, 2)));
lambdaGood = zeros(numel(unique(cellInfo.type(cells))), 1);

for ii = unique(cellInfo.type(cells)).'
    cellInds = cellInfo.type(cells) == ii;
    
    [~, ind] = min(squeeze(nanmean(nanmean(nanmean(MSE(:,:,:,cellInds), 4), 2))));
        
    lambdaGood(ii) = lambdas(ind);

    for jj = 1:numel(xml.AnatGrps)
        channels = xml.AnatGrps(jj).Channels + 1;
        
        WGood(jj,channels,cellInds) = estimate( ...
            XtX(channels,channels), XtY(channels,cellInds), ...
            lambdas(ind));
    end
end

end
