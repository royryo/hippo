function [Ws, WGood, MSE, corrCoef] = regressSweepMatchedSampled(X, Y, lambdas, psis, posd, runNum, isFast, schemeNum, xml, cellInfo, cells) 

posd = posd(isFast);
runNum = runNum(isFast);

[trainInds, testInds, cv] = makeCross(posd, runNum, schemeNum);

Ws = complex(zeros(size(psis, 1), numel(xml.AnatGrps), cv.NumTestSets, numel(lambdas), size(X, 2), size(Y, 2)));
WGood = complex(zeros(size(psis, 1), numel(xml.AnatGrps), size(X, 2), size(Y, 2)));
MSE = zeros(size(psis, 1), numel(xml.AnatGrps), cv.NumTestSets, numel(lambdas), size(Y, 2));
corrCoef = complex(zeros(size(psis, 1), numel(xml.AnatGrps), size(testInds, 2), size(Y, 2)));

for ii = 1:size(psis, 1)
    psi = psis(ii,:).'; 
    Xf = makeComplex(X, psi, isFast);
    Yf = makeComplex(Y, psi, isFast);
    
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
function Xf = makeComplex(X, psi, isFast)

Xf = convolve2(X, psi, 'same');
Xf = Xf(isFast,:);

end


%%
function WGood = refit(X, Y, MSE, lambdas, ...
    xml, cellInfo, cells)

[XtX, XtY] = sufficientStat(X, Y);

WGood = complex(zeros(numel(xml.AnatGrps), size(X, 2), size(Y, 2)));

for ii = unique(cellInfo.type(cells)).'
    cellInds = cellInfo.type(cells) == ii;
    
    [~, ind] = min(squeeze(nanmean(nanmean(nanmean(MSE(:,:,:,cellInds), 4), 2))));

    for jj = 1:numel(xml.AnatGrps)
        channels = xml.AnatGrps(jj).Channels + 1;
        
        WGood(jj,channels,cellInds) = estimate( ...
            XtX(channels,channels), XtY(channels,cellInds), ...
            lambdas(ind));
    end
end

end
