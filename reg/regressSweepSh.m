function [P, D] = regressSweepSh(X, Y, lambdas, psis, pos, trialNum, fastInds, contextNum, xml, cellInfo, cells) 

pos = pos(fastInds);
trialNum = trialNum(fastInds);

[trainInds, testInds, cv] = makeCross(pos, trialNum, contextNum);

Ws1 = complex(zeros(size(psis, 1), cv.NumTestSets, numel(lambdas), size(X, 2), size(Y, 2)));
WGood1 = complex(zeros(size(psis, 1), size(X, 2), size(Y, 2)));
lambdaGood1 = zeros(size(psis, 1), numel(unique(cellInfo.type(cells))));

MSE1 = zeros(size(psis, 1), cv.NumTestSets, numel(lambdas), size(Y, 2));
corrCoef1 = complex(zeros(size(psis, 1), size(testInds, 2), size(Y, 2)));

Ws2 = complex(zeros(size(psis, 1), cv.NumTestSets, numel(lambdas), size(X, 2), size(Y, 2)));
WGood2 = complex(zeros(size(psis, 1), size(X, 2), size(Y, 2)));
lambdaGood2 = zeros(size(psis, 1), numel(unique(cellInfo.type(cells))));
MSE2 = zeros(size(psis, 1), cv.NumTestSets, numel(lambdas), size(Y, 2));
corrCoef2 = complex(zeros(size(psis, 1), size(testInds, 2), size(Y, 2)));


for ii = 1:size(psis, 1)
    psi = psis(ii,:).'; 
    Xf = makeComplex(X, psi, fastInds);
    Yf = makeComplex(Y, psi, fastInds);
    
    [Ws1(ii,:,:,:,:), MSE1(ii,:,:,:), Ws2(ii,:,:,:,:), MSE2(ii,:,:,:)] = ...
        modelCVSh(Xf(trainInds,:), Yf(trainInds,:), lambdas, cv, ...
        xml, cellInfo, cells);
    
    XfN = makeRegressors(Xf, trainInds);

    [WGood1(ii,:,:), lambdaGood1(ii,:), WGood2(ii,:,:), lambdaGood2(ii,:)] = ...
        refit(XfN(trainInds,:), Yf(trainInds,:), ...
        squeeze(MSE1(ii,:,:,:)), squeeze(MSE2(ii,:,:,:)), lambdas, ...
        xml, cellInfo, cells);

    [corrCoef1(ii,:,:), corrCoef2(ii,:,:)] = modelTestSh(XfN, Yf, ...
        squeeze(WGood1(ii,:,:)), squeeze(WGood2(ii,:,:)), ...
        testInds, xml, cellInfo, cells);

end

P.Ws = Ws1;
P.WGood = WGood1;
P.lambdaGood = lambdaGood1;
P.MSE = MSE1;
P.corrCoef = corrCoef1;

D.Ws = Ws2;
D.WGood = WGood2;
D.lambdaGood = lambdaGood2;
D.MSE = MSE2;
D.corrCoef = corrCoef2;

end


%%
function [WGood1, lambdaGood1, WGood2, lambdaGood2] = refit(X, Y, MSE1, MSE2, lambdas, ...
    xml, cellInfo, cells)

[XtX, XtY] = sufficientStat(X, Y);

WGood1 = complex(zeros(size(X, 2), size(Y, 2)));
lambdaGood1 = zeros(numel(unique(cellInfo.type(cells))), 1);

WGood2 = complex(zeros(size(X, 2), size(Y, 2)));
lambdaGood2 = zeros(numel(unique(cellInfo.type(cells))), 1);

for ii = unique(cellInfo.type(cells)).'
    temp = cellInfo.type(cells) == ii;

    [~, ind1] = min(squeeze(nanmean(nanmean(MSE1(:,:,temp), 3))));
    [~, ind2] = min(squeeze(nanmean(nanmean(MSE2(:,:,temp), 3))));

    lambdaGood1(ii) = lambdas(ind1);
    lambdaGood2(ii) = lambdas(ind2);

    for jj = unique(cellInfo.shank(cells)).'
        cellInds = temp & cellInfo.shank(cells) == jj;
        
        if ~any(cellInds)
            continue
        end

        channels = ismember(1:size(X, 2), xml.AnatGrps(jj).Channels + 1);
        
        WGood1(channels,cellInds) = estimate(XtX(channels,channels), XtY(channels,cellInds), lambdas(ind1));
        WGood2(~channels,cellInds) = estimate(XtX(~channels,~channels), XtY(~channels,cellInds), lambdas(ind2));
    end
end

end
