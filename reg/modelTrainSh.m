function [Ws1, MSE1, Ws2, MSE2] = modelTrainSh(XTrain, YTrain, XTest, YTest, lambdas, xml, cellInfo, cells)

[XtX, XtY] = sufficientStat(XTrain, YTrain);

Ws1 = zeros(numel(lambdas), size(XTrain, 2), size(YTrain, 2));
MSE1 = zeros(numel(lambdas), size(YTrain, 2));

Ws2 = zeros(numel(lambdas), size(XTrain, 2), size(YTrain, 2));
MSE2 = zeros(numel(lambdas), size(YTrain, 2));

for ii = unique(cellInfo.shank(cells)).'
    channels = ismember(1:size(XTrain, 2), xml.AnatGrps(ii).Channels + 1);
    cellInds = cellInfo.shank(cells) == ii;
    
    Xty = XtY(:,cellInds);  

    yTest = YTest(:,cellInds);

    for jj = 1:numel(lambdas)
        lambda = lambdas(jj);
        [Ws1(jj,channels,cellInds), MSE1(jj,cellInds)] = ... 
            wrapper(XtX(channels,channels), Xty(channels,:), ...
            XTest(:,channels), yTest, lambda);
        [Ws2(jj,~channels,cellInds), MSE2(jj,cellInds)] = ...
            wrapper(XtX(~channels,~channels), Xty(~channels,:), ...
            XTest(:,~channels), yTest, lambda);
    end
end

end

%%
function [W, MSE] = wrapper(XtX, Xty, xTest, yTest, lambda)

W = estimate(XtX, Xty, lambda);
MSE = mean(abs(yTest - (xTest * W)).^2);

end
