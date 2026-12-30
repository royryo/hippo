function [Ws1, Ws2, nll1, nll2] = glmTrain(XTrain, YTrain, XTest, YTest, lambdas, fnlin, xml, cellInfo, cells)

[XtX, XtY] = sufficientStat(XTrain, YTrain);

Ws1 = zeros(numel(lambdas), size(XTrain, 2), size(YTrain, 2));
Ws2 = zeros(numel(lambdas), size(XTrain, 2), size(YTrain, 2));
nll1 = zeros(numel(lambdas), size(YTrain, 2));
nll2 = zeros(numel(lambdas), size(YTrain, 2));

m = (size(XTrain, 2) - 1) / 2;

for ii = 1:size(YTrain, 2)
    channels = xml.AnatGrps(cellInfo.shank(cells(ii))).Channels + 1;
    channels = [1, channels + 1, channels + m + 1];
    % channels = [1, channels + 1];

    others = setdiff(1:size(XTrain, 2), channels);
    others = [1, others(others ~= 1)];
    
    W1 = glmEstimate(XTrain(:,channels), YTrain(:,ii), lambdas, fnlin, XtX(channels, channels), XtY(channels, ii));
    Ws1(:,channels,ii) = W1;

    nll1(:,ii) = -mean(logpoisspmf(YTest(:,ii), ...
        fnlin(XTest(:,channels) * W1.'))).';

    W2 = glmEstimate(XTrain(:,others), YTrain(:,ii), lambdas, fnlin, XtX(others, others), XtY(others, ii));
    Ws2(:,others,ii) = W2;

    nll2(:,ii) = -mean(logpoisspmf(YTest(:,ii), ...
        fnlin(XTest(:,others) * W2.'))).';
end

end
