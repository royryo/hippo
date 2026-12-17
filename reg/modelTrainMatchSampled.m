function [Ws, MSE] = modelTrainMatchSampled(XTrain, YTrain, XTest, YTest, lambdas, xml)

[XtX, XtY] = sufficientStat(XTrain, YTrain);

Ws = zeros(numel(xml.AnatGrps), numel(lambdas), size(XTrain, 2), size(YTrain, 2));
MSE = zeros(numel(xml.AnatGrps), numel(lambdas), size(YTrain, 2));

for ii = 1:numel(xml.AnatGrps)
    channels = xml.AnatGrps(ii).Channels + 1;

    xtx = XtX(channels,channels);
    xtY = XtY(channels,:);  
    
    xTest = XTest(:,channels);

    for jj = 1:numel(lambdas)
        w = estimate(xtx, xtY, lambdas(jj));
        Ws(ii,jj,channels,:) = w;
        MSE(ii,jj,:) = mean(abs(YTest - (xTest * w)).^2);
    end
end

end
