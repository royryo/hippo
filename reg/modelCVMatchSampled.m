function [Ws, MSE] = modelCVMatchSampled(X, Y, lambdas, cv, xml)

Ws = zeros(numel(xml.AnatGrps), cv.NumTestSets, numel(lambdas), size(X, 2), size(Y, 2));
MSE = zeros(numel(xml.AnatGrps), cv.NumTestSets, numel(lambdas), size(Y, 2));

for ii = 1:cv.NumTestSets
    trainInds = cv.training(ii); 
    XNorm = makeRegressors(X, trainInds);
    XTrain = XNorm(trainInds,:);
    YTrain = Y(trainInds,:);

    testInds = cv.test(ii);
    XTest = XNorm(testInds,:);
    YTest = Y(testInds,:);
    
    [Ws(:,ii,:,:,:), MSE(:,ii,:,:)] = ...
        modelTrainMatchSampled(XTrain, YTrain, XTest, YTest, lambdas, xml);
end

end
