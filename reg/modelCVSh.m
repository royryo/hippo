function [Ws1, MSE1, Ws2, MSE2] = modelCVSh(X, Y, lambdas, cv, xml, cellInfo, cells)

Ws1 = zeros(cv.NumTestSets, numel(lambdas), size(X, 2), size(Y, 2));
MSE1 = zeros(cv.NumTestSets, numel(lambdas), size(Y, 2));

Ws2 = zeros(cv.NumTestSets, numel(lambdas), size(X, 2), size(Y, 2));
MSE2 = zeros(cv.NumTestSets, numel(lambdas), size(Y, 2));

for ii = 1:cv.NumTestSets
    trainInds = cv.training(ii); 
    XNorm = makeRegressors(X, trainInds);
    XTrain = XNorm(trainInds,:);
    YTrain = Y(trainInds,:);

    testInds = cv.test(ii);
    XTest = XNorm(testInds,:);
    YTest = Y(testInds,:);
    
    [Ws1(ii,:,:,:), MSE1(ii,:,:), Ws2(ii,:,:,:), MSE2(ii,:,:)] = ...
        modelTrainSh(XTrain, YTrain, XTest, YTest, lambdas, xml, cellInfo, cells);
end

end
