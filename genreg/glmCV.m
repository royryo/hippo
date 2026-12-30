function [Ws1, Ws2, nll1, nll2] = glmCV(X, Y, lambdas, fnlin, cv, xml, cellInfo, cells)

Ws1 = zeros(cv.NumTestSets, numel(lambdas), size(X, 2) * 2 + 1, size(Y, 2));
Ws2 = zeros(cv.NumTestSets, numel(lambdas), size(X, 2) * 2 + 1, size(Y, 2));
% Ws1 = zeros(cv.NumTestSets, numel(lambdas), size(X, 2) + 1, size(Y, 2));
% Ws2 = zeros(cv.NumTestSets, numel(lambdas), size(X, 2) + 1, size(Y, 2));
nll1 = zeros(cv.NumTestSets, numel(lambdas), size(Y, 2));
nll2 = zeros(cv.NumTestSets, numel(lambdas), size(Y, 2));

for ii = 1:cv.NumTestSets
    trainInds = cv.training(ii); 
    XNorm = makeGLMRegressors(X, trainInds);
    XTrain = XNorm(trainInds,:);
    YTrain = Y(trainInds,:);

    testInds = cv.test(ii);
    XTest = XNorm(testInds,:);
    YTest = Y(testInds,:);
    
    [Ws1(ii,:,:,:), Ws2(ii,:,:,:), nll1(ii,:,:), nll2(ii,:,:)] = glmTrain(XTrain, YTrain, ... 
        XTest, YTest, lambdas, fnlin, xml, cellInfo, cells);
end

end
