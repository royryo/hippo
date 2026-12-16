function [Ws, nll] = glmCV(X, Y, lambdas, fnlin, cv, flag)

Ws = zeros(cv.NumTestSets, numel(lambdas), size(X, 2) * 2 + 1, size(Y, 2));
nll = zeros(cv.NumTestSets, numel(lambdas), size(Y, 2));

for ii = 1:cv.NumTestSets
    trainInds = cv.training(ii); 
    XNorm = makeGLMRegressors(X, trainInds, flag);
    XTrain = XNorm(trainInds,:);
    YTrain = Y(trainInds,:);

    testInds = cv.test(ii);
    XTest = XNorm(testInds,:);
    YTest = Y(testInds,:);
    
    [Ws(ii,:,:,:), nll(ii,:,:)] = glmTrain(XTrain, YTrain, XTest, YTest, lambdas, fnlin);
end

end
