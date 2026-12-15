function [Ws, MSE] = modelCV(X, Y, lambdas, cv)

Ws = zeros(cv.NumTestSets, numel(lambdas), size(X, 2), size(Y, 2));
MSE = zeros(cv.NumTestSets, numel(lambdas), size(Y, 2));

for ii = 1:cv.NumTestSets
    trainInds = cv.training(ii); 
    temp = makeRegressors(X, trainInds);
    XTr = temp(trainInds,:);
    YTr = Y(trainInds,:);

    testInds = cv.test(ii);
    XTe = temp(testInds,:);
    YTe = Y(testInds,:);
    
    [Ws(ii,:,:,:), MSE(ii,:,:)] = modelTrain(XTr, YTr, XTe, YTe, lambdas);
end

end
