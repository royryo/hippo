% function [Ws, MSE] = modelCV(X, Y, lambdas, cv) 
function [Ws, MSE] = modelCV(X, Y, lambdas, cv, fc)

% Ws = complex(zeros(cv.NumTestSets, numel(lambdas), size(X, 2) * 8, size(Y, 2)));
Ws = complex(zeros(cv.NumTestSets, numel(lambdas), size(X, 2), size(Y, 2)));
MSE = zeros(cv.NumTestSets, numel(lambdas), size(Y, 2));

for ii = 1:cv.NumTestSets
    trainInds = cv.training(ii); 
    % XNorm = makeRegressors(X, trainInds, fc);
    XNorm = makeRegressors(X, trainInds);
    XTrain = XNorm(trainInds,:);
    YTrain = Y(trainInds,:);

    testInds = cv.test(ii);
    XTest = XNorm(testInds,:);
    YTest = Y(testInds,:);
    
    [Ws(ii,:,:,:), MSE(ii,:,:)] = modelTrain(XTrain, YTrain, XTest, YTest, lambdas);
end

end
