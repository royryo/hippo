function [W, mse, corrCoef, rSquared, mus, sigmas] = modelTrain(X, Y, lambdas, cv)

nPredictors= size(X, 2);
nResponses = size(Y, 2);

nLambdas = numel(lambdas);
nFolds = cv.NumTestSets;

W = zeros(nFolds, nLambdas, nPredictors, nResponses);
mse = zeros(nFolds, nLambdas, nResponses);
corrCoef = zeros(nFolds, nLambdas, nResponses);
rSquared = zeros(nFolds, nLambdas, nResponses);

mus = zeros(nFolds, 2 * nPredictors);
sigmas = zeros(nFolds, 2 * nPredictors);

I = eye(nPredictors);

for ii = 1:nFolds
    trainInds = cv.training(ii);
    testInds = cv.test(ii);

    [XTrain, mu, sigma] = makeRegressors(X(trainInds,:));
    mus(ii,:) = mu;
    sigmas(ii,:) = sigma;
    XTest = makeRegressors(X(testInds,:), mu, sigma);

    YTrain = Y(trainInds,:);
    YTest = Y(testInds,:);

    XX = XTrain' * XTrain;
    XY = XTrain' * YTrain;

    for jj = 1:nLambdas
        w = estimate(XX, XY, lambdas(jj), I);
        W(ii,jj,:,:) = w;
        [mse(ii,jj,:), corrCoef(ii,jj,:), rSquared(ii,jj,:)] = ... 
            predict(XTest, YTest, w);
    end
end

end
