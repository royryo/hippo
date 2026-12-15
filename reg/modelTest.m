function [mse, corrCoef, rSquared] = modelTest(X, Y, W, testInds, mus, sigmas)

[nFolds, nLambdas, ~, nResponses] = size(W);

nDrctn = size(testInds, 2);

mse = zeros(nDrctn, nFolds, nLambdas, nResponses);
corrCoef = zeros(nDrctn, nFolds, nLambdas, nResponses);
rSquared = zeros(nDrctn, nFolds, nLambdas, nResponses);

for ii = 1:nDrctn
    testInd = testInds(:,ii);
    XTest = X(testInd,:);
    YTest = Y(testInd,:);
    for jj = 1:nFolds
        XNorm = makeRegerssors(XTest, mus(jj,:), sigmas(jj,:));
        for kk = 1:nLambdas
            [mse(ii,jj,kk,:), corrCoef(ii,jj,kk,:), rSquared(ii,jj,kk,:)] = ...
                predict(XNorm, YTest, squeeze(W(jj,kk,:,:)));
        end
    end
end

end
