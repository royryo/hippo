function [info, cohere] = glmTest(X, Y, W, fnlin, testInds, mu0, psis)

info = zeros(size(testInds, 2), size(Y, 2));
cohere = complex(zeros(size(testInds, 2), size(psis, 1), size(Y, 2)));

for ii = 1:size(testInds, 2)
    testInd = testInds(:,ii);

    YTest = Y(testInd,:);
    XTest = X(testInd,:);
    
    YPred = fnlin(XTest * W);

    mdl = sum(logpoisspmf(YTest, YPred));
    null = sum(logpoisspmf(YTest, mu0));

    info(ii,:) = (mdl - null) / size(YTest, 1) / log(2);

    cohere(ii,:,:) = convCohere(psis, YPred, YTest);
end

end

%%
function cohere = convCohere(psis, YPred, YTest)

cohere = complex(zeros(size(psis, 1), size(YTest, 2)));

for ii = 1:size(psis, 1)
    psi = psis(ii,:).';
    WPred = convolve2(YPred, psi, 'same');
    WTest = convolve2(YTest, psi, 'same');
    cohere(ii,:) = complexCorr(WPred, WTest);
end

end
