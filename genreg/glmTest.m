function [info1, info2, cohere1, cohere2] = glmTest(X, Y, W1, W2, fnlin, testInds, mu0, psis)

info1 = zeros(size(testInds, 2), size(Y, 2));
info2 = zeros(size(testInds, 2), size(Y, 2));
cohere1 = complex(zeros(size(testInds, 2), size(psis, 1), size(Y, 2)));
cohere2 = complex(zeros(size(testInds, 2), size(psis, 1), size(Y, 2)));

for ii = 1:size(testInds, 2)
    testInd = testInds(:,ii);

    YTest = Y(testInd,:);
    XTest = X(testInd,:);
    
    [info1(ii,:), cohere1(ii,:,:)] = wrapper(XTest, YTest, W1, fnlin, mu0, psis);

    [info2(ii,:), cohere2(ii,:,:)] = wrapper(XTest, YTest, W2, fnlin, mu0, psis);
end

end


%%
function [info, cohere] = wrapper(X, Y, W, fnlin, mu, psis)

YPred = fnlin(X * W);

mdl = sum(logpoisspmf(Y, YPred));
null = sum(logpoisspmf(Y, mu));

info = (mdl - null) / size(Y, 1) / log(2);

cohere = convCohere(psis, YPred, Y);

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
