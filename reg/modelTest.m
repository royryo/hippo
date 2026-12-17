function corrCoef = modelTest(X, Y, W, testInds)

corrCoef = zeros(size(testInds, 2), size(Y, 2));

for ii = 1:size(testInds, 2)
    testInd = testInds(:,ii);

    YTest = Y(testInd,:);
    XTest = X(testInd,:);
    
    YPred = XTest * W;
    corrCoef(ii,:) = complexCorr(YTest, YPred);
end

end
