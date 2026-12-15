function corrCoef = modelTest(X, Y, W, trainInds, testInds)

corrCoef = zeros(2, size(Y, 2));

for ii = 1:2
    testInd = testInds(:,ii);
    YTe = Y(testInd,:);
    temp = makeRegressors(X, trainInds);
    XTe = temp(testInd,:);
    corrCoef(ii,:) = complexCorr(YTe, XTe * W);
end

end
