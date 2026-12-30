function [corrCoef, YPred] = modelTest(X, Y, W, testInds)

YPred = cell(size(testInds, 2), 1);
corrCoef = complex(zeros(size(testInds, 2), size(Y, 2)));

for ii = 1:size(testInds, 2)
    testInd = testInds(:,ii);

    YTest = Y(testInd,:);
    XTest = X(testInd,:);
    
    temp = XTest * W;
    YPred{ii} = temp;
    corrCoef(ii,:) = complexCorr(YTest, temp);
end

end
