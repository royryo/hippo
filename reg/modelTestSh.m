function [corrCoef1, corrCoef2] = modelTestSh(X, Y, W1, W2, testInds, xml, cellInfo, cells)

corrCoef1 = zeros(size(testInds, 2), size(Y, 2));
corrCoef2 = zeros(size(testInds, 2), size(Y, 2));

for ii = 1:size(testInds, 2)
    testInd = testInds(:,ii);

    YTest = Y(testInd,:);
    XTest = X(testInd,:);

    for jj = unique(cellInfo.shank(cells)).'
        channels = ismember(1:size(X, 2), xml.AnatGrps(jj).Channels + 1);
        cellInds = cellInfo.shank(cells) == jj;
    
        corrCoef1(ii,cellInds) = complexCorr(YTest(:,cellInds), ...
            XTest(:,channels) * W1(channels,cellInds));
        corrCoef2(ii,cellInds) = complexCorr(YTest(:,cellInds), ...
            XTest(:,~channels) * W2(~channels,cellInds));
    end
end

end
