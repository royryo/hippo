function corrCoef = modelTestMatchSampled(X, Y, W, testInds, xml)

corrCoef = zeros(numel(xml.AnatGrps), size(testInds, 2), size(Y, 2));

for ii = 1:size(testInds, 2)
    testInd = testInds(:,ii);

    YTest = Y(testInd,:);
    XTest = X(testInd,:);

    for jj = 1:numel(xml.AnatGrps)
        channels = xml.AnatGrps(jj).Channels + 1;

        corrCoef(jj,ii,:) = complexCorr(YTest, ...
            XTest(:,channels) * squeeze(W(jj,channels,:)));
    end
end

end
