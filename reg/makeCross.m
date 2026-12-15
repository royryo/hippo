function indices = makeCross(pos, trialNum)

drctn = (pos > 1) + 1;

nSchemes = 2;
indices = cell(nSchemes, 1);

for ii = 1:nSchemes
    trainTrials = 2 - ii;
    testTrials = 1 - trainTrials;
    [trainInds, testInds] = direcSplit(drctn, trialNum, ...
        1, 2, trainTrials, testTrials);
    
    indices{ii}.trainInds = trainInds;
    indices{ii}.testInds = testInds;
end

end

%%
function [trainInds, testInds] = direcSplit(drctn, trialNum, ...
    dTrain, dTest, trainTrials, testTrials)

modTrials = mod(trialNum, 2);

trainInds = drctn == dTrain & modTrials == trainTrials;
testInds(:,1) = drctn == dTrain & modTrials == testTrials;
testInds(:,2) = drctn == dTest;

end
