function [trainInds, testInds] = direcSplit(pos, trialNum, ...
    dTrain, dTest, trainTrials, testTrials)

drctn = (pos > 1) + 1;

modTrials = mod(trialNum, 2);
rem = trialNum ~= 1;

trainInds = rem & drctn == dTrain & modTrials == trainTrials;
testInds(:,1) = rem & drctn == dTrain & modTrials == testTrials;
testInds(:,2) = rem & drctn == dTest & modTrials == trainTrials;

end
