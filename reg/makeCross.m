function [trainInds, testInds, cv] = makeCross(posd, runNum, schemeNum)

trainTrials = 2 - schemeNum;
testTrials = 1 - trainTrials;
[trainInds, testInds] = direcSplit(posd, runNum, 1, 2, trainTrials, testTrials);

temp = runNum(trainInds);
cv = cvpartition(numel(temp), 'KFold', 5, 'GroupingVariables', temp);

end
