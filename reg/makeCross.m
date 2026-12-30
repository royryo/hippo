function [trainInds, testInds, cv] = makeCross(pos, trialNum, contextNum)

trainTrials = 2 - contextNum;
testTrials = 1 - trainTrials;
[trainInds, testInds] = direcSplit(pos, trialNum, 1, 2, trainTrials, testTrials);

temp = trialNum(trainInds);
cv = cvpartition(numel(temp), 'KFold', 5, 'GroupingVariables', temp);

end
