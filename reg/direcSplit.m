function [numCross, trainInds, testInds] = direcSplit(pos, trialNum)

numCross = 2;
runDirec = (pos > 1) + 1;

modTrials = mod(trialNum, numCross);

trainInds = trialNum ~= 1 & modTrials == 1 & runDirec == 1;

testInds = false(size(pos, 1), numCross);
for i = 1:numCross
    testInds(:,i) = trialNum ~= 1 & modTrials == 0 & runDirec == i;
end

end
