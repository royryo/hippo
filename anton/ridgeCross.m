function [cc,mse,kern,yEst] = ridgeCross(y,x,numCross,ridges,shuffle) % bootstrap, stats
% cross-validated ridge regression. If you bootstrap, no cross-validation performed, use numCross = 1
% inputs
% y = the dependent variable, T x Ny matrix (complex-valued ok)
% X = the independent variable, T x Nx
% numCross = number of cross validation folds, 5 is good
% ridges = a vector of lambdas of length L, e.g. 10.^[-5:0]
% shuffle = whether to shuffle the data - dont shuffle for LFPs
% outputs
% cc = correlation coefficients, will be Ny x L
% mse = mean squared errors, will be Ny x L
% kern = the learned weights, will be Nx x Ny x L
% yEst = estimated dependent variable, T x Ny x L
samples = size(x,1);
if shuffle == 1
    scramble = randperm(size(x,1));
    x = x(scramble,:);y = y(scramble,:);
end
n = any(isnan([y x]),2);
cc = zeros(numCross,numel(ridges),size(y,2));mse = cc;
kern = zeros(numCross,numel(ridges),size(x,2),size(y,2));
yEst =  zeros(numel(ridges),size(y,1),size(y,2));
for i = 1:numCross
    if shuffle == 2
        testInds = find(rand(samples,1) < 1/3);
    else
        testInds = max(1,ceil([(i-1) i]/numCross*samples));
        testInds = testInds(1):testInds(2);
    end
    trainInds = setdiff(1:samples,testInds);
    if sum(~n) ~= 0
        trainInds(n(trainInds)) = [];
        testInds(n(testInds)) = [];
    end
    if numCross == 1 trainInds = testInds; end
    xTest = x(testInds,:);
    xTrain = x(trainInds,:);
    yTest = y(testInds,:);
    yTrain = y(trainInds,:);
    xCov = xTrain'*xTrain;
    for j = 1:numel(ridges)
        kern(i,j,:,:) = conj(xCov + ridges(j)*diag(max(1,diag(xCov))))\(yTrain'*xTrain).';
        % if exist('useKern','var')
        %   yEst = xTest*useKern';
        if size(y,2) == 1
            yEst(j,testInds,:) = xTest*squeeze(kern(i,j,:,:));
        elseif size(x,2) == 1
            yEst(j,testInds,:) = xTest*squeeze(kern(i,j,:,:))';
        else
            yEst(j,testInds,:) = xTest*conj(squeeze(kern(i,j,:,:)));
        end
        temp = squeeze(yEst(j,testInds,:));
        %%
        if size(temp,1) == 1
            temp = temp.';
        end
        cc(i,j,:) = diag(corr(yTest,temp));
        mse(i,j,:) = mean(abs(yTest-temp).^2); % /max(.001,var(yTest(:)));
    end
end
kern = squeeze(mean(kern,1));
cc = squeeze(mean(cc,1));
mse = squeeze(mean(mse,1));
%cc = squeeze(mean(cc,1));
%mse = squeeze(mean(mse,1));
% if exist('bootStrap','var')
%     xCov = x'*x;
%     x = (xCov + ridge*diag(diag(xCov)))\x';
%     %vy = max(.001,var(y));
%     ys = zeros(bootStrap,numel(y));
%     for i = 1:bootStrap
%         scramble = randperm(numel(y));
%         ys(i,:) = y(scramble);
%     end
%     kernB = ys*x';
%     yEst = kernB*x;
%     ys = zscore(ys);
%     ccB = mean(ys.*zscore(yEst),2);
%     mseB = mean((ys-yEst).^2,2);
%     stats.kernL = squeeze(prctile(kernB,2.5))';
%     stats.kernH = squeeze(prctile(kernB,97.5))';
%     stats.ccL = prctile(ccB,2.5);
%     stats.ccH = prctile(ccB,97.5);
%     stats.mseL = prctile(mseB,2.5);
%     stats.mseH = prctile(mseB,97.5);
% end