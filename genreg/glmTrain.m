function [Ws, nll] = glmTrain(XTrain, YTrain, XTest, YTest, lambdas, fnlin)

Ws = zeros(numel(lambdas), size(XTrain, 2), size(YTrain, 2));
nll = zeros(numel(lambdas), size(YTrain, 2));

for ii = 1:size(YTrain, 2)
    W = estimate(XTrain, YTrain(:,ii), lambdas, fnlin, 'quasi-newton', 'poisson');
    Ws(:,:,ii) = W;

    yPred = fnlin(XTest * W.');

    nll(:,ii) = -mean(logpoisspmf(YTest(:,ii), yPred)).';
end

end
