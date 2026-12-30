function [Ws, MSE] = modelTrain(XTrain, YTrain, XTest, YTest, lambdas)

[XtX, XtY] = sufficientStat(XTrain, YTrain);

Ws = complex(zeros(numel(lambdas), size(XTrain, 2), size(YTrain, 2)));
MSE = zeros(numel(lambdas), size(YTrain, 2));

for ii = 1:numel(lambdas)
    W = estimate(XtX, XtY, lambdas(ii));
    Ws(ii,:,:) = W;
    MSE(ii,:) = mean(abs(YTest - (XTest * W)).^2);
end

end
