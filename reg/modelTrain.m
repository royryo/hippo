function [Ws, MSE] = modelTrain(XTr, YTr, XTe, YTe, lambdas)

[XtX, XtY, I] = suffStat(XTr, YTr);

Ws = zeros(numel(lambdas), size(XTr, 2), size(YTr, 2));
MSE = zeros(numel(lambdas), size(YTr, 2));

for ii = 1:numel(lambdas)
    W = (XtX + lambdas(ii) * I) \ XtY;
    Ws(ii,:,:) = W;
    MSE(ii,:) = mean(abs(YTe - (XTe * W)).^2);
end

end
