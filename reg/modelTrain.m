function [Ws, MSE] = modelTrain(XTr, YTr, XTe, YTe, lambdas)

XtX = (XTr' * XTr) / size(XTr, 1);
XtY = (XTr' * YTr) / size(XTr, 1);

I = eye(size(XTr, 2));

Ws = zeros(numel(lambdas), size(XTr, 2), size(YTr, 2));
MSE = zeros(numel(lambdas), size(YTr, 2));

for ii = 1:numel(lambdas)
    W = (XtX + lambdas(ii) * I) \ XtY;
    Ws(ii,:,:) = W;
    MSE(ii,:) = mean(abs(YTe - (XTe * W)).^2);
end

end
