function [Ws, MSE] = regressSweepTrain(X, Y, lambdas, f, psis, isFast, trainInds, cv) 

Ws = zeros(numel(f), cv.NumTestSets, numel(lambdas), size(X, 2), size(Y, 2));
MSE = zeros(numel(f), cv.NumTestSets, numel(lambdas), size(Y, 2));

for ii = 1:numel(f)
    fprintf('Now at: %.1f Hz.\n', f(ii))
    psi = psis(ii,:).'; 
    Xf = makeComplex(X, psi, isFast);
    Yf = makeComplex(Y, psi, isFast);
    [Ws(ii,:,:,:,:), MSE(ii,:,:,:)] = modelCV(Xf(trainInds,:), Yf(trainInds,:), lambdas, cv);
end

end

%%
function Xf = makeComplex(X, psi, isFast)

Xf = convolve2(X, psi, 'same');
Xf = Xf(isFast,:);

end
