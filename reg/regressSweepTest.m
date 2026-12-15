function corrCoef = regressSweepTest(X, Y, Ws, f, psis, isFast, trainInds, testInds) 

corrCoef = complex(zeros(numel(f), 2, size(Y, 2)));

for ii = 1:numel(f)
    fprintf('Now at: %.1f Hz.\n', f(ii))
    psi = psis(ii,:).'; 
    Xf = makeComplex(X, psi, isFast);
    Yf = makeComplex(Y, psi, isFast);  
    corrCoef(ii,:,:) = modelTest(Xf, Yf, squeeze(Ws(ii,:,:)), trainInds, testInds);
end

end

%%
function Xf = makeComplex(X, psi, isFast)

Xf = convolve2(X, psi, 'same');
Xf = Xf(isFast,:);

end
