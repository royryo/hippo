function Xf = makeComplex(X, psi, isFast)

Xf = convolve2(X, psi, 'same');
Xf = Xf(isFast,:);

end
