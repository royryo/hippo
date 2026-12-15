function corrCoef = complexCorr(X, Y)

A = X - mean(X);
B = Y - mean(Y);

temp = sum(abs(A).^2);

corrCoef = abs(sum(conj(A) .* B)) ./ sqrt(temp .* sum(abs(B).^2));

end
