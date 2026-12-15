function X = makeRegressors(X, trainInds)

m = size(X, 2);

X = [real(X), imag(X)];

if nargin > 1
    [~, mu, sigma] = zscore(X(trainInds,:));
    sigma0 = sigma;
    sigma0(sigma0 == 0) = 1;
    X = (X - mu) ./ sigma0;
end

X = complex(X(:,1:m), X(:,m+1:end));

end
