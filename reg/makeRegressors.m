function [X, mu, sigma] = makeRegressors(X, mu, sigma)

nPredictors = size(X, 2);

X = [real(X), imag(X)];

if nargin == 1
    [~, mu, sigma] = zscore(X);
    sigma(sigma == 0) = 1;
end

X = (X - mu) ./ sigma;

X = complex(X(:,1:nPredictors), X(:,nPredictors+1:end));

end
