function X = makeGLMRegressors(X, trainInds, flag)

if nargin < 3
    flag = false;
end

if flag
    X = abs(X);
else
    X = [real(X), imag(X)];
end

if nargin > 1
    [~, mu, sigma] = zscore(X(trainInds,:));
    sigma0 = sigma;
    sigma0(sigma0 == 0) = 1;
    X = (X - mu) ./ sigma0;
end

X = [ones(size(X, 1), 1), X];

end
