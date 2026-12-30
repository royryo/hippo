function [X, sigma] = makeGLMRegressors(X, trainInds)

X = [real(X), imag(X)];

mu = mean(X(trainInds,:));
sigma = std(X(trainInds,:), 1);

sigma(sigma == 0) = 1;

X = (X - mu) ./ sigma;

X = [ones(size(X, 1), 1), X];

end
