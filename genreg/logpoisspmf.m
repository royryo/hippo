function y = logpoisspmf(x, lambda)

lambda = max(lambda, realmin);
y = x .* log(lambda) - lambda - gammaln(x + 1);   

end
