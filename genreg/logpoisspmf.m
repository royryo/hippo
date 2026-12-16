function y = logpoisspmf(x, lambda)

y = x .* log(lambda) - lambda - gammaln(x + 1);   

end
