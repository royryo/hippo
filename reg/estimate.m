function W = estimate(XX, XY, lambda, I)

W = (XX + lambda * I) \ XY;

end
