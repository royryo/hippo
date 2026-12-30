function [L, dL, H] = binomial(w, X, y, fnlin)

eta = X * w;

if nargout > 2
    [f, df, ddf] = fnlin(eta); 
else
    [f, df] = fnlin(eta);
end

L = -y' * eta + sum(f);
dL = X' * (df - y);

if nargout > 2
    H = X' * bsxfun(@times, X, ddf);
end

end
