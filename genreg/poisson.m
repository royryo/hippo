function [L, dL, H] = poisson(w, X, y, fnlin)

eta = X * w;

if nargout > 2
    [f, df, ddf] = fnlin(eta);
else
    [f, df] = fnlin(eta);
end

L = (-y' * log(f) + sum(f)) / numel(y);

r = 1 - y ./ f;
dL = X' * (r .* df) / numel(y);

if nargout > 2
    s = ddf .* r + y .* (df ./ f).^2;
    H = (bsxfun(@times, X, s)' * X) / numel(y);
end

end
