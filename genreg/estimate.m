function W = estimate(X, y, lambdas, fnlin, algorithm, distribution)

I = eye(size(X, 2));
I(1,1) = 0;

switch algorithm 
    case 'quasi-newton'
        opts = optimoptions('fminunc','algorithm','quasi-newton', ...
            'specifyobjectivegradient',true,'display','off');
    case 'trust-region'
        opts = optimoptions('fminunc','algorithm','trust-region', ...
            'specifyobjectivegradient',true,'hessianfcn','objective','display','off');
end

switch distribution
    case 'poisson'
        nlfun = @(w) poisson(w, X, y, fnlin);
    case 'binomial'
        nlfun = @(w) binomial(w, X, y, fnlin);
end

XtX = (X' * X) / size(X, 1);
Xty = (X' * y) / size(X, 1);

W = zeros(numel(lambdas), size(X, 2));

w0 = (XtX + lambdas(end) * I) \ Xty;

for ii = numel(lambdas):-1:1
    Cinv = lambdas(ii) * I;
    fmfunc = @(w) posterior(w, nlfun, Cinv);

    w = fminunc(fmfunc, w0, opts);
    W(ii,:) = w.';
    w0 = w;
end

end

%%
function [L, dL, H] = posterior(w, nlfun, Cinv)

if nargout > 2
    [L, dL, H] = nlfun(w);
    H = H + Cinv;
else
    [L, dL] = nlfun(w);
end

Cinvw = Cinv * w;
L = L + 0.5 * (w' * Cinvw);
dL = dL + Cinvw; 

end

%%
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

%%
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
