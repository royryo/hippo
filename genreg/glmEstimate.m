function W = glmEstimate(X, y, lambdas, fnlin, XtX, Xty)

I = eye(size(X, 2));
I(1,1) = 0;

opts = optimoptions('fminunc', 'algorithm', 'quasi-newton', ...
    'specifyobjectivegradient', true, 'display', 'off');

nlfun = @(w) poisson(w, X, y, fnlin);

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
