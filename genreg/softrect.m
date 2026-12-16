function [f, df, ddf] = softrect(x)

expx = exp(x);
expx1 = expx + 1;

f = log(expx1);
df = expx ./ (expx1);
if nargout > 2
    ddf = expx ./ (expx1).^2;
end

if any(x(:) < -20)
    ix = (x(:) < -20);
    f(ix) = exp(x(ix));
    df(ix) = f(ix);
    ddf(ix) = f(ix);
end

if any(x(:) > 500)
    ix = (x(:) > 500);
    f(ix) = x(ix);
    df(ix) = 1;
    ddf(ix) = 0;
end

end
