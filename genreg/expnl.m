function [f, df, ddf] = expnl(x)

expx = exp(x);

f = expx;
df = expx;
if nargout > 2
    ddf = expx;
end

end
