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
