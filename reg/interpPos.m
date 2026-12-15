function [posa, posd, fast, w] = interpPos(posa, posd, fast, w, lfpSamp)

t0 = 1:size(posa, 1);
t1 = linspace(1, size(posa, 1), lfpSamp);

fast = interp1(t0, double(fast), t1, 'nearest');
fast = logical(round(fast))';

posd = interp1(t0, posd, t1, 'nearest')';

posa = interp1(t0, posa(:,1), t1, 'nearest')';

w = double(w);
w = interp1(t0, w, t1, 'nearest');
w = max(1, min(max(w), round(w)))';

end
