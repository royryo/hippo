function [PLV, PPC] = coupl(phi, counts)

n = sum(counts);
resultant = sum(counts .* exp(1i * phi));

PLV = zeros(numel(n), 1);
PPC = zeros(numel(n), 1);

ind = n > 0;
PLV(ind) = abs(resultant(ind)) ./ n(ind);

ind = n > 1;
PPC(ind) = (abs(resultant(ind)).^2 - n(ind)) ./ (n(ind) .* (n(ind) - 1));

end
