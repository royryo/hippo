function [thinned, randPyr] = intThinner(sp, sigma, sweeps, fs, cellInfo, cells)

pyr = find(cellInfo.type(cells) == 1);
int = find(cellInfo.type(cells) == 2);

randPyr = pyr(randi(numel(pyr), numel(int), 1));

sigma = (sigma * fs) / 1000;
x = -ceil(3 * sigma):ceil(3 * sigma);
g = exp(-x.^2 / (2 * sigma^2));
g = g / sum(g);

thinned = zeros(size(sp, 1), numel(int), numel(sweeps));

for ii = 1:numel(int)
    smPyr = conv(sp(:,randPyr(ii)), g, 'same');
    smInt = conv(sp(:,int(ii)), g, 'same');
    ratio = smPyr ./ (eps + smInt); 

    u = rand(size(sp, 1), 1);
    for jj = 1:numel(sweeps)
        prob = min(1, ratio);
        thinned(:,ii,jj) = sp(:,int(ii)) .* (u < prob);
    end
end

end
