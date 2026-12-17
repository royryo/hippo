function thinned = rateThinner(sp, sweeps, cells)

thinned = zeros(numel(sweeps), numel(cells), size(sp, 1));

for ii = 1:numel(sweeps)
    for jj = 1:numel(cells)
        thinned(ii,jj,:) = binornd(sp(:,cells(jj)), sweeps(ii));
    end
end

end
