function [f, psis] = makeWavelets(fs)

fb = cwtfilterbank('SamplingFrequency', fs, 'VoicesPerOctave', 2, ...
    'FrequencyLimits', [2 fs*0.5], 'Wavelet', 'amor'); 
f = centerFrequencies(fb);
psis = wavelets(fb);

end

% bw = 3;
% f0 = 9;
% n = 1:0.5:10.5;
% sigma = sqrt(log(2)) / (pi * bw);
% hw = ceil(5 * sigma * fs);
% t = (-hw:hw) / fs;
% g = exp(-0.5 * (t / sigma).^2);
% g = g / sum(g);
% 
% f = n * f0;
% psis = zeros(numel(f), numel(t));
% for ii = 1:numel(f)
%     psis(ii,:) = g .* exp(2i * pi * f(ii) * t);
% end
