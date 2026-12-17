function [f, psis] = makeWavelets(fs)

fb = cwtfilterbank('SamplingFrequency', fs, 'VoicesPerOctave', 2, ...
    'FrequencyLimits', [2 fs*0.5], 'Wavelet', 'amor'); 
f = centerFrequencies(fb);
psis = wavelets(fb);

end
