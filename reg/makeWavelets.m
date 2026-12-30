function [f, psis] = makeWavelets(fs, voices)

if ~exist('voices' ,'var')
    voices = 2;
end

fb = cwtfilterbank('SamplingFrequency', fs, 'VoicesPerOctave', voices, ...
    'FrequencyLimits', [2 fs*0.5], 'Wavelet', 'amor'); 
f = centerFrequencies(fb);
psis = wavelets(fb);

end
