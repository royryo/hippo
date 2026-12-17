function [jitteredCounts, info] = gamma_peak_jitter(spikeCounts, gammaLFP, fs, fGamma, k, varargin)
%GAMMA_PEAK_JITTER Resample each spike toward a nearby real gamma maximum.
%   [Y,INFO] = GAMMA_PEAK_JITTER(S,G,FS,FGAMMA,K) accepts a vector of
%   nonnegative integer spike counts S and an already gamma-filtered LFP G
%   on the same time grid. G can be real or complex, e.g. analytic gamma PC1.
%   The real part is used for jittering; phase is not used.
%
%   K=0: original counts, exactly. K=1: each eligible spike snaps to the
%   largest real gamma sample within the allowed displacement window.
%   For 0<K<1, draw one time per original spike with probability
%     exp(-(1-K)/K * ((t-tOriginal)^2/(2*sigma^2))
%                       + K/(1-K) * real(G(t))/lfpScale).
%   Thus K is the only swept parameter. sigma defaults to 6/(2*pi*FGAMMA),
%   corresponding to the omega0=6 Morlet envelope used in the toy simulation.
%
%   Name/value options:
%     'LFPScale'     Fixed positive scale, usually std(real(G(trainingMask))).
%                    Default: SD across finite, valid samples. For calibration,
%                    calculate this once on training data and reuse it.
%     'SigmaSeconds' Fixed base Gaussian SD. Default: 6/(2*pi*FGAMMA).
%     'MaxDisplacementSeconds' Maximum absolute displacement. Default: 0.2,
%                    allowing up to 200 ms in either direction. The Gaussian
%                    determines the window shape; no cycle boundary is used.
%     'ValidMask'    Logical vector of eligible samples. Default: all samples.
%                    False samples and nonfinite G split the data into separate
%                    segments; jitter cannot cross these gaps.
%     'UseGamma'     true (default), or false for the matched Gaussian-only
%                    control. Its K=1 endpoint is uniform within the window.
%     'Seed'         Optional RNG seed. The caller's RNG state is restored.
%
%   Windows are clipped to recording edges and the same contiguous valid
%   segment as the original spike. Spikes at invalid samples stay unchanged
%   and have INFO.eligible=false. No spike is dropped. Coincident sampled
%   spikes accumulate as counts; Y is NOT converted to a binary spike train.
%   There is no refractory constraint. No additional LFP filtering or PCA is
%   performed. This is count-preserving jitter, not Poisson rate resampling.
%   This function requires only base MATLAB.
%
%   INFO.originalSamples and INFO.jitteredSamples contain one entry per event,
%   in original-event order (the latter need not be sorted). INFO.peakSamples
%   is the window maximum (possibly at a cutoff boundary), or NaN for
%   ineligible events. Event times are (sample-1)/FS seconds.
%
%   Call separately for train/validation/test or put false samples between
%   partitions. Do not concatenate disconnected trials without a gap.

    validateattributes(spikeCounts, {'numeric','logical'}, ...
        {'vector','real','finite','nonnegative'}, mfilename, 'spikeCounts');
    validateattributes(gammaLFP, {'numeric'}, {'vector'}, mfilename, 'gammaLFP');
    validateattributes(fs, {'numeric'}, {'scalar','real','finite','positive'}, mfilename, 'fs');
    validateattributes(fGamma, {'numeric'}, {'scalar','real','finite','positive','<',fs/2}, mfilename, 'fGamma');
    validateattributes(k, {'numeric'}, {'scalar','real','finite','>=',0,'<=',1}, mfilename, 'k');
    counts = double(spikeCounts(:));
    if any(counts ~= fix(counts))
        error('gamma_peak_jitter:NonintegerCounts', 'spikeCounts must contain integer counts.');
    end
    g = double(gammaLFP(:));
    nSamples = numel(counts);
    if numel(g) ~= nSamples
        error('gamma_peak_jitter:LengthMismatch', 'Spike counts and filtered LFP must have equal lengths.');
    end

    parser = inputParser;
    addParameter(parser, 'LFPScale', [], @(v) isempty(v) || ...
        (isnumeric(v) && isscalar(v) && isreal(v) && isfinite(v) && v>0));
    addParameter(parser, 'SigmaSeconds', 6/(2*pi*fGamma), @(v) ...
        isnumeric(v) && isscalar(v) && isreal(v) && isfinite(v) && v>0);
    addParameter(parser, 'MaxDisplacementSeconds', 0.2, @(v) ...
        isnumeric(v) && isscalar(v) && isreal(v) && isfinite(v) && v>0);
    addParameter(parser, 'ValidMask', true(nSamples,1), @(v) ...
        islogical(v) && isvector(v) && numel(v)==nSamples);
    addParameter(parser, 'UseGamma', true, @(v) islogical(v) && isscalar(v));
    addParameter(parser, 'Seed', [], @(v) isempty(v) || ...
        (isnumeric(v) && isscalar(v) && isreal(v) && isfinite(v) && ...
        v>=0 && v==fix(v) && v<=2^32-1));
    parse(parser, varargin{:});
    opts = parser.Results;
    valid = opts.ValidMask(:) & isfinite(real(g)) & isfinite(imag(g));

    if ~isempty(opts.Seed)
        oldRng = rng;
        restoreRng = onCleanup(@() rng(oldRng)); %#ok<NASGU>
        rng(opts.Seed, 'twister');
    end

    original = repelem(find(counts>0), counts(counts>0));
    original = original(:); % repelem of a single occupied sample can return a row
    moved = original;
    eligible = false(size(original));
    peakSamples = nan(size(original));
    windowStartSamples = nan(size(original));
    windowEndSamples = nan(size(original));
    scale = opts.LFPScale;
    if isempty(scale)
        scale = std(real(g(valid)));
    end
    if isempty(scale) || ~isfinite(scale) || scale<=0
        % With no usable scale, retain all spikes and flag them ineligible.
        scale = NaN;
    end
    z = real(g)/scale;
    changes = diff([false; valid; false]);
    segmentStarts = find(changes==1);
    segmentEnds = find(changes==-1)-1;
    radiusSamples = floor(opts.MaxDisplacementSeconds*fs);

    if isfinite(scale)
        for seg = 1:numel(segmentStarts)
            first = segmentStarts(seg);
            last = segmentEnds(seg);
            eventIDs = find(original>=first & original<=last);
            for q = 1:numel(eventIDs)
                event = eventIDs(q);
                left = max(first,original(event)-radiusSamples);
                right = min(last,original(event)+radiusSamples);
                candidates = (left:right)';
                windowStartSamples(event) = left;
                windowEndSamples(event) = right;
                gammaScore = z(candidates);
                [~, peak] = max(gammaScore);
                peakSamples(event) = candidates(peak);
                eligible(event) = true;
                if k==0
                    continue
                elseif k==1 && opts.UseGamma
                    moved(event) = candidates(peak);
                    continue
                end
                distancePenalty = ((candidates-original(event))/fs).^2 / (2*opts.SigmaSeconds^2);
                if k==1
                    % Gaussian-only control: its fully broad endpoint.
                    logWeights = zeros(size(candidates));
                else
                    logWeights = -(1-k)/k * distancePenalty;
                    if opts.UseGamma
                        % Center before exponentiation; this changes no probabilities.
                        gammaScore = gammaScore-max(gammaScore);
                        logWeights = logWeights + k/(1-k)*gammaScore;
                    end
                end
                logWeights = logWeights-max(logWeights);
                weights = exp(logWeights);
                cdf = cumsum(weights/sum(weights));
                cdf(end) = 1; % protect inverse-CDF sampling against rounding
                selected = find(cdf>=rand, 1, 'first');
                moved(event) = candidates(selected);
            end
        end
    end

    if isempty(moved)
        out = zeros(nSamples,1);
    else
        out = accumarray(moved, 1, [nSamples,1]);
    end
    assert(sum(out)==sum(counts), 'Spike count was not preserved.');
    jitteredCounts = reshape(out, size(spikeCounts));
    info = struct('k',k, 'sigmaSeconds',opts.SigmaSeconds, 'lfpScale',scale, ...
        'maxDisplacementSeconds',opts.MaxDisplacementSeconds, ...
        'originalSamples',original, 'jitteredSamples',moved, 'eligible',eligible, ...
        'windowStartSamples',windowStartSamples, 'windowEndSamples',windowEndSamples, ...
        'peakSamples',peakSamples, 'displacementMs',(moved-original)/fs*1000, ...
        'nSpikes',numel(original), 'nEligible',nnz(eligible), ...
        'nIneligible',nnz(~eligible), ...
        'nCoincidentEvents',sum(max(out-1,0)), 'useGamma',opts.UseGamma);
end
