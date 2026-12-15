function [f, Ws, other, stats] = regressSweep(X, Y, lambdas, fs, pos, trialNum, fastInds, nFolds) 

nSchemes = 2;

pos = pos(fastInds);
trialNum = trialNum(fastInds);
indices = makeCross(pos, trialNum);

cv = cell(nSchemes, 1);
for ii = 1:nSchemes
    trainInds = indices{ii}.traininds;
    trainTrials = trialNum(trainInds);
    samples = numel(trainTrials);
    cv{ii}.cvpartition(samples, 'KFold', nFolds, ...
        'GroupingVariables', trainTrials);
end

voices = 2; % 10;
fl = [2 fs*0.5];
fb = cwtfilterbank('SamplingFrequency',fs,'VoicesPerOctave',voices, ...
    'FrequencyLimits',fl,'Wavelet','amor'); 
f = centerFrequencies(fb);
[psis, t] = wavelets(fb);

nFreq = numel(f);

nPredictors = size(X, 2);
nResponses = size(Y, 2);

nLambdas = numel(lambdas);

Ws = zeros(nFreq, nSchemes, nFolds, nLambdas, nPredictors, nResponses);

temp = struct('mse', [], 'corrCoef', [], 'rSquared', []);
other = repmat(temp, nFreq, nSchemes);
stats = repmat(temp, nFreq, nSchemes);

formatSpec = 'Now at: %.1f Hz.\n';

for ii = 1:nFreq
    fprintf(formatSpec, f(ii))

    psi = psis(ii,:).'; 
    Xf = convolve2(X,psi,'same');
    Yf = convolve2(Y,psi,'same');  
       
    Xf = Xf(fastInds,:);
    Yf = Yf(fastInds,:);
    
    for jj = 1:nSchemes
        trainInds = indices{jj}.trainInds;
        testInds = indices{jj}.testInds;

        [W, other(ii, jj).mse, other(ii, jj).corrCoef, other(ii, jj).rSquared, mus, sigmas] = modelTrain( ...
            Xf(trainInds,:), Yf(trainInds,:), lambdas, cv{jj});
        Ws(ii,jj,:,:,:,:) = W;

        [stats(ii, jj).mse, stats(ii, jj).corrCoef, stats(ii, jj).rSquared] = modelTest( ...
            Xf, Yf, W, testInds, mus, sigmas);
    end
end

end
