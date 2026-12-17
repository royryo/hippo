%%
clear
close all

rng(47);

%%
file = 'ec014.468';
xml = LoadPar([file '.xml']);
dSamp = 1;

fs = xml.lfpSampleRate / dSamp; 

load('KenjiData.mat','Beh')
T = str2double(Beh{strcmp(file, Beh(:,4)), 7});
lfpSamp = floor(fs * T);

%%
lfps = hipFieldPotentials(file, dSamp);
X = lfps(:,1:96);

%%
bin = 1000 / fs;
[spikes, cellInfo] = hipSpikes(file, bin); 

cells = find((cellInfo.type == 1 | cellInfo.type == 2) & cellInfo.shank <= 8);
numCells = numel(cells);
Y = spikes(cells,:)';

%%
pos = importdata([file '.whl']);

thresh = 0.1;
[~, posd, isFast, runNum] = fixPos(pos, thresh);
[~, posd1, isFast1, runNum1] = interpPos(pos, posd, isFast, runNum, lfpSamp);

%%
[f, psis] = makeWavelets(fs);

%%
xml.AnatGrps = xml.AnatGrps(1:8);
lambdas = logspace(-5, 5, 11);
for ii = 1:2
    tic
    [Ws, WGood, MSE, corrCoef] = regressSweepMatchedSampled(X, Y, lambdas, psis, posd1, runNum1, isFast1, ii, xml, cellInfo, cells);
    toc
    save([file '-' num2str(ii) '-MatchSampled.mat'], 'f', 'Ws', 'WGood', 'MSE', 'corrCoef', 'cellInfo', 'cells', 'xml');
end

%%
LR = load([file '-1-MatchSampled.mat']);
RL = load([file '-2-MatchSampled.mat']);

%%
loc = cellInfo.shank(cells)';

shank = repmat((1:numel(xml.AnatGrps))', 1, numel(cells));
loc = repmat(loc, numel(xml.AnatGrps), 1);
logFiringRate = repmat(log(mean(Y)), numel(xml.AnatGrps), 1);
dist = shank - loc;
sameShank = double(dist == 0);

coefs = zeros(numel(f), 7);
tStats = zeros(numel(f), 7);
pValues = zeros(numel(f), 7);

for ii = 1:numel(f)
    corrCoef1 = squeeze(real(LR.corrCoef(ii,:,1,:)));
        
    tbl = table(corrCoef1(:), logFiringRate(:), shank(:), dist(:), abs(dist(:)), dist(:).^2, sameShank(:), ...
        'VariableNames', ...
        {'corrCoef', 'logFiringRate', 'shank', 'dist', 'absDist', 'dist2', 'indicator'});
    tbl = rmmissing(tbl);
    varsZ = {'logFiringRate', 'shank', 'dist', 'absDist', 'dist2'};
    tblZ = tbl;
    tblZ{:,varsZ} = zscore(tbl{:,varsZ});
    
    mdl = fitlm(tblZ, 'corrCoef ~ logFiringRate + shank + dist + absDist + dist2 + indicator');
    coefs(ii,:) = mdl.Coefficients.Estimate;
    tStats(ii,:) = mdl.Coefficients.tStat;
    pValues(ii,:) = mdl.Coefficients.pValue;
end

%%
figure
subplot(1,2,1)
plot(f, coefs, 'LineWidth', 2)
legend('Intercept', 'log(\lambda)', 'Shank', ...
    'd', '|d|', 'd^2', '1', ...
    'IconColumnWidth', 5)
xlabel('Hz')
ylabel('\beta')
xlim([f(end) f(1)])
set(gca,'XScale', 'log', 'XMinorTick', 'off', ...
    'XTick', flip(round(f(1:2:end))))

subplot(1,2,2)
plot(f, tStats, 'LineWidth', 2)
yline([-1.96 1.96], 'k:', 'LineWidth', 2)
xlabel('Hz')
ylabel('t-value')
xlim([f(end) f(1)])
set(gca, 'XScale', 'log', 'XMinorTick', 'off', ...
    'XTick', flip(round(f(1:2:end))))
