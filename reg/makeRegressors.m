% function [X, sigma] = makeRegressors(X, fs, trainInds) 
% function [B, sigma, sigmaA] = makeRegressors(X, trainInds, fc) 
function [X, sigma] = makeRegressors(X, trainInds)

mu = mean(X(trainInds,:));
sigma = std(X(trainInds,:), 1);

sigma(sigma == 0) = 1;

X = (X - mu) ./ sigma;

% Bprs.nBasis = 8; 
% Bprs.peakRange = [0, 0.2]; 
% Bprs.dt = 1 / 312.5; 
% % Bprs.logScaling = 'linear'; % 'log';
% % Bprs.logOffset = 0.02;
% Bprs.timeRange = [0 0.4];
% 
% [BB, tt] = makeRaisedCosBasis(Bprs); 
% BB = BB .* exp(1i * 2 * pi * fc * tt);
% 
% A = zeros(size(X, 1), size(X, 2), size(BB, 2));
% for ii = 1:size(BB, 2)
%     A(:,:,ii) = filter(BB(:,ii), 1, X, [], 1);
% end
% 
% A = reshape(A, size(X, 1), []);
% 
% muA = mean(A(trainInds,:),1);
% sigmaA = std(A(trainInds,:),1,1);
% sigmaA(sigmaA == 0) = 1;
% 
% B = (A - muA) ./ sigmaA;

end
