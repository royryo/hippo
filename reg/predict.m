function [mse, corrCoef, rSquared] = predict(X, Y, W)

YPred = X * W;

corrCoef = diag(corr(Y, YPred)); 

mse = mean(abs(Y - YPred).^2);

mdl = sum(abs(Y - YPred).^2); 
null = sum(abs(Y - mean(Y)).^2);
rSquared = 1 - mdl ./ null;
rSquared(null == 0) = NaN;

end
