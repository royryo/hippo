function pairs = renormalizationGroup(X)

numDiv = log2(size(X,2)); 

pairs = cell(0); 
pairs{1} = full(X / mean(X(X > 0))); 

Xh = X;
for i = 1:numDiv 
    Xh = coarseGraining(Xh); 
    pairs{i+1} = Xh;
end

end

%%
function B = coarseGraining(A)

B = zeros(size(A,1),floor(size(A,2)/2)); 
X = corr(A - mean(A(A > 0)));
X(logical(eye(size(X,1)))) = NaN;
idx = true(size(X,1),1);

k = 1; 

while size(idx,1) > 1
    [M,I] = max(X(:));
    if isnan(M)
        break;
    end
    [i,j] = ind2sub(size(X),I);
    tmp = A(:,i) + A(:,j); 
    B(:,k) = tmp / mean(tmp(tmp > 0));
    X(:,i) = NaN;
    X(i,:) = NaN;
    X(:,j) = NaN; 
    X(j,:) = NaN;
    idx(i) = false;
    idx(j) = false; 
    k = k + 1; 
end

end