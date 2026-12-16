function [U, S, V] = svdecon(X)

XtX = X' * X; 
[V, D] = eig(XtX);
[e, I] = sort(abs(diag(D)), 'descend');

V = V(:,I);    
S = diag(sqrt(e));
U = X * (V / S);

end
