function [XtX, XtY, I] = suffStat(X, Y)

XtX = (X' * X) / size(X, 1);
XtY = (X' * Y) / size(X, 1);

I = eye(size(X, 2));

end
