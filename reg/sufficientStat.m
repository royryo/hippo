function [XtX, XtY] = sufficientStat(X, Y)

XtX = (X' * X) / size(X, 1);
XtY = (X' * Y) / size(X, 1);

end
