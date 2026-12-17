function W = estimate(XtX, XtY, lambda)
    
I = eye(size(XtX, 1));
W = (XtX + lambda * I) \ XtY;

end
