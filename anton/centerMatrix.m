function B = centerMatrix(A,i,j)
    [m,n] = size(A);
    x = ceil(m/2); 
    y = ceil(n/2); 
    A = padarray(A,[x y],NaN,'both');  
    i = i+x;
    j = j+y; 
    [m,n] = size(A); 
    B = circshift(A,[ceil(m/2)-i,ceil(n/2)-j]);
end