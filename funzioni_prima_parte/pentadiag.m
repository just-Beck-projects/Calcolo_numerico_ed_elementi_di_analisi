function A = pentadiag(x,n)
% creazione matrice pentadiagonale
% 
% input
% x     vettore dei valori sulla diagonale
%       (vettore di dim 5x1)
% n     dimensioni del sistema
% 
%output
% A     matrice pentadiagonale

    A = (x(1)*diag(ones(n-2,1), -2))...
        + (x(2)*diag(ones(n-1,1), -1)) ...
        + (x(3)*diag(ones(n,1))) ...
        + (x(4)*diag(ones(n-1,1), 1))...
        + (x(5)*diag(ones(n-2,1), 2));
end