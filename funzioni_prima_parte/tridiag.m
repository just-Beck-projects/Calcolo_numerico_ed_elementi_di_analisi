function A = tridiag(x,n)
% creazione matrice tridiagonale
% 
% input
% x     vettore dei valori sulla diagonale
%       (vettore di dim 3x1)
% n     dimensioni del sistema
% 
%output
% A     matrice tridiagonale

    A = (x(1)*diag(ones(n-1,1), -1)) ...
        + (x(2)*diag(ones(n,1))) ...
        + (x(3)*diag(ones(n-1,1), 1));
end