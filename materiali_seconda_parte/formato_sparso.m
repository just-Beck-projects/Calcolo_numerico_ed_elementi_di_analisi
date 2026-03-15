clear
clc
N = 5;

A1 =sparse( 1 : N, 1 : N, 2, N, N );
% matrice nxn con 2 sulla diag principale
A2 = sparse( 2 : N, 1 : N - 1, -1, N, N );
%matrice nxn con -1 sulla sottodiag
A3 = sparse( 1 : N - 1, 2 : N, -1, N, N );
% matrice nxn con -1 sulla sopradiag
A = A1 + A2 + A3;

% sintassi:
% indice riga, indice colonna, valore, dimensioni matrice
% tutti i valori non indicati sono 0