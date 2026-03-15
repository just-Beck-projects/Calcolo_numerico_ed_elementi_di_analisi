% creazione sistema esercizi parte 1

%% Traccia del tipo: A=[matrice] e b = vettore di 1

clear
clc

% creo la matrice A
n = 100;
A = pentadiag([1 -16 30 -16 1],n);

%definisco il vettore dei termini noti
b = ones(n,1);

%% Traccia del tipo. A=[matrice] e b TALE CHE x = 1

clear
clc

% creo la matrice A
n = 300;
A = pentadiag([1 -2 6 -2 1],n);

%definisco soluzione esatta e ricavo b
x_ex = ones(n,1);
b = A * x_ex;

%% Script di tridiag (da incollare se la matrice è tridiagonale)

function A = tridiag(x,n)
% creazione matrice tridiagonale
% 
% input
% x = vettore dei valori sulla diagonale
% vettore di dim 3x1
% n = dimensioni del sistema
% 
%output
% A = matrice tridiagonale

    A = (x(1)*diag(ones(n-1,1), -1)) + (x(2)*diag(ones(n,1))) ...
    + (x(3)*diag(ones(n-1,1), 1));
end

%% Script di pentadiag (da incollare se la matrice è pentadiagonale)

function A = pentadiag(x,n)
% creazione matrice pentadiagonale
% 
% input
% x = vettore dei valori sulla diagonale
% vettore di dim 5x1
% n = dimensioni del sistema
% 
%output
% A = matrice pentadiagonale

    A = (x(1)*diag(ones(n-2,1), -2)) + (x(2)*diag(ones(n-1,1), -1)) + (x(3)*diag(ones(n,1))) ...
    + (x(4)*diag(ones(n-1,1), 1)) + (x(5)*diag(ones(n-2,1), 2));
end