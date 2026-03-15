%% test sistemi - GS

%% itinere 21 - convergenza con parametro
clear
clc

gamma = 0;                   % inizializzata solo per parccio, poi è un parametro
y = sym('gamma');            % ora dove scrivo y matlab inserisce il parametro gamma
A = [5 -1 -1; 0 4 -2; 0 y 3];
n = 3;
% Calcolo il raggio spettrale per il metodo di gauss seidel
T = tril(A);                        %precondizionatore metodo gauss seidel
Bgs = eye(n) - T\A;                 %matrice di iterazione
rho_gs = max(abs(eig(Bgs)));        %raggio spettrale della matrice di iterazione
rho_gs
% rho_gs = max([0, abs(gamma)/6], [], 2, 'omitnan', ~in(gamma, 'real'))
% dal raggio spettrale deduco il valore dell'autovalore massimo
%  devo imporre (abs(gamma)/6)<1 -> si fa a mano -> -6<gamma<6