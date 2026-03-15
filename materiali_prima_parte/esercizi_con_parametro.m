%% DEFINIZIONE PARAMETRO

gamma = 0;                   % inizializzata solo per parccio, poi è un parametro
y = sym('gamma');            % ora dove scrivo y matlab inserisce il parametro gamma
% utilizzo  in una matrice
A = [4 -1 0; -1 y 1; 0 0 1];

% oppure:
syms y;         % y funziona come parametro, senza che le sia stato assegnato un valore
% se ne possono inserire anche più di uno alla volta

%% esempio 1: con jacobi

D_inv = diag(1./diag(A));           %precondizionatore metodo Jacobi
Bj = eye(3) - D_inv*A;              %matrice di iterazione
% rho_j = max(abs(eig(Bj)));          %raggio spettrale della matrice di iterazione
% rho_j

eig(Bj)
% individuo autovalore di modulo massimo
% e lo pongo <1

% non conviene usare raggio spettrale
% rho_j = max([0, (1/abs(gamma))^(1/2)/2], [], 2, 'omitnan', ~in(gamma, 'real'))
% 

% in questo caso:
% abs((1/gamma)^(1/2)/2)<1
% cioè abs(gamma)>1/4

%% esempio 2: con gauss seidel

gamma = 0;                   % inizializzata solo per parccio, poi è un parametro
y = sym('gamma');            % ora dove scrivo y matlab inserisce il parametro gamma
% utilizzo  in una matrice
A = [7 -1 -2; -1 5 -2; 0 y 1];

% oppure:
syms y;         % y funziona come parametro, senza che le sia stato assegnato un valore
% se ne possono inserire anche più di uno alla volta

T = tril(A);                        %precondizionatore metodo gauss seidel
Bgs = eye(3) - T\A;                 %matrice di iterazione
eig(Bgs)                            %raggio spettrale della matrice di iterazione

% autovalore di modulo massimo:
% 1/35 - (16*gamma)/35
% impongo che sia <1

% NON VA PER GAUSS SEIDEL

%% GS con parametro che funziona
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

%% QR ridotta con parametro 
% matrici Q, R fornite
% soluzione x* nel senso dei minimi quadrati
% (funziona come fatt. QR di sopra, ma x si calcola con \)

clear
clc

gamma = 0;                   % inizializzata solo per parccio, poi è un parametro
z = sym('gamma');            % ora dove scrivo y matlab inserisce il parametro gamma
Q = [1/sqrt(2), 0 ; 0 , 1; 1/sqrt(2), 0];
R = [2 -z; 0 1];
% A = Q*R; -> non serve
b = [1 2 2]';
y = Q'*b;
x = R\y                    
% x = [gamma + (3*2^(1/2))/4; 2] -> giusto

%% applicabilità QR con parametro

% condizione di applicabilità -> autovalori distinti in modulo
clear
clc

gamma = 0;                   % inizializzata solo per parccio, poi è un parametro
y = sym('gamma');            % ora dove scrivo y matlab inserisce il parametro gamma
A = [3 -y 0; y 1 0; 1 2 6];

v=eig(A);
simplifyFraction(v(2,1));
simplifyFraction(v(3,1));
x=-100:0.001:100;
f1=@(x) (-(x - 1).*(x + 1)).^(1/2) + 2;
f2=@(x) 2 - (-(x - 1).*(x + 1)).^(1/2);
plot(x,f1(x));
hold on
plot(x,f2(x));
find(f1(x)==f2(x));
risp1=x(99001);
risp2=x(101001);
%risp1<g<risp2
% in questo caso, gamma tra -1 e 1 -> ok -> [magia nera, ma funziona]

