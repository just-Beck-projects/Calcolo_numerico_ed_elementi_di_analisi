%% test autovalori e autovettori

% qr approssima autovalori di A
% si usa funzione qrbasic
% D = qrbasic(A,tol,nmax)
% D -> Vettore colonna (n x 1) contenente gli n autovalori approssimati

%% itinere 21 - applicabilità QR con parametro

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

%% itinere 2022 - autovalore di modulo massimo con parametro
% richiede 1 iterazione metodo potenze
clear
clc

gamma = 0;
z = sym('gamma');

A = [3 3; z 1];
x0 = [0 1]';
% nmax = 2;
% tol = 1e-6;     %default
% [lambda,x,iter] = eigpower(A,tol,nmax,x0);

% iterazione 0 del metodo
y = x0/norm(x0); % y0
lambda = y'*A*y; % lambda0

% 1 sola iterazione = prendo testo senza while
x = A*y;
   y= x/norm(x);
   lambdanew = y'*A*y;
   err = abs(lambdanew - lambda);
   lambda = lambdanew;
lambda
% non va (???)

%% itinere 22 - trovare lo shift

clear
clc

n = 100;
A = tridiag([-1 2 -1],n);
% lambda_j = 2 + 2*cos((pi*j)/(n+1));     %espressione generale
j = 47;                                 %qui serve aut. n. 47
l = 2 + 2*cos((pi*j)/(n+1));
s = shiftfinder(A,l)
% 2.186336 < s < 2.248167  &  s ~= 2.217304e+00
% (shiftfinder funziona bene)

%% itinere 23 - trovare lo shift

clear
clc

A = [4 -1 0 0 0;...
    1 4 0 0 0; ...
    0 -1 3 0 0; ...
    0 0 1 6 0; ...
    0 0 0 9 -1];

l = 3;
s = shiftfinder(A,l)
% 1.000000 < s < 4.000000  &  s ~= 3 
% giusto