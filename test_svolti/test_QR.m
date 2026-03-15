%% test sistemi - fattorizzazione QR 
% nota = metodo delle iterazioni qr per spettro matrice
% è nel file "test_autovalori"

%% applicabilità QR

%% applicazione QR

% Q matrice ortogonale; R matrice triu (-> R' = matrice tril)

% sistema quadrato con Q fornita
% dato che A = Q*R -> R = Q\A
% y = Q'*b;
% x = bksub(R,y);

% bksub non funziona se ci sono parametri
% in tal caso, y si definisce allo stesso modo
% e x si calcola come
% x = R\y;

%% itinere 21 - risoluzione sistema - A quadrata
% (metodo diverso se A rettangolare)
clear
clc

A = [0 3 -1; 0 0 2; 7 -1 2];
b = [1 4 5]';
Q = [0 1 0; 0 0 1; 1 0 0];

% [~,R] = qr(A); -> non si applica direttamente perchè Q è assegnata
R = Q\A;         %perchè A = Q*R -> R = Q_inv*A = Q\A
y = Q'*b;
x = bksub(R,y);

R(3,3)           % 2 = ok
y(1,1)           % 5 = ok
x(1,1)           % 0.2857 = ok

%% itinere 23 - QR ridotta con parametro 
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