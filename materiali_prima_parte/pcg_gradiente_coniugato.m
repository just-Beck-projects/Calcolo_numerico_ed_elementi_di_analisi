%% gradiente coniugato non precondizionato, con pcg

[x,~,~,iter,~] = pcg(A,b,tol,maxit,eye(size(A)),eye(size(A)),x0);

% scrittura di default della funzione:
% [x,flag,relres,iter,resvec] = pcg(A,b,tol,maxit,M1,M2,x0);
% 
% OUTPUT
% x = soluzione
% flag = boh
% relres = residuo relativo scalare
% iter = numero iterazioni
% resvec = vettore dei residui
% 
% NOTA: si possono cambiare i nomi delle variabili
% MA è FONDAMENTALE scriverle NELL'ORDINE
% 
% INPUT
% A,b = matrice e termine noto
% tol = tolleranza
% maxit = numero massimo di iterazioni
% M1,M2 = precondizionatori - I per farlo non precondizionato
% x0 = iterata iniziale

%% script base con teoria parte di sopra
% (pcg non precondizionato)

clear
clc
n_it= [];                           %vettore per salvare il numero di iterazioni
                                    %al variare di n

for n = [10:10:100]                     %vettore n da provare
    A = tridiag([-1 2 -1], n);          %definisco A
    x0 = zeros(n,1);                    %iterata iniziale
    xv = 2*ones(n,1);
    b = A*xv;                           %vettore termini noti (da traccia)
    tol = 1e-3;                         %tolleranza
    maxit = n;                          %numero massimo di iterazioni
    [x,~,~,iter,~] = pcg(A,b,tol,maxit,eye(size(A)),eye(size(A)),x0);
    n_it= [n_it,iter];                  %vettore delle iterazioni al variare di n
end

% valori richiesti
n_it(1,1)           %iterazioni per n = 10
n_it(1,2)           %iterazioni per n = 20
n_it(1,end)         %iterazioni per n = 50

% nota sulla riga ...:
% uso la funzione pcg in modo da salvare la soluzione (x) 
% e il numero di iterazioni effettuate (quarto output di pcg = iter).
% Tra i parametri passati alla funzione, compare due volte la
% matrice identità. Ciò avviene perchè per avere il metodo non
% precondizionato, si deve porre P = I.

% commento sul numero di iterazioni:
% Il metodo del gradiente coniugato converge in al più
% n operazioni in aritmetica esatta. 
% Dunque è ragionevole porre n come numero massimo di iterazioni.
% Dal momento che l'algoritmo si arresta con una certa tolleranza
% (che ci permette di avvicinarci alla soluzione esatta, ma senza
% ottenerla), ci aspettiamo che il numero di iterazioni
% effettivo sia minore di n.
% Ciò è confermato dai valori ottenuti: 5 iterazioni per n = 10,
% 10 iterazioni per n = 20 e 50 iterazioni per n = 100.

%% gradiente coniugato precondizionato, con pcg

[x,~,~,iter,~] = pcg(A,b,tol,maxit,M1,M2,x0);

% Nota sui precondizionatori: assicurarsi che
% le dimensioni siano size(A), altrimenti non va
% 
% per un solo precondizionatore:
% usare M1 come P
% e M2 come eye(size(A))
% (non ometterlo, altrimenti non va)

% scrittura di default della funzione:
% [x,flag,relres,iter,resvec] = pcg(A,b,tol,maxit,M1,M2,x0);
% 
% OUTPUT
% x = soluzione
% flag = boh
% relres = residuo relativo scalare
% iter = numero iterazioni
% resvec = vettore dei residui
% 
% NOTA: si possono cambiare i nomi delle variabili
% MA è FONDAMENTALE scriverle NELL'ORDINE
% 
% INPUT
% A,b = matrice e termine noto
% tol = tolleranza
% maxit = numero massimo di iterazioni
% M1,M2 = precondizionatori - I per farlo non precondizionato
% x0 = iterata iniziale

%% template / script base pcg precondizionato

clear
clc

A = [9 -2 -2 -1; -2 7 -1 -1; -2 -1 7 -1; -1 -1 -1 5];
P = tridiag([-1 2 -1],4);
b = ones(4,1);
x0 = zeros(4,1);
tol= 1e-6;
maxit = 2;
x = pcg(A,b,tol,maxit,P,eye(size(A)),x0);
x

% nota su maxit: si pone uguale a n se serve soluzione esatta
% ma, se nella traccia c'è ad esempio x(2)
% e quindi serve l'iterata 2 del metodo
% si pone 2 come numero massimo di iterazioni

%% non precondizionato, con conjgrad

    clear
    clc

    n = 10;
    A = tridiag([-1 2 -1], n);
    P = pentadiag([1 -16 30 -16 1],n);
    x0 = zeros(n,1);
    xv = 2*ones(n,1);
    b = A*xv + 1e-6;
    toll = 1e-3;
    nmax = 100;
    [xk,it] = conjgrad_it(A,b,x0,nmax,toll);

    %% precondizionato, con conjgrad modificato


    clear
    clc

    A = [9 -2 -2 -1; -2 7 -1 -1; -2 -1 7 -1; -1 -1 -1 5];
    P = tridiag([-1 2 -1],4);
    b = ones(4,1);
    x0 = zeros(4,1);
    toll= 1e-6;
    % nmax = 2;
    % [xk,it] = conjgrad_precond(A,b, P, x0,nmax,toll);
    % xk(:,3)

    nmax = 4;
    [xk,it] = conjgrad_precond(A,b, P, x0,nmax,toll);
    xk(:,3)

    % nota: la riga corrisponde alla componente del vettore
    % mentre la colonna al numero dell'iterata
    % con indice incrementato di 1
    % es: xk(:,3) per avere l'intero vettore delle soluzioni all'iterata 2

%% stima errore in norma A - norma energia
%  e fattore di abbattimento

n = 300;
A = pentadiag([1 -2 6 -2 1], n);          %definisco A
xv = 1*ones(n,1);
b = A*xv;                           %vettore termini noti (da traccia)
x0 = b;                             %iterata iniziale
tol = 1e-6;                         %tolleranza
maxit = n;                          %numero massimo di iterazioni
[x,~,~,iter,~] = pcg(A,b,tol,maxit,eye(size(A)),eye(size(A)),x0);

% stimo l'errore
e_0 = xv - x;                       %differenza tra sol esatta e numerica
e_0_A = sqrt(e_0'*A*e_0);           %norma A dell'errore


%% stimo il fattore di abbattimento 
lambda_max = max(abs(eig(A)));      %autovalore massimo
lambda_min = min(abs(eig(A)));      %autovalore minimo
Kspettr = (lambda_max/lambda_min);  % condizionamento spettrale

% stimo il fattore di abbattimento
c = (sqrt(Kspettr) - 1)/(sqrt(Kspettr) +1);     %fattore di abbattimento al passo 0
k = 10;                                         %passo k
c_k = c^k;                                      %prima parte fattore di abbattimento al passo k
c_2k = c^(2*k);                                 %seconda parte fattore di abbattimento al passo k  

% formula stima errore
||e_k||(A)<= (2*c_k/1+c_2k)*||e_0||(A)
% e_0_A = sqrt(e_0'*A*e_0);
% e_k_A = sqrt(e_k'*A*e_k);

%% gradiente coniugato per sistemi - f varie

% non precondizionato, fornisce soluzione + numero iterazioni
[xk,it] = conjgrad_it(A,b,x0,nmax,toll);

% non precond, fornisce soluzione + iterazioni + direzioni di discesa
[xk,it, p_scal, p_m] = conjgrad_it_p(A,b,x0,nmax,toll);

% non precond, fornisce tutti i parametri possibili
[xk,it, p_m, p_scal, res_m, res_scal, alpha_l, beta_l] = conjgrad_gen(A,b,P,x0,nmax,toll);

% precondizionato, con funzione che non sia pcg
[xk,it] = conjgrad_precond(A,b, P, x0,nmax,toll);