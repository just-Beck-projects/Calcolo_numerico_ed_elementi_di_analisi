%% test sistemi - LU 

%teoria

%% applicabilità LU

%% applicazione LU


%% itinere 2022 - flops bksub con tril tridiag
% la matrice non è esattamente tridiag - non provare a ragionare su Thomas
clear
clc

n = 2000;
flops = 2 + 4*(n-2)
% 7994 - giusto

%% itinere 2022 - errore relativo comando backslash \

clear
clc

n = 7;
A = hilb(n);
b = 5*ones(n,1);

x = A\b;
res = b - A*x;                 
res_nor = norm(res)/norm(b); 
K2_A = cond(A);                 %test richiede errore relativo in norma 2
err_rel_stim = K2_A * res_nor
% 1.6011e-04 , ma dovrebbe essere 1.1753e-04

%% v2 test sopra - NO
% non funziona, ma contiene trascrizione di formule forse utili

clear
clc

n = 7;
A = hilb(n);
b = 5*ones(n,1);

x = A\b;
rho_n = sqrt(n)*(n^((log(n)/4)));       %fattore di crescita MEG pivoting totale
delta_A_nor = (n^3)*rho_n*eps;          %stima perturbazione su A, senza contare C

res = b - A*x;                 
res_nor = norm(res)/norm(b); 
K2_A = cond(A);                 %test richiede errore relativo in norma 2

e_rel_stim = (K2_A/(1-(K2_A*delta_A_nor)))*(delta_A_nor+res_nor) %prop 2.2.5
%% itinere 23 - flops thomas, più sistemi

% A 90x90, fissa, tridiagonale
% 10 sistemi lineari
clear
clc

n = 90;                         %dim. matrice
ns = 10;                        %numero sistemi
flops_th_fatt = 3*(n-1);        %solo fattorizzazione
flops_th_fw_bk = 5*(n-1)+1;     %sost. avanti + indietro (utile per più sist lin)

flops_tot = flops_th_fatt + ns*flops_th_fw_bk
% 4727 = giusto

%% itinere 24 - flops matrice bidiagonale superiore

clear
clc
n = 20;         %dim matrice
ns = 50;        %numero sistemi
flops_bidiag = (1 +3*(n-1));
flops_tot = ns * flops_bidiag

% 2900 - giusto

%% itinere 24 - matrice triu, stima errore dal residuo

% elementi di A = (A)_ij
% elementi non nulli per j>=i, nulli per j<i 
% quindi A = matrice triu

clear
clc
% costruisco matrice da traccia
n = 10;
for i = 1:n
    for j = 1:n
        if(j>i||j==i)
            A(i,j) = 21 -i -j;
        else
            A(i,j) = 0;
        end
    end
end

% stima errore
K2 = cond(A);
res_nor = 1e-12;    %da traccia
err_stim = K2*res_nor
% 9.0240e-11 -> giusto

%% itinere 24 - fattorizzazione di Cholesky 

clear
clc

A = [5 -1 0 0;...
    -1 6 -1 0;...
    0 -1 7 -1;...
    0 0 -1 8];
b = ones(1,4);
R = chol(A);             %matrice triu
y = fwsub(R', b);        %sostituzione in avanti
x = bksub(R, y);         %sostituzione all'indietro
% valori richiesti
R(2,3)                   % -0.4152 -> ok
y(2)                     % 0.4983  -> ok