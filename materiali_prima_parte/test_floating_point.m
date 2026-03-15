% test floating point
clear
clc

% FORMULARIO
% 
% F (beta,t, L, U)
% 
% L = logbeta(xmin*beta);
% U = logbeta(xmax/1-beta^-t);
% eps_m = beta^(1-t);
% err_max = 1/2*eps_m;      %errore relativo
% x = exp(pi);              %o qualunque x assegnato
% err_abs = err_max * abs(x);
% xmax = (beta^U)*(1-beta^-t);
% xmin = beta^(L-1);
% tmin = ceil(logbeta(beta/e_m));
% e_m = beta^(1-t);         %epsilon macchina
% card = 2*((beta-1)*(beta^(t-1))*(U-L+1))

%% aprile 21 - U da x_max
% U = logbeta(xmax/1-beta^-t)
a = (1-(2^-3));
U = log2(14/a);
% 4 = giusto

%% luglio 21 - valore di t con epsilon macchina
% e_m = beta^(1-t)
% quindi t = logbeta(beta/e_m);

eps_m = 1/16;
% beta = 2;
t = log2(2/eps_m);
% 5 = giusto

%% settembre 21 - stima errore commesso
% errore = 1/2 epsilon macchina
% conosco t, che è 6
% conosco beta, che è 2
beta = 2;
t = 6;
eps_m = beta^(1-t);
err_max = 1/2*eps_m;

% 0.0156: 2^-6 = giusto

%% gennaio 22 - stima t da epsilon macchina
% a mano si risolve disequazione
eps_m = 1/64;
t_min = ceil(log2(2*64));
% t>= t_min
% t_min = 7 - giusto

%% febbraio 22 - U da x_max
% U = logbeta(xmax/1-beta^-t)
a = (1-(2^-6));
U = log2(252/a);
% 8 = giusto

%% aprile 22 - numero rappresentato in base 10
% applico la formula del generico elemento x
% (la mantissa va convertita in base 10
x= 11/4;
% giusto

%% luglio 22 - t per avere un certo epsilon macchina

tmin = ceil(log2(2/10^-8));
% tmin = 27.57
% deve essere intero, quindi 28
% giusto

%% settembre 22 - stima errore da eps

beta = 2;
t = 6;
eps_m = beta^(1-t);
err_max = 1/2*eps_m;
% 2^-6

%% gennaio 23 - stima errore da x
% 
% fl = pi/4;
% err = abs(pi-fl)/abs(pi)
% NON ha senso cercare di convertire pi in floating point
% è come tutti i quesiti con epsilom 
beta = 2;
t = 7;
eps_m = beta^(1-t);
err_max = 1/2*eps_m;
% 2^-7

%% febbraio 23 - valore minimo floating point

% xmin = beta^(L-1), con beta = base e xmin in base 10
xmin = 2*0.03125;
L = log2(xmin);
%-4 = giusto

%% aprile 23 - x in base 10
% 10101 in base 2 = 21 in base 10
% si moltiplica per 2^(e-t), con e= 3 e t=5
x= 21/4;

%% luglio 23 - xmax e secondo xmax

beta = 2;
t = 3;
L = -4;
U = 4;
xmax = (beta^U)*(1-beta^-t);
% xmin = beta^(L-1);
% eps_m = beta^(1-t);
% xqmax = xmax - eps_m;

% Secondo valore massimo = da vedere

%% settembre 23 - errore assoluto

% calcolo errore relativo nel solito modo
beta = 2;
t = 5;
eps_m = beta^(1-t);
err_max = 1/2*eps_m;
x = exp(pi);
err_abs = err_max * abs(x);
% 0.7231, giusto

%% gennaio 24 - distanza tra due elementi successivi
% beta = 2;
% t = 5;
% eps_m = beta^(1-t);
% NO

% Procedimento giusto:
% converto 8 in binario
% 8 = 1000, 4 cifre - da rappresentare su 5,
% quindi da moltiplicare per 2^-1
% quindi ottengo (10000)*2^-1
% per il successivo, l'ultima cifra diventa 1
% cioè (10001)*2^-1
% che, convertito in decimale, è 17/2
% vale a dire 8.5
% di conseguenza la distanza è 0.5

%% febbraio 24 - xmax e xmin 

clear
clc
% F (beta,t, L, U)
beta = 2;
t = 8;
L = -20;
U = 20;
xmax = (beta^U)*(1-beta^-t) %1044480 -> ok
xmin = beta^(L-1)           %4.7684e-07 ->ok

%% aprile 24 - valore minimo di t

clear
clc
% beta = 2; toll = 1e-10
tmin = ceil(log2(2/1e-10))  %35 - giusto

%% luglio 24 - tmin + errore assoluto

% eps_m = beta^(1-t);
% err_max = 1/2*eps_m;      %errore relativo
% x = exp(pi);              %o qualunque x assegnato
% err_abs = err_max * abs(x);
clear
clc

x10 = abs(-1245.13);
t_min = ceil(log2(x10/1e-5))        %27 -> ok
eps_m = 2^(1-t_min);
err_max = 1/2*eps_m;      
err_abs = err_max * abs(x10)        %9.2769e-06 -> ok

%% agosto/settembre 2024 - numero di elementi in F + numero in base 10

clear
clc
beta = 2;
t = 5;
L = -4;
U = 4;
card = 2*((beta-1)*(beta^(t-1))*(U-L+1))
% 288 -> per qualche motivo moltiplica per 2,
% ma la cardinalità contiene già numeri positivi e negativi
% quindi non ha senso

% numero in base 10 = fatto a mano
0.0156+0.125+0.25

% ans = 0.3906

%% gennaio 2025 - tmin

clear
clc
tmin = ceil(log2(2/1e-3))  

%% febbraio 2025 - valore di U

clear
clc
% U = logbeta(xmax/1-beta^-t);
U = ceil(log2(248/1 -(2^-5)))       %8 -> ok