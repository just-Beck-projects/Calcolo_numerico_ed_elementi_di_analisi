%% template applicazione ptofis

clear
clc
phi = @(x) x - (9/2)*log(x/3);
x0 = 2;
toll = 1e-6;
nmax = 4;           %x(4) -> nmax = 4 -> NON si incrementa indice
[succ, it] = ptofis(x0, phi, nmax, toll);
succ(end)           %ultima componente vettore = sol. approx
% 2.9291 -> ok
%% template applicazione newton - per zero di una funzione
% -> elemento 1 = xvect(2)

clear
clc
f = @(x) exp(x./8) -1;
ordine = 1;               %per derivata prima
[df] = deriva(f, ordine);
toll = 1e-6;
mol = 1;                  %modificare se diverso da 1, ricavare a mano
nmax = 100;
x0 = 1;
[xvect,it] = newton(x0,nmax,toll,f,df,mol);
% calcolo errore
err = abs(xvect(end)-alpha); 

%% template applicazione newton - per punto di minimo
% riportando iterate in dati punti -> elemento 1 = xvect(2)
% devo derivare due volte e riportare lo zero della derivata

clear
clc

f = @(x) (x^4/4) + (x^2/2) -3*x + 5;
[df] = deriva(f, 1);
[d2f] = deriva(f, 2);
toll = 1e-6;
mol = 1;
nmax = 100;
x0 = 0;
[xvect,it] = newton(x0,nmax,toll,df,d2f,mol);
% format long
% xvect(2)            %elemento 1
% xvect(3)            %elemento 2
% xvect(6)            %elemento 5

%% stima errore newton (con residuo)

% x_k -> zero approssimato al passo k
res_k = f(x_k);             %residuo al passo k = applico f a x_k
err_stim_k = abs(res_k);    %errore stimato è modulo del residuo
% (sul libro, errore stimato è e con tilde)

% TEST ESEMPIO
% residuo = abs(f(x(k)))) -> conosco f(x)
% ->ricavo x sostituendo nella funzione -> [exp(x(k))/8 -1 = 1e-4]
% quindi x(k) = 8*1e-4 -> alpha = 0 
% err = abs(x(k) - alpha) = x(k) = 8*1e-4
%% convergenza bisez

% converge se f è di classe C0 (continua)
% ma non si può dire con quale ordine

% inoltre NON trova zeri di molteplicità pari
% (nel caso di zeri multipli quindi si deve stare attenti)

%% convergenza newton

% quadratica per zero semplice
% o zero multiplo SOLO SE newton modificato.
% lineare se zero multiplo E newton NON modificato

%% convergenza ptofis

%VERSIONE SCALARE E GLOBALE 
% o si deve trovare la costante L
% [abs(phi(a)-phi(b))<= L*abs(a-b)
% con L tra 0 e 1, che dovrebbe essere max(abs(dphi(x)))]
% 
% o si deve dimostrare che abs(phi'(x))<1
% per ogni valore di x appartenente all'intervallo [a,b]

%VERSIONE SCALARE & LOCALE
% LINEARE -> |dphi(alpha)|<1
% QUADRATICA -> dhpi(alpha)=0; d2phi(alpha) =\=0

%VERSIONE SISTEMI
%phi di classe C1 + x abbastanza vicino al punto fisso alpha
% e raggio spettrale della jacobiana, valutata in alpha, <1
% (praticamente calcolare Jacobiana in generale, poi calcolarla per alpha
% e dopo imporre raggio spettrale <1).
% in tal caso, la convergenza del metodo è ALMENO LINEARE

%% newton come metodo di punto fisso

% il metodo di newton si può considerare come metodo di punto fisso
% con funzione phi = x - (f(x))/(df(x));

%% calcolare Jacobiana con syms - per Newton sistemi

% es SU COME USARLO
% syms x1 x2
% % J=jacobian([x^2+y^2-2;exp(x-2)+y^3-2],[x,y]);
% x=[x1,x2];
% F=@(x) [x(1)^2+x(2)^2-2;exp(x(1)-2)+x(2)^3-2];
% %DF=@(x1,x2) [2*x1,2*x2;exp(x1-2),3*x2^2];
% x0=[1;1];
% nmax=1000;
% toll=10^(-6);
% [alpha, k] = newton_sistemig(F, x0, nmax, toll);

%% metodi vari - quasi Newton
% METODO DELLE CORDE
[xv,it] = corde(a,b,x0,nmax,toll,f);
% a,b = estremi dell'intervallo in cui ricerco lo zero
% non si passano derivate [non è newton]
% soluzione al passo finale: xv(end)
% n iterazioni = vettore (n+1)x1 -> prima componente è x0

% METODO DELLE SECANTI
[xvect,it]=secanti(xstart,nmax,toll,fun);
% xstart = [a b] -> due valori iniziali, def. come vettore riga
% non si passano derivate [non è newton]
% soluzione al passo finale: xv(end)
% n iterazioni = vettore 1x(n+1) -> prime 2 componenti sono xstart
% se test chiede iterate 3 e 4 = scrivere xvect(4) e (5)
% [cioè aumentare indice di 1]

% METODO DI STEFFENSEN
[xv,it] = steffensen(x0,nmax,toll,f);
% soluzione al passo finale: xv(end)
% n iterazioni = vettore (n+1)x1 -> prima componente è x0

%% numero iterazioni minimo (kmin) bisez + errore stimato bisez

% ERRORE STIMATO
% err_k <= err_stim_k 
% [err_k è l'errore effettivo, err_stim è quello stimato, al passo k]
% err_stim_k = (b-a)/(2^(k+1));

% KMIN
% quindi kmin > log2((abs(b-a))/toll) - 1

err_stim_k = (b-a)/(2^(k+1))
kmin = ceil(log2((abs(b-a))/toll) - 1)      %ceil è per avere valore intero
%% molteplicità  m e ordine di convergenza p newton

% FORMULARIO
% 
% p = (log(e(k+1)/e(k))) / (log(e(k+2)/e(k+1)));
% oppure p= (log(e2/e1))/(log(e3/e2));
% [si può usare per vettore delle iterate o per errori]
% 
% m(k) = (x(k-1) - x(k-2))/((2*x(k-1)) -x(k) - x(k-2));
% [si può usare per iterate oppure per errori]

% stima p
xvect = [x4 x5 x6 x7];      %vettore iterate del metodo di newton
[p,c] = stimap(xvect);      % p è vettore con stima ordine 
p(end)                      %c invece stima fattore di abbattimento asintotico (mu)
% p = 1 -> newton classico con m>1
% p = 2 -> newton classico con zero semplice O newton modificato (m>1)

% m - applicato conoscendo iterate 4,5,6,7:
x4 = 6.675; x5 = 6.800; x6 = 6.900; x7 = 6.980;
m6 = (x5 -x4)/(2*x5 -x6 -x4)
m7 = (x6 - x5)/(2*x6 - x7 -x5)
% m = 5

