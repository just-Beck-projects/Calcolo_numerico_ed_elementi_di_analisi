%% copia e incolla veloce (riassunto di quasi tutto il file)
clear
clc
%  n = grado polinomio, numero intervalli
%  n+1 = numero nodi
f = @(x) sqrt(x + sin(2*pi*x) + 3);
a = -1;
b = 1;
n = 5;                        
h = (b-a)/n;
% x_nod = nodes(a,b,n,1);     %equispaziati
% x_nod = nodes(a,b,n,2);     %cgl
f_nod = f(x_nod);
% x_dis = a:0.01:b;

% TIPI DI INTERPOLAZIONE
p = polyval(polyfit(x_nod,f_nod,n),x_dis)     % lagrange, grado n
p = interp1(x_nod,f(x_nod), x_dis)            % lineare a tratti (grado 1, n int)
p = cubicspline(x_nod,f(x_nod), x_dis)        % spline cubica naturale (f da aprire)
p = spline(x_nod,f(x_nod), x_dis)             % spline not-a-knot (matlab)
p = polyval(polyfit(x_nod,f(x_nod),1),x_dis)  % minimi quadrati, grado 1
p = polyval(polyfit(x_nod,f(x_nod),2),x_dis)  % minimi quadrati, grado 2
p = polyval(polyfit(x_nod,f(x_nod),4),x_dis)  % minimi quadrati, grado 4

% CALCOLO ERRORE (y_dis = f(x_dis))
err_c = abs(y_dis - p);                       %errore calcolato (uguale per tutti i tipi)
err_max_c = max(err_c);                       %in norma infinito

% STIMA ERRORE
% su nodi equispaziati:
df = deriva(f, (n+1));
err_s = (1/(4*(n+1)))*(((b-a)/n)^(n+1))*(max(abs(df(x_dis))));
% su nodi CGL:
df = deriva(f, (n+1));
[omega_n, ~] = omega_eval(a,b, n, x_nod);
e_s = (1/factorial(n+1))*omega_n*(max(abs(df(x_dis))));

%% script base
% se ad esempio ho un set di dati

% n = grado polinomio - numero intervalli
%  n + 1 = numero nodi - coppie di dati

% creo polinomio
x = [];                 %vettore dei nodi
y = [];                 %vettore dei valori nei nodi
c = polyfit(x,y,n)      %coefficienti del polinomio interpolante
% c(1) è il coeff, di x^n, c(2) è di x^(n-1),..
% c(n) è il coeff di x0

% valuto il polinomio nei nodi 
a = 1;
b = 2;
x_dis = a: 0.01 ; b;    %intervallo con tutti i valori (serve per plot)
p = polyval(c, x_dis);  %genero il polinomio in x_dis
plot(x_dis, p, 'Linewidth',2);

%% nodi equispaziati, n fisso

n = 3;                  %grado del polinomio
a = 0;                  %estremo 1
b = pi;                 %estremo 2
h = (b-a) / n;          %passo di discretizzazione
x_nod = a:h:b;          %vettore con n+1 nodi
% f_nod = f(x_nod);

%% nodi equispaziati, n variabile

%per n fisso, basta eliminare il ciclo for

%prima devo aver definito una funzione 
%e un intervallo su cui valutarla, ad es
% f = @(x) x.*sin(x);
% a = -2;
% b = 6;
% x_dis = a: 0.01 : b;          %intervallo su cui valuto
% y_dis = f(x_dis);             %valore di f sull'intervallo
H = [];

for n= 2:2:6
    h = (b-a) / n;              %ampiezza intervallo
    H = [H,h];                  %vettore dove salvo le ampiezze
    x_nod = a:h:b;              %costruisco i nodi (EQUISPAZIATI)
    f_nod = f(x_nod);           %valuto f nei nodi
end

%% nodi CGL, n variabile

for n = [2 4 8 10]
    k = 0:n;                                %definisco k
    t_nod = -cos(pi*k/n);                   %calcolo nodi con la formula in [-1,1]
    x_nod = ((b-a)/2)*t_nod + (a+b)/2;      %calcolo nodi su intervallo generico
    f_nod = f(x_nod);                       %valuto f nei nodi
end

%% interpolazione Lagrange

% da inserire nel ciclo for, dopo aver definito funzione e nodi
% definire err_dis e err_max come vettori vuoti prima del for

% NB : per spiegazione su polyfit e polyval, vedi " script base "

    P_il = polyfit(x_nod,f_nod,n);               %creo polinomio passante per i nodi
    pfit = polyval(P_il, x_dis);                 %valuto polinomio su vettore dove ho definito f
    plot(x_dis, pfit, 'Linewidth',2);            %plot polinomio interpolante   
    err_dis = [err_dis; abs(f_dis - pfit)];      %errore
    err_max = [err_max; max(abs(f_dis - pfit))]; %norma infinito dell'errore

 %% interpolazione lineare a tratti

P_lc = interp1(x_nod,f(x_nod), x_dis);
%passo nodi, f nei nodi, intervallo di definizione di f
%ottengo polinomio di classe c0

figure
plot(x_nod,f(x_nod), 'LineWidth',3);
hold on
plot(x_dis,P_lc);

%% spline cubica

% ATTENZIONE: aprire funzione cubicspline nella stessa cartella

P_scn = cubicspline(x_nod,f(x_nod), x_dis);
%passo nodi, f nei nodi, intervallo di definizione di f
%ottengo polinomio di classe c2
% polinomio di grado 3, derivata terza nulla negli estremi di I

figure
plot(x_nod,f(x_nod), 'LineWidth',3);
hold on
plot(x_dis,P_scn);

%% spline not-a-knot

%è la funzione Matlab di default per le spline

P_nak = spline(x_nod,f(x_nod), x_dis);
%passo nodi, f nei nodi, intervallo di definizione di f
%ottengo polinomio di classe c2
% polinomio di grado 3, derivata terza continua nel
% primo e ultimo nodo interno

figure
plot(x_nod,f(x_nod), 'LineWidth',3);
hold on
plot(x_dis,P_nak);

%% minimi quadrati

p_mq1 = polyval(polyfit(x_nod,f(x_nod),1),x_dis);   %grado 1
p_mq2 = polyval(polyfit(x_nod,f(x_nod),2),x_dis);   %grado 2
p_mq4 = polyval(polyfit(x_nod,f(x_nod),4),x_dis);   %grado 4

%non conviene salire troppo con il grado (rischio instabilità)

%% confronto errori

%si può fare con vettori in ciclo for, ma non dovrebbe servire

err_il = abs(y_dis - P_il);         %lagrange
err_lc = abs(y_dis - P_lc);         %lineare a tratti
err_scn = abs(y_dis - P_scn);       %spline cubica
err_nak = abs(y_dis - P_nak);       %spline not a knot
err_mq1 = abs(y_dis - p_mq1);       %minimi quadrati grado 1

%plot con legenda
plot(x_dis, err_il,...
    x_dis, err_lc,...
    x_dis, err_scn,...
    x_dis, err_nak,...
    x_dis, err_mq1, 'LineWidth',3);
legend('lagrange','lineare a tratti',...
    'spline cubica','spline not-a-knot',...
    'minimi quadrati di grado 1');

%norma infinito
err_max_il = max(err_il);
err_max_lc = max(err_lc);
err_max_scn = max(err_scn);
err_max_nak = max(err_nak);
err_max_mq1 = max(err_mq1);

%%  stima errore di interpolazione per nodi equispaziati

% calcolare derivata di grado (n+1)
% df5 = @(x) (pi^5)*(-sin(pi*x));
n = 4;
a = -1;
b = 1;
x_dis = a: 0.01 : b; 

err_s = (1/(4*(n+1)))*(((b-a)/n)^(n+1))*(max(abs(df(x_dis))));

%% derivata dell'interpolante
% costruisco interpolante di grado n
n = 3;
a = 0;
b = pi; 
h = (b-a) / n;
x_nod = a:h:b;
f_nod = f(x_nod);
p = polyfit(x_nod, f_nod, n);
% (vettore che salva i coefficienti del polinomio)

% calcolo le derivate del polinomio
dp = polyder(p);
dp2 = polyder(dp);

%% valore minimo dello scarto quadratico medio

% si devono trovare due coefficienti
%  quindi l'interpolante deve essere lineare
% (retta di regressione)
% e deve interpolare nel senso dei minimi quadrati

% si può usare anche per coppie di dati
x_nod = 0:4;
y_nod = [5 5 0 0 0];
p = polyfit(x_nod,y_nod,1);

%% coppie di dati

% anzichè scrivere y = f(x)
% dichiaro y come vettore, ad esempio

x_nod = 0:4;
y_nod = [5 5 0 0 0];

% ciò corrisponde alle coppie di dati 
% (0,5); (1,5); (2,0); (3,0); (4,0)

%% DA QUI: FOCUS SU CREAZIONE NODI (ex file "crea_nodi_ed_errore")

%% creazione nodi equispaziati
% n = grado polinomio
%  n + 1 = numero nodi - coppie di dati

% SENZA SPIEGAZIONI
% f = @(x)
a = 1;
b = 5;
n = 5;                              
h = (b-a) / n;                     
x_nod = a:h:b;                      
f_nod = f(x_nod); 

% SPIEGAZIONE
% definisco funzione
% f = @(x) sqrt(x + sin(2*pi*x) + 3);                 
% a = -1;                             %estremi intervallo a e b
% b = 1;
% x_dis = a: 0.01 : b;                %intervallo su cui valuto
% y_dis = f(x_dis);                   %valore di f sull'intervallo
% in alternativa(se ad es ho coppie di dati):
% definisco x_dis e y_dis come vettori

% creo nodi e valuto f nei nodi
n = 5;                              %grado del polinomio
h = (b-a) / n;                      %passo di discretizzazione
x_nod = a:h:b;                      %vettore con n+1 nodi
f_nod = f(x_nod);                   %valore di f nei nodi

% creo e valuto polinomio
% P_il = polyfit(x_nod,f_nod,n);      %creo polinomio passante per i nodi
% pfit = polyval(P_il, x_dis);        %valuto polinomio su vettore dove ho definito f
% (riga sopra serve se devo valutare polinomio su tutto l'intervallo,
% ma è inutile se serve il polinomio in un solo punto)

%% stima errore equispaziati

[err_s] = stima_err(n, df, a, b)
% 
% NON funziona come file a parte
% però va nello script
% 
% stima dell'errore di interpolazione per nodi equispaziati
% 
% INPUT
% n = grado polinomiale 
% df = derivata di grado (n+1) della funzione 
% [da calcolare prima]
% a, b = estremi dell'intervallo
% 
% OUTPUT
% err_s = stima dell'errore

x_dis = a: 0.01 : b; 
% x_dis = intervallo su cui valutare df
% [NON è il vettore dei nodi di interpolazione]               
err_s = (1/(4*(n+1)))*(((b-a)/n)^(n+1))*(max(abs(df(x_dis))));

% PARTI DELLA FORMULA:
% stima_e=(1/factorial(n+1))*(max(abs(df(x_dis))))*(max(abs(omega(x_dis)));
% df = derivata di ordine (n+1) di x
% max(abs(omega(x_dis)))<= (factorial(n)/4)*(((b-a)/n)^(n+1))
% mettendo tutto insieme, il fattoriale si semplifica
% e resta la formula di err_s

%% costante di Lebesgue equispaziati

leb_eq = (2^(n+1))/(exp(1)*n*(log(n)+0.5));
% perturbazione massima polinomio<= leb_eq*pert.max.funzione

% spiega fenomeno di runge: instabilità polinomi n grande

%% creazione nodi cgl

a = 5;
b = 8;
n = 4;
[x_nod_cgl] = cgl_H(a,b,n);

%% stima errore cgl

% calcolo omega con funzione
[omega_n, omega_v] = omega_eval(a,b, n, x_nod);

% funzione per calcolare omega
% (polinomio che serve per valutare errore di interpolazione)
% 
% INPUT
% a,b           estremi intervallo
% n             grado polinomio / numero sottointervalli
%               (numero nodi n+1)
% 
% OUTPUT
% omega_v       vettore del valore di omega nei nodi
% omega_n       punto in cui omega_v ha valore massimo (scalare)

% fmax = valore massimo derivata di grado n+1
e_s = (1/factorial(n+1))*omega_n*fmax;

%% costante di lebesgue cgl

% a = qualsiasi numero >0
leb_cgl = (2/pi)*(log(n)+a) + pi/(72*(n^2));
% leg_cgl = circa log(n)
% perturbazione massima polinomio<= leb_cgl*pert.max.funzione
