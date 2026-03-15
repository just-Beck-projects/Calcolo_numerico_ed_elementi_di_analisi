clear
clc

% definisco la funzione

a = 0;
b = 0.8;
x_dis = linspace(a,b,1000);
f = @(x) cosh( x - 0.5);
y_dis = f(x_dis);
plot(x_dis, y_dis, 'LineWidth',2);

% calcolo integrale esatto
V = pi*((sinh(1)+sinh(3/5))/4 + 2/5);

% definisco funzione interpolante
f_int = @(x) pi*(f(x)).^2;

%% formula del punto medio

% VERSIONE SEMPLICE
x_m = (a+b)/2;
I = (b-a)*f_int(x_m);

% VERSIONE COMPOSITA
% se n è fisso
V_PMC = pmedcomp(a,b,N_pmc,f_int);

% se n è variabile
N = 1:20;                   %per le iterazioni
V_pmc = zeros(1,N(end));    %inizializzo vettori
for n = N
    V_pmc(n) = pmedcomp(a,b,n,f_int);
end

% errore
err_PMC = abs(V - V_PMC);

% numero minimo di passi per avere err < toll
d2f_int = @(x) 2*pi*(2*(cosh(x-0.5)).^2-1); %derivata seconda
K2 = max(abs(d2f_int(x_dis)));              %max der sec
toll = 1e-5;
N_pmc = ceil(sqrt(((b-a)^3 * K2)/(24*toll)));       %punto medio
% ceil = intero superiore più piccolo

%% formula del trapezio

% VERSIONE SEMPLICE
I = (b-a)*(0.5*f_int(a) + 0.5*f_int(b));

% VERSIONE COMPOSITA
% se n è fisso
V_TC = trapcomp(a,b,N_tc,f_int);

% se n è variabile
N = 1:20;                   %per le iterazioni
V_tc = zeros(1,N(end));    %inizializzo vettori
for n = N
     V_tc(n) = trapcomp(a,b,n,f_int);
end

% errore
err_TC = abs(V - V_TC);

% numero minimo di passi per avere err < toll
d2f_int = @(x) 2*pi*(2*(cosh(x-0.5)).^2-1); %derivata seconda
K2 = max(abs(d2f_int(x_dis)));              %max der sec
toll = 1e-5;
N_tc = ceil(sqrt(((b-a)^3 * K2)/(12*toll)));
% ceil = intero superiore più piccolo

%% formula di simpson

% VERSIONE SEMPLICE
x_m = (a + b)/2;
I = ((b-a)/6)*(f_int(a) + 4*f_int(x_m) + f_int(b));

% VERSIONE COMPOSITA
% se n è fisso
V_SC = simpcomp(a,b,N_sc,f_int);

% se n è variabile
N = 1:20;                   %per le iterazioni
V_sc = zeros(1,N(end));    %inizializzo vettori
for n = N
     V_sc(n) = simpcomp(a,b,n,f_int);
end

% errore
err_SC = abs(V - V_SC);

% numero minimo di passi per avere err < toll
d4f_int = @(x) 8*pi*(2*(cosh(x-0.5)).^2-1); %derivata quarta
K4 = max(abs(d4f_int(x_dis)));              %max der quarta
toll = 1e-5;
N_sc = ceil((((b-a)^5 * K4)/(2880*toll))^(1/4));
% ceil = intero superiore più piccolo

%% quadratura GL a due nodi

% n variabile
N = 1:20;
V_gc = zeros(1,N(end));

for n = N
    V_gc(n) = gausscomp(a,b,n,f_int);
end

% errore
err_gc = abs(V - V_gc);

%% calcolo nodi gl

[z,p] = zplege(n,a,b);
%z = vettore dei nodi di quadratura
% p = vettore dei pesi di quadratura

%% calcolare h e n o viceversa

h = (b-a)/n;        %passo di discretizzazione
n = (b-a)/h;        %numero di sottointervalli

%% stima errori da sottointervalli

% SE CONOSCO H
err_pmc = ((b-a)/24)*(h^2)*df2;      %punto medio composita
err_tc = (-(b-a)/12)*(h^2)*df2;      %trapezio composita
err_sc = (-(b-a)/2880)*(h^4)*df4;    %simpson composita

% SE CONOSCO N (O M - NUMERO SOTTOINTERVALLI)
err_pmc = (((b-a)^3)/24)*(n^2)*df2;      %punto medio composita
err_tc = (-((b-a)^3)/12)*(n^2)*df2;      %trapezio composita
err_sc = (-((b-a)^5)/2880)*(n^4)*df4;    %simpson composita

% se conosco M e uno degli errori, ma non il tipo di formula
p = 2;
e1 = 1e-1;
M1 = 10;
M2 = 100;
e2 = ((M1/M2)^p)*e1
% 1e-3 -> giusto

% non serve conoscere né estremi intervallo né formula
% so che p = 2 -> err proporzionale ad H^2
% so che H = b-a/M -> err proporzionale a 1/M^2
% scrivo le due espressioni, semplifico e resta la formula sopra

%% ordini di accuratezza 

% [volevo fare tabella, ma non funziona]
% nome = [pmed; trap; simpson; nc_pari; nc_dispari; gl; gll];
% r = [ 1; 1; 3; n+1; n; 2*n+1; 2*n-1];
% p = [ 2; 2; 4; n+3; n+2; dipende; dipende];
% regolarita = [c2; c2; c4; c(n+2); c(n+1); c0; c0];
% nodi = [ 1; 2; 3; n+1; n+1; n; n+1];
% grado = [0; 1; 2; n; n; n; n>=1];
% quadratura = table('nome', 'r'; 'p'; 'regolarita'; 'nodi'; 'grado')

% TEORIA RIASSUNTA
%  r = grado di esattezza 
% -> se r = 2, errore nullo per polinomi fino a quel grado
% (in altre parole: integrazione esatta per polinomi fino a grado r)
% p = ordine di accuratezza
% -> se p = 2, l'errore è proporzionale ad H^2