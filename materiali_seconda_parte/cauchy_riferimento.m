% COPIA E INCOLLA PROBLEMA DI CAUCHY

%% problema scalare

% traccia tipica:
% y'(t) = -2*y(t) + t
% y0 = 5
% t da 0 a infinito

% DEFINIRE: f (parte dopo y')
% t_max, h (passo) e valore iniziale (y0)

% PER GLI INDICI é SEMPRE +1
% (es: u(2) per istante 1)

clear
clc
f = @(t,y) -2*y + t;
t_max = 10000;                  %per t= infinito, basta dare valore qualsiasi (tanto serve valore iniziale)
valore_iniziale = 5;
delta_t = 0.1;
[t_h,u_h,vett_it_pf] = eulero_indietro_pto_fisso(f,t_max,valore_iniziale,delta_t);
u_h(2)                          %indice 2 per elemento di posto 1

% oppure
[t_h, u_h, iter_pf] = theta_metodo(f,t_max,y0,h, theta)
% 
% theta metodo per problemi di Cauchy scalari
% 
% INPUT
% 
% f         funzione del problema di Cauchy
% t_max     estremo di integrazione
% y0        condizione iniziale
% h         passo di discretizzazione
% theta     parametro del theta metodo

%% problema vettoriale (di solito da test)

m = 10;
A = diag(-2*ones(m,1)) + diag(4*ones(m-1,1), -1) - diag(2*ones(m-1,1), 1);

tf = 10;
g = @(t) (cos(pi*t)).*ones(m,1);    % Termine noto dipendente dal tempo (VETTORE)
f = @(y) [  A*y ];                  % Termine noto dipendente da y
F = @(t,y) g(t) + f(y);             % Termine di destra del problema di Cauchy bidimensionale

y0 = 7*ones(m,1);                   % Condizione iniziale (giusto scriverla come vettore!)
h = 0.1;                            % Passo di discretizzazione
Nh = round( tf / h );               % Numero di sottointervalli 
tv = [0, tf];                       % Intervallo temporale

% versione più generale possibile
[t_h, u_h, iter_pf] = theta_metodo_sistemi(F,tv,y0,Nh, theta)
% 
% theta metodo per sistemi di EDO del primo ordine
% 
% INPUT
% 
% F         funzione del problema di Cauchy
% tv        estremo di integrazione
% y0        condizione iniziale
% Nh        numero di sottointervalli
% theta     parametro del theta metodo

%% problema vettoriale da esercizio
% (come riscrivere il sistema)
