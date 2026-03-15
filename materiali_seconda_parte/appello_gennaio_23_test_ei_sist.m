% appello gennaio 2023

% definisco il problema
clear
clc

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

%% punto 1 - teoria
% vedi txt "definizione di zero stabilità"

%% punto 2 - eulero avanti sistemi

[t_ea,u_ea] = eulero_avanti_sistemi(F,tv,y0,Nh);

%devo incrementare indice colonna perchè l'indice parte da 0 in ea_sistemi
%quindi l'istante 1 viene salvato nella colonna 2, e così via
u_ea(3,2)
u_ea(3,end)

% per trovare minimo su una riga e tempo associato
u_min = max(u_ea(3,:));
t_min = max(t_ea);

for i = 2:Nh +1
    u_ea_min = u_ea(3,i);
    t_ea_min = t_ea(i);
    if u_ea_min < u_min
       u_min = u_ea_min;
       t_min = t_ea_min;
    end
end
u_min
t_min
% FUNZIONA

%% punto 3 - calcolo errore con h variabile
% funziona

y3 = 0.269540864495346;

hv = [0.05 0.025 0.0125 0.00625];
Eh = [];                %si inizializza a vettore vuoto, NON di zeri
e_s = 0;

for i = hv
    Nh = round( tf / i ); 
    [~,u_h] = eulero_avanti_sistemi(F,tv,y0,Nh);
    e_s = abs( u_h(3,end)- y3);
    Eh = [Eh e_s];
end

Eh

%% punto 4 - stima ordine di convergenza (algebrica)

% Eulero in avanti è un metodo a convergenza lineare
% quindi p dovrebbe essere circa 1
% 
% NON posso usare stimap
% [p, ~] = stimap(Eh);
% p
p = 0;
for i = 2:4
    p = (log(Eh(i-1)/Eh(i))/log(hv(i-1)/hv(i)));
end

% [p_f, p2] = stimap_theta(Eh, hv);
p
% p_f(1,end)
% [p2] = stimap_theta(Eh, hv);ù

% NON fare funzione a parte
% l'algoritmo funziona nello script ma non da solo

%% punto 5 - ricavare condizione di assoluta stabilità per EA

% NON FUNZIONA
% EA : abs(1 + lambda*h)<1
% con g = 0 ho funzione solo lineare

vett = eig(A);
n = length(vett);
modulo = [];
h_lim = [];

for i = 1:n
    % modulo = [modulo, norm(vett(i))];
    modulo = [modulo, sqrt((real(vett(i))).^2 + imag(vett(i)).^2)];
    h_lim = [h_lim, (-2*real(vett(i)))/norm(vett(i))];
end

h_min = min(h_lim)
h_max = max(h_lim)

%% punto 5, versione 2 - funziona

h_EA = h_max_EA (A)


%% punto 5, versione 3
tol = 1.e-06;   
x0 = ones(m,1);
[lambda,~,~] = eigpower(A, tol, 10000, x0);
h_max_2 = (-2*real(lambda))/(norm(lambda)^2)
h_max_3 = 2/norm(lambda);

% il metodo non converge, ma si usa lambda massimo in modulo

%% punto 5, versione 4

% NON VA
lambda = max(norm(eig(A)));
h_max = 2/lambda;

% usare h_max_EA e basta


%% punto 6 - versione indici in avanti
% matrice u_h che inizia dal valore y0
[t_h,u_h,it_pf] = ei_ptofis_sistemi(F,tv,y0,Nh);

u_h(3,2)
u_h(3,3)
% ATTENZIONE:u3,1 è u3,2 perchè gli indici sono sfasati
% (definiti in base a Nh +1)

%% versione con indici esatti
% non funziona, lasciar stare
[t_h_2,u_h_2,it_pf_2] = ei_ptofis_sistemi_v2(F,tv,y0,Nh);

u_h_2(3,1)
u_h_2(3,2)

%% punto 7 _ runge kutta sistemi

[t_h_rk,u_h_rk] = Runge_Kutta_sistemi(F,tv,y0,Nh);
u_h_rk(3,2)
u_h_rk(3,end)
