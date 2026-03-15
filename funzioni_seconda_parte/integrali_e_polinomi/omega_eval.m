function [omega_n, omega_v] = omega_eval(a,b, n, x_nod)

% funzione per calcolare omega
% (polinomio che serve per valutare errore di interpolazione)
% [in teoria da usare per nodi cgl, non equispaziati]
% 
% INPUT
% a,b           estremi intervallo
% n             grado polinomio / numero sottointervalli
%               (numero nodi n+1)
% 
% OUTPUT
% omega_v       vettore del valore di omega nei nodi
% omega_n       punto in cui omega_v ha valore massimo (scalare)

pol_x = 0;      %variabile di passaggio per salvare i dati
syms x;         %variabile simbolica(omega è un polinomio)
omega = 1;      %inizializzo omega (1 perchè poi serve produttoria)

% calcolo omega con la definizione (polinomio, cioè funzione)
for i = 1:n+1
    pol_x = x - x_nod(i);
    omega = omega*pol_x;
end

% creo vettore omega_v, in cui valuto la funzione omega
% sull'intervallo int
int = a:0.01:b;             %intervallo
dim = size(int,2);
omega_v = zeros(dim,1);     %inizializzo il vettore

% valuto omega_v nei punti di int
for i = 1:dim
    omega_v(i) = subs(omega,int(i));
end

% trovo il massimo di omega_v
omega_n = max(abs(omega_v));

end