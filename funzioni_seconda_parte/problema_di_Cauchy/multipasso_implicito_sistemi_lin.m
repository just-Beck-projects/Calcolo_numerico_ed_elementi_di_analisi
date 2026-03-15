function [t_h,u_h] = multipasso_implicito_sistemi_lin(A, tv, y0, Nh)
% 
% metodo multipasso a 2 passi [bdf2]
% per la risoluzione di sistemi di EDO del primo ordine
% con funzione lineare (es: A*y)
% 
% INPUT
% 
% A             Matrice presente nella funzione (a destra dell'uguale)
% tv            Intervallo temporale (0,t_max) - vettore
% y0            Dato iniziale (vettore)
% Nh            Numero di sottointervalli
% 
% OUTPUT
% 
% t_h           Vettore degli istanti in cui si calcola la soluzione discreta
% u_h           Vettore della soluzione approssimata agli istanti temporali t_h

% inizializzazione variabili
t_h = linspace(tv(1),tv(end),Nh+1);           %vettore degli istanti
                                              % Nh sottointervalli = Nh+1 istanti di tempo
h = (tv(end) - tv(1))/Nh;                     %passo di discretizzazione
m = size(y0,1);                               %dimensioni matrice 
                                              % equivalente a scrivere m = length(y0)
u_h = zeros(m, Nh+1);                         %ottengo matrice m x(Nh+1)

% calcolo i passi iniziali
u_h(:,1) = y0;                                %passo 0
u_h(:,2) = (eye(m) - h*A)\u_h(:,1);           %passo 1

% calcolo il resto dei passi
for n = 2: Nh
    u_old = u_h(:,n);
    u_old_old = u_h(:,n-1);
    u_h(:,n+1) = (eye(m) - (2/3*h*A))\(4/3*u_old - 1/3*u_old_old);
end

end

% NOTA
% 
% eventualmente cambiare i parametri