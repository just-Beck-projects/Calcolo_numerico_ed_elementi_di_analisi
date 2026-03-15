function [x_f, it] = ptofis_sistemi(x0, phi, nmax, toll)
%
% Metodo delle iterazioni di punto fisso 
% per sistemi di equazioni non lineari
%
% Parametri di ingresso:
% x0      Iterata iniziale (vettore)
% phi     Funzione di punto fisso (vettoriale)
% nmax    Numero massimo di iterazioni
% toll    Tolleranza sul criterio d'arresto (differenza iterate successive)
%
% Parametri di uscita:
% x_f     matrice contenente tutte le iterate calcolate (l'ultima 
%         componente e' l'approssimazione del punto fisso di phi).
%         Una riga per ogni equazione non lineare.
%         Le colonne invece sono le approssimazioni agli istanti temporali
% it      Numero di iterazioni effettuate
%

% inizializzazione
err   = 1 + toll;       %per entrare nel while
it    = 0;              %contatore
x_f = x0;               %soluzione
xv = x0;                %vettore per iterazioni

while (it < nmax && err > toll)
   xn    = phi(xv);         %valuto la funzione nel vettore
   err   = norm(xn - xv);   %valuto errore con norma euclidea
   x_f = [x_f, xn];         %aggiorno soluzione
   it    = it + 1;          %incremento contatore
   xv    = xn;              %preparo vettore per nuova iterazione
end

end
