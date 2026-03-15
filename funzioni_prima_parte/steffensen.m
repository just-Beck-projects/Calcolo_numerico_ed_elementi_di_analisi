function [xv,it] = steffensen(x0,nmax,toll,f)

% metodo di Steffensen per l'approssimazione dello zero della funzione.
% criterio d'arresto basato sul residuo (abs(f(x)))
%
% INPUT
% x0        valore iniziale
% nmax      numero massimo di iterazioni
% toll      tolleranza (residuo)
% f         funzione di cui si cerca lo zero
% 
% OUTPUT
% xv        vettore soluzioni calcolate -> soluzione: xv(end)
% it        numero di iterazioni

% iterata steffensen:
% x(k+1) = x(k) - (f(x(k))^2)/(f(x(k)+f(x(k)))-f(x(k)))

err = toll + 1; %entro nel while
it = 0;
xv = x0;        %vettore in cui salvo tutte le iterazioni
xk = x0;        %valore che sovrascrivo -> (x(k))

while (it< nmax && err> toll)
   fx = f(xk);                      %f(x(k))
   if fx == 0
      error(' Arresto per azzeramento di f');
   else
      temp = xk + fx;
      fd = f(temp);                  %per semplificare espressione al den.
      xk1 = xk - (fx^2)/(fd-fx);     %espressione steffensen
      err = abs(f(xk1));             %errore basato su residuo, f(x(k+1))
      % err = abs(xk1-xk);           %errore se arresto su diff iterate successive
      xv = [xv; xk1];
      it = it+1;
      xk = xk1;                      %scrivo così per avanzare
   end
end

end