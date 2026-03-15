function [xv,it] = corde(a,b,x0,nmax,toll,f)

% metodo delle corde per approssimazione dello zero di f
% criterio d'arresto = differenza iterate successive
% 
% INPUT
% a,b       estremi intervallo [a,b]
% x0        valore iniziale
% nmax      numero massimo di iterazioni
% toll      tolleranza 
% f         funzione di cui si vuole calcolare lo zero
% 
% OUTPUT
% xv        vettore soluzioni calcolate ->xvect(end) = sol.def.
% it        numero di iterazioni effettuate

err = toll + 1;
it = 0;
xv = x0;                %vettore in cui salvo tutte le iterazioni
xk = x0;                %valore che sovrascrivo -> (x(k))
qc = (f(b)-f(a))/(b-a); %parametro q del metodo delle corde

if qc == 0
    error(' Arresto per azzeramento di qc');
else
    while (it< nmax && err> toll)
      xk1 = xk - f(xk)/qc;      %iterata k+1
      err = abs(xk1-xk);        %criterio: diff iterate successive
      % err=abs(f(xk1));        %criterio con residuo
      xv = [xv; xk1];
      it = it+1;
      xk = xk1;
   end
end
end