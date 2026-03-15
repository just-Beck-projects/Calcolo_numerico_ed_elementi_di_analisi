function [x_f,it] = newton_sys(x0,nmax,toll,F,Jf,mol)
% 
% FUNZIONA
% Metodo di newton 
% per sistemi di equazioni non lineari
% 
% Parametri di ingresso:
% xv          Iterata iniziale (vettore)
% nmax        Numero massimo di iterazioni
% toll        Tolleranza sul criterio d'arresto (diff. iter. succ.)
% (si deve calcolare la norma perchè sono vettori)
% F, Jf       funzione vettoriale (F) e Jacobiana (derivata)
% mol         Molteplicità assegnata allo zero. Se assegnato, permette di 
%             applicare il metodo di Newton modificato. Default: mol = 1
%
% Parametri di uscita:
% x_f        matrice contenente tutte le iterate calcolate 
%            le righe sono le funzioni
%            le colone sono i valori di x a ogni iterazione
%            (quindi (1,end) è la sol della prima equazione, e così via)         
% it         Numero di iterazioni effettuate

if (nargin == 5)
    mol = 1;        %newton normale, anzichè modificato
end

err = toll + 1;
it = 0;
x_f = [];           %inizializzo soluzione
xv = x0;            %inizializzo vettore che mi servirà nel ciclo

while (it< nmax && err> toll)
      Jfi = Jf(xv);
      Fi = (-F(xv));
      detJfi = det(Jf(xv));
   if detJfi== 0
      error(' Arresto per azzeramento del determinante della jacobiana');
   else
      delta = Jfi\Fi;                
      xn = xv + mol*delta;
      err = norm(abs(xn-xv));
      x_f = [x_f xn];           
      it = it+1;
      xv = xn;
   end
end

if (it < nmax)
    fprintf(' Convergenza al passo k : %d \n',it);
    for i = 1: length(F)+1
    fprintf(' Radice %d calcolata       : %-12.8f \n',i, x_f(i,end));
    end
else
    fprintf(' E` stato raggiunto il numero massimo di passi k : %d \n',it);
end

end