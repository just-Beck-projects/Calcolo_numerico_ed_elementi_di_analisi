function [xk,it] = conjgrad_precond(A,b, P, x0,nmax,toll)
% 
% (dovrebbe funzionare)
% 
% Metodo del gradiente coniugato precondizionato per risolvere Ax = b
%
% INPUT:
% A          Matrice quadrata ( n x n ) del sistema lineare Ax = b
% b          Termine noto, vettore colonna
% P          matrice quadrata (precondizionatore)
% x0         Iterata iniziale, vettore colonna
% nmax       Numero massimo di iterazioni
% toll       Tolleranza sul criterio d'arresto (residuo normalizzato)
%
% OUTPUT:
% xk         Matrice contenente tutte le iterate (vettori approssimanti x)
%            xk = [ x0, x1, x2, ... ] dimensione ( n x ( it + 1 ) )      
% it         Numero di iterazioni effettuate

x = x0;
r = b - A*x0;
z = P\r;
p = z;
xk = x0;

res_norm = norm(r) / norm(b);
it = 0;
while it < nmax && res_norm > toll
    it = it + 1;
    y = A*p;
    alpha = (z' * r) / (y' * p);
    x = x + alpha * p;
    r = r - alpha * y;
    z = P\r;
    beta = (y' * z) / (y' * p);
    p = z - beta * p;
    
    res_norm = norm(r) / norm(b);
    xk = [xk, x];
end

end