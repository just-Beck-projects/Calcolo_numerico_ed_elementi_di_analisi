function [xk,it, p_scal, p_m] = conjgrad_it_p(A,b,x0,nmax,toll)
%
% [xk,it] = conjgrad_it(A,b,x0,nmax,toll)
%
% Metodo del gradiente coniugato (non precond.) per risolvere Ax = b
% che restituisce anche le direzioni di discesa
%
% Parametri di ingresso:
% A          Matrice quadrata ( n x n ) del sistema lineare Ax = b
% b          Termine noto, vettore colonna
% x0         Iterata iniziale, vettore colonna
% nmax       Numero massimo di iterazioni
% toll       Tolleranza sul criterio d'arresto (residuo normalizzato)
%
% Parametri di uscita:
% xk         Matrice contenente tutte le iterate (vettori approssimanti x)
%            xk = [ x0, x1, x2, ... ] dimensione ( n x ( it + 1 ) )      
% it         Numero di iterazioni effettuate
% p_scal     vettore delle direzioni di discesa(scalari ad ogni iterazione)
%            (vettore riga di dimensioni (1 x (it+1))
% p_m        matrice delle direzioni di discesa(vettori ad ogni iterazione)
%            p_m = [p0, p1, p2...] dimensione ( n x ( it + 1 ) )

x = x0;
r = b - A*x0;
p = r;
xk = x0;

res_norm = norm(r) / norm(b);
p_m = p;
p_scal = norm(p);

it = 0;
while it < nmax && res_norm > toll
    it = it + 1;
    
    alpha = (p' * r) / (p' * A * p);
    x = x + alpha * p;
    r = r - alpha * A * p;
    beta = (p' * A * r) / (p' * A * p);
    p = r - beta * p;

    p_m = [p_m, p];
    p_scal = [p_scal, norm(p)];
    
    res_norm = norm(r) / norm(b);
    xk = [xk, x];
end