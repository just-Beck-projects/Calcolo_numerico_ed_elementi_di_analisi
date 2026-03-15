function [xk,it, p_m, p_scal, res_m, res_scal, alpha_l, beta_l] = conjgrad_gen(A,b,P,x0,nmax,toll)
%
% funziona, ma potrebbe esserci qualche problema con i residui
% 
% [xk,it] = conjgrad_it(A,b,x0,nmax,toll)
%
% Metodo del gradiente coniugato (non precond.) per risolvere Ax = b
% che restituisce anche le direzioni di discesa
%
% Parametri di ingresso:
% A          Matrice quadrata ( n x n ) del sistema lineare Ax = b
% b          Termine noto, vettore colonna
% P          matrice quadrata (precondizionatore)
%            [se non c'è, la funzione assegna P = I]
% x0         Iterata iniziale, vettore colonna
% nmax       Numero massimo di iterazioni
% toll       Tolleranza sul criterio d'arresto (residuo normalizzato)
%
% Parametri di uscita:
% xk         Matrice contenente tutte le iterate (vettori approssimanti x)
%            xk = [ x0, x1, x2, ... ] dimensione ( n x ( it + 1 ) )      
% it         Numero di iterazioni effettuate
% p_m        matrice delle direzioni di discesa(vettori ad ogni iterazione)
% p_scal     vettore delle direzioni di discesa(scalari ad ogni iterazione)
% res_m      matrice dei residui (vettori ad ogni iterazione)
% res_scal   vettore dei residui(scalari ad ogni iterazione)
% alpha_l    lista dei parametri alpha ad ogni iterazione
% beta_l     lista dei parametri beta ad ogni iterazione
% 
% (vettori di scalari come vettori riga, di dim 1x(it+1))
% (matrici di dim (n x(it+1)))
% sostituire con ~ se alcuni parametri in uscita non sono necessari

if nargin == 5
    P = eye(size(A));       %se il metodo è non precondizionato      
end

x = x0;
r = b - A*x0;       %residuo
z = P\r;            %residuo precondizionato
p = z;              %direzioni di discesa
xk = x0;            %inizializzo la soluzione

p_m = p;
p_scal = norm(p);

res_norm = norm(r) / norm(b);

res_m = r;
res_scal = res_norm;

alpha_l= [];
beta_l = [];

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

    p_m = [p_m, p];
    p_scal = [p_scal, norm(p)];

    res_m = [res_m, r];
    res_scal = [res_scal, res_norm];

    alpha_l= [alpha_l, alpha];
    beta_l = [beta_l, beta];
    
end