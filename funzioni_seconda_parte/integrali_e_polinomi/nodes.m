function [x_nod] = nodes(a,b,n, flag)

% funzione per il calcolo dei nodi 
%
% INPUT
% a,b           estremi intervallo
% n             grado polinomiale (i nodi saranno n+1)
% flag          parametro per definire se nodi equispaziati o cgl
%               [1 per nodi equispaziati, 2 per nodi cgl]
% 
% OUTPUT
% x_nod         vettore dei nodi, dim (1x(n+1))

if flag == 1
    h = (b-a) / n;                     
    x_nod = a:h:b;
else 
    if flag == 2
        k = 0:n;                                    %definisco k
        t_nod = -cos(pi*k/n);                       %calcolo i nodi con la formula in [-1,1]

        if(a == -1 && b == 1)
            x_nod = t_nod;
        else
            x_nod = ((b-a)/2)*t_nod + (a+b)/2;      %rimappo i nodi su intervallo generico
        end
end

end