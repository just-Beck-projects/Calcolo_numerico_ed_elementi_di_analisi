function [t_h,u_h] = rk_gen_e(f,t_max, y0,h, A1, b, c, s)

% metodo di runge-kutta esplicito
% con numero generico di stadi
% per problema di cauchy scalare
% 
% INPUT
% f     :   funzione del problema di Cauchy f = @(t,y)
% t_max :   istante finale (valore alto a piacere se è infinito)
% y0    :   valore iniziale del problema di Cauchy
% h     :   passo di discretizzazione
% A1    :   matrice dell'array di Butcher
% b     :   vettore riga dell'array di Butcher
% c     :   vettore colonna dell'array di Butcher
% s     :   numero di stadi (scalare)
% 
% OUTPUT
% t_h   :   vettore istanti temporali (1x(Nh+1))
% u_h   :   vettore della soluzione approssimata (1x(Nh+1))

t0=0;
t_h=t0:h:t_max;  
Nh=length(t_h);
u_h = zeros(1,Nh);                     
u_h(1) = y0;    
k = zeros(1,s);

for i=2:Nh
    u_old = u_h(i-1);
    t_old= t_h(i-1);
    for j = 1:s
        a_v = A1(j,:);
        val = dot(a_v',k);
        k(j) = f((t_old + c(j)*h),(u_old + h*val));
    end
    u_h(i) = u_old + h*dot(k,b);
end

end