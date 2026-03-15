function [t_h,u_h] = rk2_sistemi_ptofis(f,tv,y0,Nh, A1, b, c)
% 
% funziona, ma non è preciso
% vedi f (rungeKutta generico sistemi)
% 
% A1, b e c = array di Butcher
% A1 matrice
% b vettore riga
% c vettore colonna

% inizializzazione
t_h=linspace(tv(1),tv(end),Nh+1);                                              
h=(tv(end)-tv(1))/Nh;             
m=size(y0,1);                              
u_h = zeros(m, Nh+1);                     
u_h(:,1) = y0;    

nmax=1000;
toll=1e-6;

% ciclo iterativo per calcolare la soluzione
for i=2:Nh+1
    u_old = u_h (:,i-1);
    t_old= t_h(i-1);

    phi1 = @(k1) f(t_old + (c(1,1)*h), u_old + h *((A1(1,1)* k1))); %%+ (A1(1,2)*k2)));
    [k1_v, ~] = ptofis_sistemi(u_old, phi1, nmax, toll);   
    k1(:, i-1) = k1_v(:, end);

    phi2 = @(k2) f (t_old + (c(2,1)*h), u_old +  h *((A1(2,1)* k1(:, i-1))  +(A1(2,2)* k2)));
    [k2_v, ~] = ptofis_sistemi(u_old, phi2, nmax, toll);
    k2(:, i-1) = k2_v(:, end);

    u_h (:,i) = u_old + h*((b(1,1)*k1(:, i-1)) + (b(1,2)*k2(:, i-1))) ;
end
