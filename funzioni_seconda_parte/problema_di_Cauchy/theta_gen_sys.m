function [t_h, u_h, iter_pf] = theta_gen_sys(F,tv,y0,Nh, theta)
% 
% theta metodo generico per sistemi di EDO del primo ordine
% (theta può essere valore qualsiasi compreso tra 0 e 1)
% 
% INPUT
% 
% F         funzione del problema di Cauchy
% tv        estremo di integrazione
% y0        condizione iniziale
% Nh        numero di sottointervalli
% theta     parametro del theta metodo
% 
% OUTPUT
% 
% t_h       vettore degli istanti di tempo
% u_h       vettore della soluzione discreta

% inizializzazione variabili
t_h=linspace(tv(1),tv(end),Nh+1);                                              
h=(tv(end)-tv(1))/Nh;             
m=size(y0,1);                              
u_h = zeros(m, Nh+1);                     
u_h(:,1) = y0;                             
iter_pf=zeros(m,Nh+1);         %0 se il metodo è esplicito

if theta == 0                   %eulero in avanti
    for n=1:Nh
        u_old=u_h(:,n);
        t_old = t_h(n);
        u_h(:,n+1)=u_old+h*F(t_old,u_old);
    end
else
    nmax=100;
    toll=1e-5;
    for n=2:Nh
        u_old=u_h(:,n-1);
        F_old=F(t_h(n-1),u_old);
        t_pf=t_h(n);  
        phi=@(u) u_old + h *((1-theta)*F_old + theta*F(t_pf,u)) ;
        [u_pf, it_pf] = ptofis_sistemi(u_old, phi, nmax, toll); 
        u_h(:,n)=u_pf(:,end);
        iter_pf(:,n)=it_pf;
    end
end

end