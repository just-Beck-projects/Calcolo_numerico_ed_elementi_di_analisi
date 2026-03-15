function [t_h, u_h, iter_pf] = theta_gen(f,t_max,y0,h, theta)
% 
% theta metodo generico per problemi di Cauchy scalari
% (theta può essere valore qualsiasi compreso tra 0 e 1)
% 
% INPUT
% 
% f         funzione del problema di Cauchy
% t_max     estremo di integrazione
% y0        condizione iniziale
% h         passo di discretizzazione
% theta     parametro del theta metodo
% 
% OUTPUT
% 
% t_h       vettore degli istanti di tempo
% u_h       vettore della soluzione discreta

% inizializzazione variabili
t0=0;
t_h=t0:h:t_max;
Nh=length(t_h);
u_h=zeros(1,Nh);
u_h(1)=y0;
iter_pf=zeros(1,Nh);         %0 se il metodo è esplicito

N_max=100;
toll=1e-5;
for it=2:Nh
    if theta == 0
        u_old=u_h(it-1);
        t_old = t_h (it-1);
        u_h(it)=u_old+h*f(t_old,u_old);
    else
        u_old=u_h(it-1);
        f_old=f(t_h(it-1),u_old);
        t_pf=t_h(it);  
        phi=@(u) u_old + h *((1-theta)*f_old + theta*f(t_pf,u)) ;
        [u_pf, it_pf] = ptofis(u_old, phi, N_max, toll); 
        u_h(it)=u_pf(end);
        iter_pf(it)=it_pf;
    end
end
end