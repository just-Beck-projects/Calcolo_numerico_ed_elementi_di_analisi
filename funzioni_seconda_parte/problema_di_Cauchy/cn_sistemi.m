function [t_h, u_h, iter_pf] = cn_sistemi(F,tv,y0,Nh)

% METODO DI CRANK NICOLSON PER SISTEMI LINEARI
% 
% INPUT
% F         funzione vettoriale
% tv        intervallo temporale
% y0        valore iniziale
% Nh        numero di sottointervalli
% 
% OUTPUT
% t_h       vettore istanti di tempo
% u_h       matrice con soluzione
% iter_pf   matrice iterazioni di punto fisso


% inizializzazione
t_h=linspace(tv(1),tv(end),Nh+1);   %vettore istanti di tempo                                            
h=(tv(end)-tv(1))/Nh;               %passo di discretizzazione             
m=size(y0,1);                              
u_h = zeros(m, Nh+1);               %matrice con soluzione                    
u_h(:,1) = y0;                      %condizioni iniziali    

% parametri per iterazioni di punto fisso
nmax=100;
toll=1e-5;
iter_pf=zeros(m,Nh+1);

for n=2:Nh
    u_old=u_h(:,n-1);
    F_old=F(t_h(n-1),u_old);
    t_pf=t_h(n);  
    phi=@(u) u_old + 0.5*h *(F_old + F(t_pf,u)) ;
    [u_pf, it_pf] = ptofis_sistemi(u_old, phi, nmax, toll); 
    u_h(:,n)=u_pf(:,end);
    iter_pf(:,n)=it_pf;
end

end