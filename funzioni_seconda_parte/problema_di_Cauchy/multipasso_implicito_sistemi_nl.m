function [t_h,u_h, iter] = multipasso_implicito_sistemi_nl(A, g, tv, y0, Nh)
% dovrebbe funzionare per funzioni non lineari
t_h = linspace(tv(1),tv(end),Nh+1);           %vettore degli istanti
                                              % Nh sottointervalli = Nh+1 istanti di tempo
h = (tv(end) - tv(1))/Nh;                     %passo di discretizzazione
m = size(y0,1);                               %dimensioni matrice 
                                              % equivalente a scrivere m = length(y0)
u_h = zeros( m, Nh + 1 );                     %ottengo matrice m x(Nh+1)
u_h( :, 1 ) = y0;                             %inserisco condizioni iniziali

iter = [];

% parametri per le iterazioni di punto fisso
nmax=100;
toll=1e-5;
it_ptofis=zeros(m, Nh + 1);                                 %stesse dim di u
phi_a = @(u) u_h( :, 1 ) + h *(A*u_h(:,2) + g(t_h(2)));     %funzione di iterazione      

% sottoiterazioni
[u_ptofis, it_ptofis] = ptofis_sistemi(u_h( :, 1 ), phi_a, nmax, toll);
u_h(:,2)=u_ptofis(:,end);

iter = [tv(1) it_ptofis(end)];

for n = 2: Nh-1
    u_old = u_h(:,n);
    u_old_old = u_h(:,n-1);
    it_pf=zeros(m, Nh + 1); 
    phi_b = @(u) 4/3*u_old - 1/3*u_old_old + ...
        2/3*h*(A*u + g(t_h(n+1)));
    [u_pf, it_pf] = ptofis_sistemi([u_old_old, u_old], phi_b, nmax, toll);
    u_h(:,n+1) = u_pf(:,end);
    iter = [iter, it_pf(end)];
end

end
