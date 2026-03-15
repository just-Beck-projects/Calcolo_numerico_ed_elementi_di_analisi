%% tde febbraio rifatto

%% 1 - scrittura sistema

clear
clc
m = 1;
c = 2;
k = 17;

A = [(-c/m) (-k/m);
    1 0];
w0 = -7/15;
x0 = 7/3;
y0 = [w0 x0]';
t0 = 0;
tf = 20;
g = @(t) [(7/75)*exp(-t./5).*(391*cos(t)-40*sin(t));...
            0];
f = @(t,y) A*y + g(t);

%% parte 2 - heun_sys + spline

% function [t,u] = heun_sys(f,tv,y0,Nh)
% %
% % [t,u] = heun_sys(f,tv,y0,Nh)
% %
% % metodo di Heun per la risoluzione
% % di sistemi di EDO del primo ordine
% %
% % Parametri di ingresso:
% %
% % f         Function che descrive il problema di Cauchy dichiarata come 
% %           inline o anonymous @. Funzione di due argomenti: f=fun(t,y)
% % tv        Vettore riga per l'intervallo temporale (t_0,t_max) 
% % y0        Dato iniziale, vettore colonna m x 1
% % Nh        Numero di passi temporali di ampiezza h
% %
% % Parametri di uscita:
% % t         Vettore degli istanti in cui si calcola la soluzione discreta
% % u         Matrice della soluzione approssimata agli istanti temporali t
% %           dimensione: m x (Nh+1)
% 
% t = linspace( tv( 1 ), tv( end ), Nh + 1 );     %vettore degli istanti in cui risolvo
% h = ( tv( end ) - tv( 1 ) ) / Nh;               % passo di discretizzazione
% 
% u = zeros( size( y0, 1 ), Nh + 1 );             %inizializzo matrice della soluzione
% u( :, 1 ) = y0;                                 %pongo le condizioni iniziali
% 
% % ciclo for per la risoluzione del sistema
% for n = 1 : Nh
%     u_old = u(:,n);
%     u_s = u_old + h * f( t(n), u_old );
%     u(:, n+1) = u_old + (h/2) * ( f( t(n), u_old ) + f( t(n+1), u_s ) );
% end
% 
% end

% risolvo con heun per sistemi
h = 2e-1;                       %passo di discretizzazione       
Nh = round( tf / h );           %numero di sottointervalli                
tv = [0, tf];                   %intervallo di definizione
[t,u] = heun_sys(f,tv,y0,Nh);

% valori richiesti
% chiede soluzione del vettore intero - cioè approx di x° e x
% y = [x1°, x1]' -> approssimazione di x1 è riga 2
sol_1 = u(:, 2)                %soluzioni a t = 1 (l'indice parte da 0)
sol_2 = u(:, end)              %soluzioni a t = Nh

% i valori sono
% sol_1 = [-0.9506, 2.1952]';
% sol_2 = [-0.0419, 0.0173]';
% (giusti entrambi)

%% spline not a knot 

% chiede di interpolare i dati (un)2
% con n da 0 in poi e step 10
% ciò che ottengo sono i valori di x in corrispondenza del tempo
x_nod = [];     %valori temporali
y_nod = [];     %approssimazioni della funzione
for n = 1:10:Nh
    tempi = t(n);
    val = u(2,n);
    x_nod = [x_nod, tempi];
    y_nod = [y_nod, val];
end

p = spline(x_nod, y_nod, t);                 % spline not-a-knot (matlab)
up = u(2,2:Nh);                              % escludo estremo iniziale di u
pp = p(2:Nh);                                % escludo estremo iniziale della spline
err_c = max(abs(up - pp))                    % errore massimo
% devo escludere estremi -> 0.6108 -> giusto

%% punto 2 - stima algebrica convergenza heun

% soluzioni esatte
y_ex_1 = @(t) 7/3.*exp(-t/5).*((-1/5).*cos(t)-sin(t));
y_ex_2 = @(t) 7/3.*exp(-t/5).*cos(t);

hv = [0.2, 0.1, 0.05, 0.025];             
Eh_1 = [];                       
val_ex_1 = zeros(1, size(t,2));         
e_s_1 = 0;

Eh_2 = [];                       
val_ex_2 = zeros(1, size(t,2));         
e_s_2 = 0;

% calcolo errori prima soluzione
% for j = 1:4
for i = hv
    Nh = round( tf / i );
    [th,u_h] = heun_sys(f,tv,y0,Nh);
    val_ex_1 = y_ex_1(th);
    e_s_1 = max(abs(u_h(1,:)-val_ex_1));
    Eh_1 = [Eh_1, e_s_1];
end
% Eh_1

% calcolo errori seconda soluzione
for i = hv
    Nh = round( tf / i );
    [th,u_h] = heun_sys(f,tv,y0,Nh);
    val_ex_2 = y_ex_2(th);
    e_s_2 = max(abs( u_h(2,:)- val_ex_2));
    Eh_2 = [Eh_2 e_s_2];
end

vettr = zeros(1,2);
Eh = zeros(1,4);

for j = 1:4
    vettr = [Eh_1(j) Eh_2(j)];
    val_nor = norm(vettr);
    Eh(j) = [val_nor];
end

Eh
% Eh_2
% Eh = [0.0746    0.0176    0.0046    0.0012]
%% ordine convergenza 
% stima ordine di convergenza
% Eh = [Eh_1' Eh_2']; -> NON HA SENSO
% si passa direttamente Eh_1
p = 0;
% hv_m = [hv' hv'];
% hv_m = [1e-1, 5e-2, 2.5e-2, 1.25e-2];

for i = 2:4
    p = (log(Eh(i-1)/Eh(i))/log(hv(i-1)/hv(i)));
end
p

% p = 1.9852 -> ma dovrebbe essere 1.9819

% teoria:
% Per il metodo di heun, se la funzione f(t,y) è di classe c3 
% e lipschitziana rispetto al secondo argomento,
% ci si aspetta che il valore dell'errore totale
% sia proporzionale ad una costante C, moltiplicata per h^2.
% Questo vuol dire che l'errore diminuisce in modo proporzionale al
% passo di discretizzazione elevato al quadrato.
% L'esponente a cui si eleva h è l'ordine di convergenza del metodo p.
% Per il metodo di Heun, ci si aspetta che tale valore sia circa 2.
% In questo caso p = 1.9852, dunque in accordo con la teoria.


%% punto 3 - assoluta stabilità heun

% il metodo di heun non è 
% assolutamente stabile per ogni valore di h.
% Per questo moitvo si definisce una funzione di stabilità
% che permette di individuare l'area sul piano complesso
% all'interno della quale è garantita l'assoluta stabilità.
% La presenza di tale area permette di imporre delle condizioni su h.
% In particolare, individuiamo un valore massimo h_max, 
% oltre il quale il metodo non è più a.s.
% Per avere l'assoluta stabilità occorre dunque che h sia compreso
% tra 0 e h_max

% definisco funzione di stabilità
fs_h = @(z) 1 + (z.^2)/2 + z;

% calcolo gli autovalori della matrice A (associata al sistema)
lambda = eig(A);

% definisco la regione di assoluta stabilità
a = 0;
b = 2;
x_dis = linspace (a,b,100000);

% calcolo h_v
%vettore in cui salvo valori di h 
h_m_v_heun = [];

for i = 1:max(size(lambda))
    h_v_heun = x_dis.*lambda(i);                %cerco h*lambda
    for j = 1: max(size(x_dis))
        if abs(fs_h(h_v_heun(j)))-1 < 1e-10     %perchè stab se abs(f(hl))<1
            h_m_t = x_dis(j);                   %salvo temporaneamente h
        end
    end
    h_m_v_heun = [h_m_v_heun h_m_t]; %vettore in cui salvo i possibili valori di h
end
h_max_heun = min(h_m_v_heun)

% h_max_heun= 0.3661,ma dovrebbe essere 0.3662;
% quindi l'assoluta stabilità è garantita
% per h compreso tra 0 e 0.3662

%% punto 4 - theta metodo sistemi

% scrivo funzione che servirà a risolvere sistema nel theta metodo

% function [x_f, it] = ptofis_sistemi(x0, phi, nmax, toll)
% %
% % Metodo delle iterazioni di punto fisso 
% % per sistemi di equazioni non lineari
% %
% % Parametri di ingresso:
% % x0      Iterata iniziale (vettore)
% % phi     Funzione di punto fisso (vettoriale)
% % nmax    Numero massimo di iterazioni
% % toll    Tolleranza sul criterio d'arresto (differenza iterate successive)
% %
% % Parametri di uscita:
% % x_f     matrice contenente tutte le iterate calcolate (l'ultima 
% %         componente e' l'approssimazione del punto fisso di phi).
% %         Una riga per ogni equazione non lineare.
% %         Le colonne invece sono le approssimazioni agli istanti temporali
% % it      Numero di iterazioni effettuate
% %
% 
% % inizializzazione
% err   = 1 + toll;       %per entrare nel while
% it    = 0;              %contatore
% x_f = x0;               %soluzione
% xv = x0;                %vettore per iterazioni
% 
% while (it < nmax && err > toll)
%    xn    = phi(xv);         %valuto la funzione nel vettore
%    err   = norm(xn - xv);   %valuto errore con norma euclidea
%    x_f = [x_f, xn];         %aggiorno soluzione
%    it    = it + 1;          %incremento contatore
%    xv    = xn;              %preparo vettore per nuova iterazione
% end
% 
% end
% 
% function [t_h, u_h, iter_pf] = theta_gen_sys(F,tv,y0,Nh, theta)
% % 
% % theta metodo generico per sistemi di EDO del primo ordine
% % (theta può essere valore qualsiasi compreso tra 0 e 1)
% % 
% % INPUT
% % 
% % F         funzione del problema di Cauchy
% % tv        estremo di integrazione
% % y0        condizione iniziale
% % Nh        numero di sottointervalli
% % theta     parametro del theta metodo
% % 
% % OUTPUT
% % 
% % t_h       vettore degli istanti di tempo
% % u_h       vettore della soluzione discreta
% 
% % inizializzazione variabili
% t_h=linspace(tv(1),tv(end),Nh+1);                                              
% h=(tv(end)-tv(1))/Nh;             
% m=size(y0,1);                              
% u_h = zeros(m, Nh+1);                     
% u_h(:,1) = y0;                             
% iter_pf=zeros(m,Nh+1);         %0 se il metodo è esplicito
% 
% if theta == 0                   %eulero in avanti
%     for n=1:Nh
%         u_old=u_h(:,n);
%         t_old = t_h(n);
%         u_h(:,n+1)=u_old+h*F(t_old,u_old);
%     end
% end
% 
% if theta ~=0
%     nmax=100;
%     toll=1e-5;
%     for it=2:Nh
%         u_old=u_h(:,it-1);
%         F_old=F(t_h(it-1),u_old);
%         t_pf=t_h(it);  
%         phi=@(u) u_old + h *((1-theta)*F_old + theta*F(t_pf,u)) ;
%         [u_pf, it_pf] = ptofis_sistemi(u_old, phi, nmax, toll); 
%         u_h(:,it)=u_pf(:,end);
%         iter_pf(:,it)=it_pf;
%     end
% end
% 
% % end

tv = [0 10];
Nh = round(10/0.2);
theta = 1/3;
% % [t_h_s, u_h_s, iter_pf] = theta_metodo_sys(F,tv,y0,Nh, theta); -> NO
[t_h_s, u_h_s, iter_pf] = theta_gen_sys(f,tv,y0,Nh, theta);

% valori richiesti
v_1 = u_h_s(:, 2)                %soluzione x1 a t = 1 (l'indice parte da 0)
v_2 = u_h_s(:, end-1)            %soluzione x1 a t = Nh
% v_1 = [-0.9065, 2.2107]' -> giusto
% v_2 = [0.1928, -0.3055]' -> no

%% punto 5 - è praticamente newmark

fun = @(t,y,z) -(c/m)*z -(k/m)*y + ((7/75)*exp(-t./5).*(391*cos(t)-40*sin(t))/m);
h = 0.2;
beta = 1/2;
gamma = 1/4;
[u_h, v_h] = newmark(fun, x0, w0, h, tf, beta, gamma);
app_1 = u_h(:,2)
app_2 = u_h(:,end)