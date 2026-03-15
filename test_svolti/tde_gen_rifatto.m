%% tde gennaio 2025 rifatto

%% 1 - scrittura sistema

clear
clc

A = [-2 -20 1 3; ...
    1 0 0 0;...
    0 1 -1 -14;...
    0 0 1 0];
g = @(t) [(-1/4)*exp(-t./4).*(22*cos(2*t)-16*sin(2*t)-114*(cos(2*t).^2)+96*sin(4*t)+57);...
           0;...
          (157*cos(2*t)-16*sin(2*t)-64*(cos(2*t).^2)+32).*(1/4)*exp(-t./4).*1/2; ...
            0];
f = @(t,y) A*y + g(t);
y0 = [-1 4 -1/2 2]';
t0 = 0;
tf = 10;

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
h = 1e-1;                       %passo di discretizzazione       
Nh = round( tf / h );           %numero di sottointervalli                
tv = [0, tf];                   %intervallo di definizione
[t,u] = heun_sys(f,tv,y0,Nh);

% valori richiesti
% chiede (u1)2 e (unh)2 -> componente 2(riga) e 1 + nh colonna (rispett)
% y = [x1°, x1, x2°, x2]' -> approssimazione di x1 è riga 2
sol_1 = u(2, 2)                %soluzioni a t = 1 (l'indice parte da 0)
sol_2 = u(2, end)              %soluzioni a t = Nh

% i valori sono
% sol_1 = [3.5812]; 
% sol_2 =[-0.2327];
% (giusti entrambi)

%% spline not a knot 

% chiede di interpolare i dati (un)2
% con n da 0 in poi e step 5
% ciò che ottengo sono i valori di x in corrispondenza del tempo
x_nod = [];     %valori temporali
y_nod = [];     %approssimazioni della funzione
for n = 1:5:Nh
    tempi = t(n);
    val = u(2,n);
    x_nod = [x_nod, tempi];
    y_nod = [y_nod, val];
end

p = spline(x_nod, y_nod, t);                 % spline not-a-knot (matlab)
up = u(2,2:Nh);                              % escludo estremo iniziale di u
pp = p(2:Nh);                                % escludo estremo iniziale della spline
err_c = max(abs(up - pp))                    % errore massimo
% se conto estremi -> 1.5317 -> non si trova
% se escludo estremi -> 1.2355 -> giusto

%% punto 3 - stima algebrica convergenza heun

% soluzioni esatte
x1_ex = @(t) 4*(cos(4*t)).*exp(-t./4);
% x2_ex = @(t) 2*(cos(2*t)).*exp(-t./4);  %questo non serve perchè chiede solo x1

hv = [1e-1, 5e-2, 2.5e-2, 1.25e-2];       %vettore dei passi
Eh_1 = [];                                %inizializzo vettore degli errori, sol. 1
val_ex_1 = [];                            %inizializzo vettore delle soluzioni esatte, sol. 1
e_s_1 = 0;

% INUTILE
% Eh_2 = [];                                %inizializzo vettore degli errori, sol. 2
% val_ex_2 = [];                            %inizializzo vettore delle soluzioni esatte, sol. 2
% e_s_2 = 0;

% calcolo errori prima soluzione
for i = hv
    Nh = round( tf / i );
    [th,u_h] = heun_sys(f,tv,y0,Nh);
    val_ex_1 = x1_ex(th);
    e_s_1 = max(abs( u_h(2,:)- val_ex_1));
    Eh_1 = [Eh_1 e_s_1];
end
Eh_1
% VALORI SBAGLIATI CHE USCIVANO PRIMA:
% Eh_1 = [4.853748957625816   4.848062059252787   4.846711336505191   4.846380084864826]; 

% VALORI ESATTI DI ORA:
% Eh_1 = [0.2766    0.0709    0.0177    0.0044];

% INUTILE
% % calcolo errori seconda soluzione
% for i = hv
%     Nh = round( tf / i );
%     [th,u_h] = heun_sys(f,tv,y0,Nh);
%     val_ex_2 = x2_ex(th);
%     e_s_2 = max(abs( u_h(3,:)- val_ex_2));
%     Eh_2 = [Eh_2 e_s_2];
% end
% Eh_2
% Eh_1 = [4.202541405897951   4.196170016580117   4.190393172376061   4.189027070445784];
%% ordine convergenza 
% stima ordine di convergenza
% Eh = [Eh_1' Eh_2']; -> NON HA SENSO
% si passa direttamente Eh_1
p = 0;
% hv_m = [hv' hv'];
hv_m = [1e-1, 5e-2, 2.5e-2, 1.25e-2];

for i = 2:4
    p = (log(Eh_1(i-1)/Eh_1(i))/log(hv_m(i-1)/hv_m(i)));
end
p

% VALORE SBAGLIATO DI PRIMA -> p = -0.0011

% VALORE GIUSTO DI ORA -> p = 2.0012

% teoria:
% Per il metodo di heun, se la funzione f(t,y) è di classe c3 
% e lipschitziana rispetto al secondo argomento,
% ci si aspetta che il valore dell'errore totale
% sia proporzionale ad una costante C, moltiplicata per h^2.
% Questo vuol dire che l'errore diminuisce in modo proporzionale al
% passo di discretizzazione elevato al quadrato.
% L'esponente a cui si eleva h è l'ordine di convergenza del metodo p.
% Per il metodo di Heun, ci si aspetta che tale valore sia circa 2.
% In questo caso p = 2.0012, dunque in accordo con la teoria.


%% punto 4 - assoluta stabilità heun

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

% h_max_heun= 0.3165;
% quindi l'assoluta stabilità è garantita
% per h compreso tra 0 e 0.3165

%% punto 5 - theta metodo sistemi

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
Nh = round(10/0.1);
theta = 1/4;
% % [t_h_s, u_h_s, iter_pf] = theta_metodo_sys(F,tv,y0,Nh, theta); -> NO
[t_h_s, u_h_s, iter_pf] = theta_gen_sys(f,tv,y0,Nh, theta);

% valori richiesti
v_1 = u_h_s(2, 2)                %soluzione x1 a t = 1 (l'indice parte da 0)
v_2 = u_h_s(2, end-1)            %soluzione x1 a t = Nh
% 3.7450 e -0.2180 -> simili ma non esatti
