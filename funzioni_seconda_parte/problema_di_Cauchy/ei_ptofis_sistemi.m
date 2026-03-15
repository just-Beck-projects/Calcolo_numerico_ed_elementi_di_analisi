function [t_h,u_h,it_pf] = ei_ptofis_sistemi(F,tv,y0,Nh)
%
% FUNZIONA 
% metodo di Eulero all'indietro con metodo di punto fisso
% per risolvere sistemi di equazioni differenziali ordinarie
% 
% Parametri di ingresso:
% F           Function che descrive il problema di Cauchy. 
%             Funzione vettoriale di due argomenti: f=f(t,y)
% tv          intervallo temporale (0,t_max) - vettore
% y0          Dato iniziale (vettore)
% Nh          numero di sottointervalli
% 
% Parametri di uscita:
% t_h         Vettore degli istanti in cui si calcola la soluzione discreta
% u_h         Vettore della soluzione approssimata agli istanti temporali t_h
% it_pf       Vettore che contiene il numero di iterazioni di punto fisso 
%             effettuate per risolvere l'equazione non lineare ad ogni 
%             istante temporale (tolleranza prefissata)
% valori default: Nmax = 100 e toll = 1e-5;
% oppure Nmax = 1000 e toll = 1e-6;

% inizializzazione

t_h = linspace( tv( 1 ), tv( end ), Nh + 1 ); %vettore degli istanti
                                              % Nh sottointervalli = Nh+1 istanti di tempo
h = ( tv( end ) - tv( 1 ) ) / Nh;             %passo di discretizzazione
m = size(y0,1);                               %dimensioni matrice (per non riscrivere)
                                              % equivalente a scrivere m = length(y0)

u_h = zeros( m, Nh + 1 );                     %ottengo matrice m x(Nh+1)
u_h( :, 1 ) = y0;                             %inserisco condizioni iniziali

% parametri per le iterazioni di punto fisso
nmax=100;
toll=1e-5;

it_pf=zeros(m, Nh + 1);                       %stesse dim di u

for it=2:Nh+1                                   
    
    % inizializzo le variabili per le sottoiterazioni
    u_old=u_h(:,it-1);
    t_n=t_h(it);    
    phi_a = @(u) u_old + h * F( t_n, u );     %funzione di iterazione      

    % sottoiterazioni
    [u_ptofis, it_ptofis] = ptofis_sistemi(u_old, phi_a, nmax, toll);
    u_h(:,it)=u_ptofis(:,end);
    
    % tengo traccia dei valori di it_pf per valutare la convergenza 
    % delle iterazioni di punto fisso
    it_pf(:,it)=it_ptofis;
    
end
end