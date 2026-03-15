function [t,u] = heun_sys(f,tv,y0,Nh)
%
% [t,u] = heun_sys(f,tv,y0,Nh)
%
% metodo di Heun per la risoluzione
% di sistemi di EDO del primo ordine
%
% Parametri di ingresso:
%
% f         Function che descrive il problema di Cauchy dichiarata come 
%           inline o anonymous @. Funzione di due argomenti: f=fun(t,y)
% tv        Vettore riga per l'intervallo temporale (t_0,t_max) 
% y0        Dato iniziale, vettore colonna m x 1
% Nh        Numero di passi temporali di ampiezza h
%
% Parametri di uscita:
% t         Vettore degli istanti in cui si calcola la soluzione discreta
% u         Matrice della soluzione approssimata agli istanti temporali t
%           dimensione: m x (Nh+1)

t = linspace( tv( 1 ), tv( end ), Nh + 1 );     %vettore degli istanti in cui risolvo
h = ( tv( end ) - tv( 1 ) ) / Nh;               % passo di discretizzazione

u = zeros( size( y0, 1 ), Nh + 1 );             %inizializzo matrice della soluzione
u( :, 1 ) = y0;                                 %pongo le condizioni iniziali

% ciclo for per la risoluzione del sistema
for n = 1 : Nh
    u_old = u(:,n);
    u_s = u_old + h * f( t(n), u_old );
    u(:, n+1) = u_old + (h/2) * ( f( t(n), u_old ) + f( t(n+1), u_s ) );    
end

end