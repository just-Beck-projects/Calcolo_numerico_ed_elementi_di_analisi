function [xnodes, u_d] = dir_dtr_basic(mu, eta, sigma, N, a, b, alpha, beta, f)
% 
% funzione per la risoluzione di problemi ai limiti
% condizioni di dirichlet, diffusione-trasporto-reazione
% senza upwinding
% 
% u'' = differenze finite centrate per derivata seconda
% u' = differenze finite centrate per derivata prima
% 
% INPUT
% mu            coefficiente del problema di diffusione
%               (si passa con segno positivo anche se ha sempre - davanti)
% eta           coefficiente del problema di trasporto
% sigma         coefficiente del problema di reazione
% N             numero di nodi -1, senza considerare gli estremi
% a,b           estremi dell'intervallo
% alpha, beta   condizioni di Dirichlet agli estremi
% f             funzione del problema ai limiti [a destra di =]
% 
% OUTPUT
% u_d           soluzione (vettore colonna, Nx1)
% xnodes        vettore dei nodi, 1x(N+2)
%               [include i nodi agli estremi, per valutazione errore]
    
% inizializzo
xnodes = linspace( a, b, N + 2 );       %nodi
h = ( b - a ) / ( N + 1 );              %passo
x_v = xnodes(2:end-1);                  %nodi interni per sistema ridotto

% FORMATO SPARSO
%termine diffusivo
A = sparse( 1 : N, 1 : N, 2, N, N ) ...
    + sparse( 2 : N, 1 : N - 1, -1, N, N ) + sparse( 1 : N - 1, 2 : N, -1, N, N ); 
A = (mu / (h^2)) * A;
%termine di trasporto
A = A + (eta / ( 2 * h )) *( ( sparse( 2 : N, 1 : N - 1, -1, N, N ) ...
    + sparse( 1 : N - 1, 2 : N, 1, N, N ) ));
% termine di reazione
A = A + sparse( sigma*eye(N) );

%FORMATO DIAG
% A = diag(2*ones(N,1)) - diag(ones(N-1,1), 1) - diag(ones(N-1,1), -1);
% A = (mu / (h^2)) * A;
% A = A + (eta / ( 2 * h )) *(diag(zeros(N,1)) + diag(ones(N-1,1), 1) - diag(ones(N-1,1), -1));
% A = A + sigma*eye(N);

    
% vettore b
% non compare reazione anche se c'è nel problema
bv = zeros(size(x_v,2));
bv = f(0,x_v)';
bv( 1 ) = bv( 1 ) + alpha * ( mu / (h^2) + eta / ( 2 * h ) );
bv( end ) = bv( end ) + beta * ( mu / (h^2) - eta / ( 2 * h ) );

% soluzione
u_d = [];
u_d = A \ bv;
u_d = [alpha; u_d; beta];

end

% NOTA SUL numero di nodi N

% gli indici vanno da 0 a N+1
% quindi i nodi totali sono N+2
% i nodi senza estremi sono esattamente N
% h si calcola dividendo per (N+1)
% [la formula è (b-a)/(N+1)]
% (si può usare per controllare)

% es: ho 11 nodi, inclusi gli estremi
% vuol dire che devo passarne 9 alla funzione
% e che devo calcolare h dividendo per 10