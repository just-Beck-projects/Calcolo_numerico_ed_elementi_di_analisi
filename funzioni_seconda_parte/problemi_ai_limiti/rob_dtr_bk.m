function [xnodes, u_d] = rob_dtr_bk(mu, eta, sigma, N, a, b, alpha, beta, f, p)
% 
% funzione per la risoluzione di problemi ai limiti
% condizioni di dirichlet e neumann, diffusione-trasporto-reazione
% (condizioni di robin)
% senza upwinding
% 
% u'' = differenze finite centrate per derivata seconda
% u' = differenze finite all'indietro per derivata prima
% 
% INPUT
% mu            coefficiente del problema di diffusione
%               (si passa con segno positivo anche se ha sempre - davanti)
% eta           coefficiente del problema di trasporto
% sigma         coefficiente del problema di reazione
% N             numero di nodi -1, senza considerare gli estremi
% a,b           estremi dell'intervallo
% alpha, beta   condizioni agli estremi 
%               [alpha = Dirichlet, beta = Neumann]
% f             funzione del problema ai limiti [a destra di =]
% p             ordine di accuratezza richiesto
%               [p=1 corrisponde a differenze centrate, p=2 a decentrate]
% 
% OUTPUT
% u_d           soluzione (vettore colonna, Nx1)
% xnodes        vettore dei nodi, 1x(N+2)
%               [include i nodi agli estremi, per valutazione errore]
    
% inizializzo
xnodes = linspace( a, b, N + 2 );       %nodi
h = ( b - a ) / ( N + 1 );              %passo
x_v = xnodes(2:end);                    %nodi interni per sistema ridotto + ultimo

% FORMATO SPARSO
%termine diffusivo
A = sparse( 1 : N+1, 1 : N+1, 2, N+1, N+1 ) ...
    + sparse( 2 : N+1, 1 : N, -1, N+1, N+1 ) + sparse( 1 : N, 2 : N+1, -1, N+1, N+1 ); 
A = (mu / (h^2)) * A;
%termine di trasporto
A = A + (eta / ( 2 * h )) *( ( sparse( 2 : N+1, 1 : N, -1, N+1, N+1 ) ...
    + sparse( 1 : N, 2 : N+1, 1, N+1, N+1 ) ));

% termine di reazione
A = A + sparse( sigma*eye(N+1) );

%FORMATO DIAG
% A = diag(2*ones(N+1,1)) - diag(ones(N,1), 1) - diag(ones(N,1), -1);
% A = (mu / (h^2)) * A;
% A = A + (eta / ( 2 * h )) *(diag(zeros(N+1,1)) + diag(ones(N,1), 1) - diag(ones(N,1), -1));
% A = A + sigma*eye(N+1);

if p == 1
    % A(N,N+1)= (-mu / (h^2))+(eta/(2*h));
    A(N+1,N) = -mu/h;
    A(N+1,N+1) = mu/h;
end
if p == 2
    A(N+1,N) =(-2*mu)/h;
    A(N+1, N+1) =(3*mu)/(2*h);
    % A(N, N+1) = (-mu/(h^2) + eta/(2*h));
    A(N+1, N-1) = mu/(2*h);
end




% vettore b
% non compare reazione anche se c'è nel problema
bv = zeros(size(x_v,2));
bv = f(0,x_v)';
bv( 1 ) = bv( 1 ) + alpha * ( mu / (h^2) + eta / ( 2 * h ) );
bv( end ) = beta;

% soluzione
u_d = [];
u_d = A \ bv;
u_d = [alpha; u_d];

end