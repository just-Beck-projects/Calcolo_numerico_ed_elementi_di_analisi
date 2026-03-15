%% test PDE

%% appello 1 2021 - stima errore da h, df centrate
% (non serve applicare algoritmo)

clear
clc

eh1 = 4e-3;
h1 = 1e-3;
h2 = 5e-4;
eh2 = ((h2/h1)^2)*eh1
% 1e-3 -> giusto
% viene da formula eh<= (h^2)/96*df2
% mettendo a sistema le due eq, si ottiene quella

%% appello 1 2021 - applicazione upwind

clear
clc

mu = 1;
eta = 40;
sigma = 0;
N = 9;
a = 0;
b = 1;
h = 0.1;
alpha = 3;
beta = 0;
Peh = abs( eta ) * h / ( 2 * mu );
muh = mu * ( 1 + Peh );
f = @(t,y) 0*t + 0*y;
% [xnodes, u_d] = dirichlet_dtr_upwind(mu, eta, sigma, N, a, b, alpha, beta, f);
% [xnodes, u_d] = dirichlet_dtr_upwind_v2(muh, Peh, eta, sigma, N, a, b, alpha, beta, f);
[xnodes, u_d] = dir_dtr_upwind(mu, eta, sigma, N, a, b, alpha, beta, f);

% xnodes = linspace(a, b, N+2);       %nodi
% h = (b-a)/(N+1);              %passo
% x_v = xnodes(2:end-1);                  %nodi interni per sistema ridotto
% 
% % peclet locale
% Peh = abs(eta)*h/(2*mu);
% muh = mu*(1+Peh);
% 
% % FORMATO SPARSO
% %termine diffusivo
% A = sparse( 1 : N, 1 : N, 2, N, N ) ...
%     + sparse( 2 : N, 1 : N - 1, -1, N, N ) + sparse( 1 : N - 1, 2 : N, -1, N, N ); 
% A = (muh / (h^2)) * A;
% %termine di trasporto
% A = A + (eta / ( 2 * h )) *( ( sparse( 2 : N, 1 : N - 1, -1, N, N ) ...
%     + sparse( 1 : N - 1, 2 : N, 1, N, N ) ));
% % termine di reazione
% A = A + sparse( sigma*eye(N) );
% 
% %FORMATO DIAG
% % A = diag(2*ones(N,1)) - diag(ones(N-1,1), 1) - diag(ones(N-1,1), -1);
% % A = (muh / (h^2)) * A;
% % A = A + (eta / ( 2 * h )) *(diag(zeros(N,1)) + diag(ones(N-1,1), 1) - diag(ones(N-1,1), -1));
% % A = A + sigma*eye(N);
% % 
% % vettore b
% % non compare reazione anche se c'è nel problema
% bv = zeros(size(x_v,2));
% bv = f(0,x_v)';
% bv(1) = bv(1)+alpha*(muh/(h^2)+eta/(2*h));
% bv(end) = bv(end)+beta*(muh/(h^2)-eta/(2*h));
% 
% % soluzione
% u_d = [];
% u_d = A \ bv;
% u_d = [alpha; u_d; beta];

u_d(10,1)

%% appello 1 2021 - approssimazione con differenze finite generiche

clear
clc

% x = 0.5 -> mu = 2 (per come è definita la funzione)
f = @(t,y) 5;
alpha = 0;
beta = 0;
a = 0;
b = 1;
h = 0.5;
N = 1;
mu = 2;
eta = 0;
sigma = 0;
% [xnodes, u_d] = dir_dtr_basic(mu, eta, sigma, N, a, b, alpha, beta, f);
% u_d(2,1)

% espressione delle differenze finite calcolata a mano
% (mu definita a tratti, h = 0.5) 
% mu(x+h/2) = 2; mu(x-h/2) = 1
% u2 = 0; u0 = 0; f(u1) = 5
% sostituisco i valori, ottengo equazione in u1

u2 = 0;
u0 = 0;
u1 = (5*(h^2) - u0 + 2*u2)/3
% 0.4167 -> giusto

%% appello 3 2021 - df centrate, condizioni dirichlet (problema poisson)
clear
clc

f = @(t,y) (2+t).^2;
alpha = 1;
beta = 0;
a = 0;
b = 1;
h = 0.1;
N = 9;
mu = 1;
eta = 0;
sigma = 0;
% [xnodes, u_d] = dir_dtr_basic(mu, eta, sigma, N, a, b, alpha, beta, f);
[xnodes, u_d] = dirichlet_dtr_basic(mu, eta, sigma, N, a, b, alpha, beta, f);
u_d(6,1)
% 1.2862 -> giusto

%% appello 3 2021 - stima errore con upwind

clear
clc

eh1 = 4e-3;
h1 = 1e-4;
h2 = 5e-3;
eh2 = ((h2/h1))*eh1
% no -> 0.2, ma dovrebbe essere 2e-3

%% appello 3 2021 - dirichlet e upwind
clear
clc

f = @(t,y) 0*t * 0*y;
mu = 1;
eta = 40;
a = 0;
b = 1;
alpha = 7;
beta = 0;
sigma = 0;
h = 0.1;
N = 9;
[xnodes, u_d] = dir_dtr_upwind(mu, eta, sigma, N, a, b, alpha, beta, f);    %va
% [xnodes, u_d] = dirichlet_dtr_upwind(mu, eta, sigma, N, a, b, alpha,
% beta, f);     5non va
u_d(10)
% 5.600 -> giusto