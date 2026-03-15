%% problema di Poisson in 2d

[ X, Y, U ] = Poisson_Dirichlet_diff_finite_5punti( mu, f, g, Omega, hx, hy )

% devo passare:
% coefficiente di diffusione mu
% forzante f (equazione con u'') + g (funzione delle cond. di dirichlet)
% omega = vettore con estremi del dominio rettangolare [a, b, c, d]
% hx  e hy= passi lungo x e lungo y

% ottengo:
% matrici delle coordinate dei nodi (X e Y)
% matrice delle soluzioni approssimate (U)

% funzionamento algoritmo: ?

%% creare griglia con coordinate dei punti
% e fare grafico 3d

uex= @(x, y) sin(pi*x).*sin(2*pi*y);    %funzione esempio
h = 1e-1;                               %passo
xvect = a:h:b;                          %discretizzazione x
yvect = c:h:d;                          %discretizzazione y
[Xplot, Yplot] = meshgrid(xvect, yvect);%creo griglia 
%creo grafico 3d - soluzione esatta
surf(Xplot, Yplot, uex(Xplot, Yplot), 'Lines','no')
xlabel('x')
ylabel('y')
zlabel('u_{ex}(x, y)');

%% grafico 3d soluzione approssimata + errore

% grafico 3d sol- approx
[ X, Y, U ] = Poisson_Dirichlet_diff_finite_5punti( mu, f, g, Omega, hx, hy ); 
figure
surf(X, Y, U)
xlabel('x')
ylabel('y')
zlabel('u_{h}')

% errore
hvect = 0.1*2.^[0:-1:-4];
errvect = zeros(size(hvect));

for i = 1:length(hvect)
    h = hvect(i); 
    [ X, Y, U ] = Poisson_Dirichlet_diff_finite_5punti( mu, f, g, Omega, h, h ); 
    errvect(i) = max(max((abs(U - uex(X, Y) )))); 
end
figure
loglog(hvect, errvect, 'o-', 'LineWidth', 2, 'MarkerSize', 10)
hold on
loglog(hvect, hvect, 'k--', 'LineWidth', 2, 'MarkerSize', 10)
loglog(hvect, hvect.^2, 'k-.', 'LineWidth', 2, 'MarkerSize', 10)
legend('errore', 'lineare', 'quadratico', 'location', 'best')
grid on
xlabel( ' h [log]' );
ylabel( 'err [log]')

