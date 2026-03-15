%% test interpolazione + quadratura 
% (capitano spesso insieme)

%% appello 1 2021 - integrale con trapezi, su interpolante di grado n

clear
clc

f = @(x) exp(x);
a = -1;
b = 2;
n = 2;
h = (b-a)/n;
x_nod = nodes(a,b,n,1);
f_nod = f(x_nod);
% x_dis = a:0.01:b;
p = polyval(polyfit(x_nod,f_nod,n),[a b]);
% ho 3 nodi, quindi p dev'essere di grado 2
% e valuto agli estremi dell'intervallo

I = (b-a)*(0.5*p(1,1) + 0.5*p(1,2))     %11.6354 -> giusto

% ERRORI DA NON FARE:
% I = trapcomp(a,b,n,p)  -> non conviene, perchè valuta f
% ma p non è una funzione.
% I = h * ( 0.5 * p( 1 ) + sum( p( 2 : n ) ) + 0.5 * p( n + 1 ) )
% no, serve formula semplice

%% appello 2 2021 - spline cubica + trapezi

clear
clc

f = @(x) 1 + (x.^5) + abs(x);
a = -1;
b = 1;
n = 6;
h = (b-a)/n;
x_nod = nodes(a,b,n,1);
f_nod = f(x_nod);
[y_i] = cubicspline(x_nod,f_nod,[a b]); %passare ascisse in cui valutare spline
I = (b-a)*(0.5*y_i(1,1) + 0.5*y_i(1,2))
%  4 -> giusto

%% appello 4 2021 - minimi quadrati di grado 2 + simpson
clear
clc

a = -1;
b = 1; 
f = @(x) x.^2 + abs(x);
n = 4;
x_nod = nodes(a,b,n,1);
f_nod = f(x_nod);
x_dis = a:0.01:b;
p = polyfit(x_nod,f(x_nod),2);                  % minimi quadrati, grado 2
p_f = @(x) p(1).*(x.^2) + p(2).*x + p(3);       %funzione associata al polinomio
I = simpcomp(a,b,n,p_f)                         %simpson
% 1.5810 -> giusto

% % v2
% p_f = polyval(polyfit(x_nod,f(x_nod),2),[a,b]);
% I = simpcomp(a,b,n,p_f)                         %simpson
% così non funziona -> si deve valutare funzione e non è possibile

%% itinere 2021 - interpolazione di gauss con funzione sua + simpson

clear
clc
a = 0;
b = 2;
n = 2;
x_nod = [0, 0.5, 2];
phi_0 = @(x) ((x - x_nod(2)).*(x - x_nod(3)))./((x_nod(1) - x_nod(2)).*(x_nod(1) - x_nod(3)));
% phi_0 = @(x) x.^2 +((-5/2).*x) +1;                 %f costruita a mano
I = simpcomp(a,b,n,phi_0)                          %simpson
% -0.333 -> giusto sia con def che con f costruita a mano