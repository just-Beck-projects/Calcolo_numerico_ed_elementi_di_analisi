%% test EDO

%% appello 1 2021 - metodo ea, u(1) in funzione di h
clear
clc

f = @(t,y) -sqrt((17*y)./(17+(t.^2)));      %funzione del problema di Cauchy
% t_max = 10;                               %istante finale (non serve)
y_0 = 9;                                    %condizioni iniziali
t_0 = 0;                                    %istante iniziale
% [t_h,u_h] = eulero_avanti(f,t_max,y_0,h);

% da testo f:
% u_h(it)=u_old+h*f(t_h(it-1),u_old);
% a noi serve u_1, quindi t_h è t0 (cioè 0),
% u_old è y0
fun = f(t_0, y_0);

syms h
u1 = y_0 + h*fun
% u1 = 9-3h  -> giusto

%% appello 2 2021 - ei, u(1) in funzione di h
% con ptofis non va
% clear
% clc
% 
% f = @(t,y) -t*y;                            %funzione del problema di Cauchy
% % t_max = 10;                               %istante finale (non serve)
% y_0 = 5;                                    %condizioni iniziali
% t_0 = 0;                                    %istante iniziale
% % non serve chiamare ei
% 
% u_old=y_0;        %cioè y0
% t_pf=t_0;    
% 
% syms h 
% syms y1 
% 
% n = 1;
% t1 = n*h;
% 
% phi= u_old + h * f( t1, u_old );
% 
% % eqn=y1==1-h^(y_0)*y1;
% % S=solve(y1)
% 
% N_max=100;
% toll=1e-5;
% phi= @(u) u_old + h * f( t_pf, u );
% [u_pf, it_pf] = ptofis(u_old, phi, N_max, toll);
% % err   = 1 + toll;
% % it    = 0;
% % succ  = u_old;
% % xv    = u_old;
% % while (it < N_max && err > toll)
% %    xn    = phi(xv);
% %    err   = abs(xn - xv);
% %    succ = [succ; xn];
% %    it    = it + 1;
% %    xv    = xn;
% % end
% 
% u_1=u_pf(end)

%% v2- non va
% 
% clear
% clc
% 
% n=1;
% syms h
% syms y1
% f=@(t,y) -t.*y;
% t1=n*h;
% % y1=y0+h*f(t1,y1);
% eqn=y1==1-h^3*y1;
% S=solve(eqn);
% S

%% v3 - no
% 
% clear
% clc
% 
% f = @(t,y) -t*y;                          
% y_0 = 5;                                    
% t_0 = 0;
% 
% syms h
% syms y1
% 
% n = 1;
% t1 = n*h;
% % y1 = y_0+h*f(t1, y1);
% y1 = 5 + h*(-h*y1);
% eqn = y1== 1-h^2*y1;
% S = solve(eqn)
% 5/h^2 

%% v4 - ei, u(1) in funzione di h, versione che funziona

clear
clc

f = @(t,y) -t*y;                          
y_0 = 5;

% t1 = n*h; n = 1;
% y1 = y_0 + h*f(t1,y1)
% ma f(t1,y1) = -1*h*y1 
% quindi y1 = y_0 +h*(-h*y1) 
% risolvendo a mano: y1 (1+h^2) = y_0
% quind y1 = y_0 / (1+h^2)
% in questo caso quindi il risultato è  5/ (1+h^2)

%% appello 2 2021 - stima y1 con rk generico (dato array di butcher)

clear
clc

f = @(t,y) -(t+1).*(y.^2);
t0 = 0;
y0 = 9;
h = 0.1;
n = 100; %ci chiede prima approssimazione
A1 = [ 0 0; 1 0];
b = [1/2 1/2];
c = [0 1]';
% [t_h,u_h] = rk2_espl(f,1000,y0,h, A1, b, c);
% u_h(1,2)
% 4.9054 -> giusto

% s = 2;
% [t_h,u_h] = rk_gen_e(f,1000, y0,h, A1, b, c, s);
% u_h(1,2)
% 4.9054 -> giusto

%% appello 2 2021 - eulero indietro (ei) per sistemi, F lineare

clear
clc
tv = [0; 1];
y0 = [9 3]';
h = 0.1;
% Nh = ( tv( end ) - tv( 1 ) ) / h;
Nh = 10;
A = [-2 1; 2 -3];
F = @(t,y) A*y;
[t_h,u_h,it_pf] = ei_ptofis_sistemi(F,tv,y0,Nh);
u_h(:,end)
% [2.7679, 2.5605]' -> giusto

%% appello 2 2021 - leap frog

clear
clc

mu = 2;
t_max = 100;
y0 = 10;
w0 = 0;
h = 0.1;
[u_h, v_h] = leapfrog(mu, y0, w0, h, t_max);
u_h(2)          %9.900 -> giusto
u_h(3)          %9.6020 -> giusto

%% appello 3 2021 - metodo heun, u(1) in funzione di h

clear
clc

f = @(t,y) -(1+t)*y;                          
y_0 = 2;
t0 = 0;
syms h
n = 1;
t_max = n*h;
% t1 = n*h; n = 1;
% y1 = y0 + h/2 *( f(t0,y0) + f(t1,y0 + h*f(t0,y0)))
% v1 = f(t0,y_0);  %-2
% 
% quindi y1 = y0 + h/2*(-2 + f(n*h, -2*h))
% v2 = f(n*h, (2-2*h));
% che vale (2*h - 2)*(h + 1)
% 
% quindi y1 = y0 + h/2*(-2 + (2*h - 2)*(h + 1))
y1 = simplify(y_0 + h/2*(-2 + (2*h - 2)*(h + 1)))
% h^3 - 2*h + 2 -> giusto
