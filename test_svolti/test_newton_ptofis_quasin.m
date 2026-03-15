%% test newton + ptofis + quasinewton

% template applicazione newton
clear
clc
f = @(x) exp(x./8) -1;
ordine = 1;
[df] = deriva(f, ordine);
toll = 1e-6;
mol = 1;
nmax = 100;
x0 = 1;
[xvect,it] = newton(x0,nmax,toll,f,df,mol);
% calcolo errore
err = abs(xvect(end)-alpha); 

%% itinere 21 - stimap newton - teorico

% applico newton -> passo vettore iterate a stimap -> stimo p -> NO

% guardo f -> lo zero da approssimare ha molteplicità 2
% applicando newton semplice a zero multiplo, p = 1 -> non serve fare altro

%% itinere 21 - calcolo errore Newton - teorico

% non serve applicare newton
% residuo = abs(f(x(k)))) -> conosco f(x)
% ->ricavo x sostituendo nella funzione -> [exp(x(k))/8 -1 = 1e-4]
% quindi x(k) = 8*1e-4 -> alpha = 0 
% err = abs(x(k) - alpha) = x(k) = 8*1e-4

%% itinere 21 - applicazione ptofis 
clear
clc
phi = @(x) x.*(x.^2 -3.*x +3);
x0 = 1.90;
toll = 1e-6;
nmax = 3;           %x(3) -> nmax = 3 -> NON si incrementa indice
[succ, it] = ptofis(x0, phi, nmax, toll);
succ(end)           %ultima componente vettore = sol. approx
% 1.0581 -> ok

%% itinere 21 - convergenza ptofis con parametro

% per essere certi della convergenza, abs(dphi)<1
clear
clc

gamma = 0;
y = sym('gamma');
phi = @(x) 1/2.*((x-y).^2);
dphi = deriva(phi,1);

alpha = (y+1-sqrt(1+2*y));
dphi(y,alpha)  %non scrivere 'gamma', ma 'y' (altrimenti non funziona)
% abs(dphi(y,alpha))<1->non serve scrivere disequazione,non la risolve

% risoluzione a mano: 
% abs(1 - (2*gamma + 1)^(1/2))<1
% vuol dire -> (1 - (2*gamma + 1)^(1/2))<1 -> gamma>-1/2
% e anche (-1 + (2*gamma + 1)^(1/2))<1 -> gamma<3/2
% quindi -1/2<gamma<3/2

%% itinere 22 - Newton per stima errore, conoscendo l'errore -??
% continuare dopo
clear
clc
alpha = 0;
f = @(x) exp(3*x)-1;
err_k = 1e-2;

%% itinere 22 - metodo di Steffensen

clear
clc

f = @(x) exp(-4*x)-2*x;
x0 = 1;
nmax = 100;
toll = 1e-2;
[xv,it] = steffensen(x0,nmax,toll,f);
it          %9 = giusto
xv(end)     %0.2135 = giusto

%% itinere 22 - applicazione ptofis

clear
clc
phi = @(x) x - (9/2)*log(x/3);
x0 = 2;
toll = 1e-6;
nmax = 4;           %x(4) -> nmax = 4 -> NON si incrementa indice
[succ, it] = ptofis(x0, phi, nmax, toll);
succ(end)           %ultima componente vettore = sol. approx
% 2.9291 -> ok

%% itinere 22 - parametri convergenza ptofis - teorico
% DA FARE
% nel dettaglio: i parametri da trovare sono gli estremi 
% dell'intervallo [a,b], che assicurano unicità dello zero alpha
% [cioè convergenza globale nell'intervallo]
% in altre parole : trovare a,b tali che
% abs(phi(a)-phi(b))<= L*abs(a-b)
% con L tra 0 e 1, che dovrebbe essere max(abs(dphi(x)))

clear
clc
% syms a;
% syms b;
% a>4 || a == 4;
% b<8 || b == 8;
% x_dis = a:b;
x_dis = 4:0.01:8;
phi = @(x) x - (140/11)*(exp((x/7)-1)-1);
dphi = deriva(phi,1);
alpha = 7;
% plot(x_dis, phi(x_dis))
% hold on
plot(x_dis,dphi(x_dis))     %il max è in 4 -> L = 4 ->no, dev'essere <1
% L = max(abs(dphi(x_dis)));  %anche qui L>1, non va bene

% eqn1=dphi(x_dis)>-1;
% eqn2=dphi(x_dis)<1;
% eqns = [eqn1 eqn2];
% S = solve(eqns,'ReturnConditions',true);
% scritto così NON funziona

% dphi_alpha1 = simplify(subs(dphi, x_dis, alpha));
% dis1 = dphi_alpha1 < 1;
% sol1 = solve(dis1, gamma, 'ReturnConditions', true);
% dis2 = dphi_alpha1 > - 1;
% sol2 = solve(dis2, gamma, 'ReturnConditions', true);
% non funziona perchè subs riceve in input solo scalari

dis1 = dphi(x_dis)< 1;
sol1 = solve(dis1, [a b], 'ReturnConditions', true);
dis2 = dphi(x_dis) > - 1;
sol2 = solve(dis2, [a b], 'ReturnConditions', true);

%% itinere 23 - numero iterazioni minimo (kmin) bisez

clear
clc

% err_k <= err_stim_k 
% [err_k è l'errore effettivo, err_stim è quello stimato, al passo k]
% err_stim_k = (b-a)/(2^(k+1));

% quindi kmin > log2((abs(b-a))/toll) - 1
a = 0;
b = 5;
toll = 1e-3;
kmin = ceil(log2((abs(b-a))/toll) - 1)

%% itinere 23 - applicazione newton per punto di minimo
% riportando iterate in dati punti
% devo derivare due volte e riportare lo zero della derivata

clear
clc

f = @(x) (x^4/4) + (x^2/2) -3*x + 5;
[df] = deriva(f, 1);
[d2f] = deriva(f, 2);
toll = 1e-6;
mol = 1;
nmax = 100;
x0 = 0;
[xvect,it] = newton(x0,nmax,toll,df,d2f,mol);
format long
xvect(2)            %elemento 1
xvect(3)            %elemento 2
xvect(6)            %elemento 5
% valori corretti
%% itinere 23 - applicazione newton modificato

clear
clc
f = @(x) sin((pi/3).*x).*((x-3).^2);
ordine = 1;               %per derivata prima
[df] = deriva(f, ordine);
toll = 1e-6;
mol = 3;                  %ricavata a mano da funzione
nmax = 100;
x0 = 4;
[xvect,it] = newton(x0,nmax,toll,f,df,mol);
format short
xvect(2)        %elemento 1 -> 2.8482, giusto
xvect(3)        %elemento 2 -> 3.0004, giusto

%% v2 stesso test, senza calcolare m a mano

clear
clc
f = @(x) sin((pi/3)*x)*((x-3)^2);
ordine = 1;               %per derivata prima
[df] = deriva(f, ordine);
toll = 1e-6;
alpha = 3;
[mol] = trovam(f, alpha);
nmax = 100;
x0 = 4;
[xvect,it] = newton(x0,nmax,toll,f,df,mol);
format short
xvect(2)        %elemento 1 -> 2.8482, giusto
xvect(3)        %elemento 2 -> 3.0004, giusto

%% itinere 23 - stima ordine di convergenza (stimap) ptofis
% LINEARE -> |dphi(alpha)|<1
% QUADRATICA -> dhpi(alpha)=0; d2phi(alpha) =\=0

clear
clc

phi = @(x) x -1/3*(1 - exp(1-3*x));
dhpi = deriva(phi,1);
d2phi = deriva(phi,2);
alpha = 1/3;

% valuto prima se conv. quadratica
dhpi(alpha)         %vale 0
d2phi(alpha)        %vale 3, quindi =\=0
% convergenza quadratica garantita -> p = 2

%% itinere 23 - DA FARE

clear
clc

gamma = 0;
y = sym('gamma');
phi = @(x) y*((x^2) -4*x -5) +5;
dphi = deriva(phi,1);

alpha = 5;
dphi(y,alpha)  %non scrivere 'gamma', ma 'y' (altrimenti non funziona)

eqn1=6*y>-1;
eqn2=6*y<1;
eqns = [eqn1 eqn2];
S = solve(eqns,y,'ReturnConditions',true)

% risoluzione della disequazione non funziona

%% v2 stesso test - no
clear
clc
syms x gamma;
phi = gamma*((x^2) -4*x -5) +5;
% gamma > -1/2; % intervallo imposto dalla traccia
alpha1 = 5 % 1 di 2 punti fissi di phi(x)
% derivative(@(x)phi, 1)
% dphi = deriva(@(x)phi,1);
dphi = gamma*(2*x-4);
dphi_alpha1 = simplify(subs(dphi, x, alpha1));
% Risolvo |phi(alpha1)'| < 1:
dis1 = dphi_alpha1 < 1;
sol1 = solve(dis1, gamma, 'ReturnConditions', true);
dis2 = dphi_alpha1 > - 1;
sol2 = solve(dis2, gamma, 'ReturnConditions', true);
sol1.conditions & sol2.conditions % Qui "gamma" è chiamato "x"
% stesso e identico risultato, forse conviene fare a mano

%% v3 stesso test - no

syms x gamma;
phi =  gamma*((x^2) -4*x -5) +5;; % funzione di iterazione
% gamma > -1/2; % intervallo imposto dalla traccia
alpha1 = 5; % 1 di 2 punti fissi di phi(x)
% derivative(@(x)phi, 1)
dphi = deriva(@(x)phi,1);
dphi = -gamma*(2*x-4);
dphi_alpha1 = simplify(subs(dphi, x, alpha1));
% Risolvo |phi(alpha1)'| < 1:
dis1 = dphi_alpha1 < 1;
sol1 = solve(dis1, gamma, 'ReturnConditions', true);
dis2 = dphi_alpha1 > - 1;
sol2 = solve(dis2, gamma, 'ReturnConditions', true);
sol1.conditions & sol2.conditions % Qui "gamma" è chiamato "x"
% Risp = -1/2 < gamma < 3/2

%% itinere 24 - applicazione bisez per massimo

clear
clc
a = 1.5;
b = 3.5;
toll = 1e-4;
f = @(x) x.*sin(x);
df = deriva(f,1);
[xvect,it] = bisez(a,b,toll,df);
xvect(end)          %2.0287 ->ok
it                  %14 ->ok 

%% itinere 24 - newton modificato

clear
clc

f = @(x) (exp(x)-1).*(x.^2);
ordine = 1;               %per derivata prima
df = deriva(f, ordine);
alpha = 0;
% mol = trovam(f, alpha);
mol = 3;
x0 = 1.5;
toll = 1e-6;
nmax = 100;
[xvect,it] = newton(x0,nmax,toll,f,df,mol);
% format short
xvect(2)        %elemento 1 -> 0.3552 -> ok
xvect(3)        %elemento 2 -> 0.0210 -> ok
it              % 5 -> ok

% valori riportati con trovam = -0.0264, 0.0090, 12
% per qualche motivo, m = 4 dalla funzione
% ma, calcolando a mano, m = 3 e risultati giusti
% PROMEMORIA -> ricontrollare trovam

%% itinere 24 -stimap newton da iterate + stima molteplicità

clear
clc
alpha = 7;
x4 = 6.675;
x5 = 6.800;
x6 = 6.900;
x7 = 6.980;
xvect = [x4 x5 x6 x7];
[p,c] = stimap(xvect);
p(end)

% p = 1 -> newton converge con 1 se zero multiplo 
% quindi m >1 sicuramente

%  formula di m
% m(k) = (x(k-1) - x(k-2))/((2*x(k-1)) -x(k) - x(k-2));
m6 = (x5 -x4)/(2*x5 -x6 -x4)
m7 = (x6 - x5)/(2*x6 - x7 -x5)
% m = 5

%% itinere 2024 - algoritmo che approssima sqrt(19) + stimap
% ricavato adattando metodo di newton

clear
clc
toll = 1e-6;
x0 = 4;         %vicino a sqrt(19) = 4.3589
nmax = 1000;

err = toll + 1;
it = 0;
xvect = x0;
xv = x0;

while (it< nmax && err> toll)
   if xv == 0
      error(' Arresto per azzeramento di x');
   else
      xn = 1/2*(xv + 19/xv);
      err = abs(xn-xv);
      xvect = [xvect; xn];
      it = it+1;
      xv = xn;
   end
end

xvect(end)              % 4.3589 -> è sqrt(19) -> converge
[p,c] = stimap(xvect);
p(end)                  %ordine di convergenza 2

%% appello 4 2024 - applicazione secanti

clear
clc
xstart = [4 3];
nmax = 1000;
toll = 1e-6;
fun = @(x) (x-2).*exp(x);
[xvect,it]=secanti(xstart,nmax,toll,fun);
xvect(4)        %iterata 3 ->  2.4095 -> ok
xvect(5)        %iterata 4 ->  2.1979 -> ok

%% appello 4 2024 - stimap + m newton -da errori
% simile a iterate, ma p si stima con formula diretta (non stimap)
% e con m invece stessa formula

clear
clc
e1 = 1/100;
e2 = 3/400;
e3 = 9/1600;
xvect = [e1 e2 e3];
p= (log(e2/e1))/(log(e3/e2))        %vale 1-> ok

% m(k) = (x(k-1) - x(k-2))/((2*x(k-1)) -x(k) - x(k-2));
m = (e2 -e1)/(2*e2 -e3 -e1)         %vale 4 -> ok

%% appello 4 2024 - newton sistemi

clear
clc
x0 = [0.5; 1.5];
nmax = 2;
toll = 1e-6;
mol = 1;
F = @(x) [exp(x(1))+(x(2))-2;
            (x(1).*x(2))+(x(2).^2)-1];
Jf = @(x,y) [exp(x(1)) 1;
            (x(2)) (x(1)+2.*x(2))];
[x_f,it] = newton_sys(x0,nmax,toll,F,Jf,mol);
x_f(:,end)