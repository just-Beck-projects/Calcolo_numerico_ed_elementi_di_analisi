%% riassunto completo seconda parte

%% INTERPOLAZIONE

clear
clc
%  n = grado polinomio, numero intervalli
%  n+1 = numero nodi
f = @(x) sqrt(x + sin(2*pi*x) + 3);
a = -1;
b = 1;
n = 5;                        
h = (b-a)/n;
% x_nod = nodes(a,b,n,1);     %equispaziati
% x_nod = nodes(a,b,n,2);     %cgl
f_nod = f(x_nod);
% x_dis = a:0.01:b;

% TIPI DI INTERPOLAZIONE
p = polyval(polyfit(x_nod,f_nod,n),x_dis)     % lagrange, grado n
p = interp1(x_nod,f(x_nod), x_dis)            % lineare a tratti (grado 1, n int)
p = cubicspline(x_nod,f(x_nod), x_dis)        % spline cubica naturale (f da aprire)
p = spline(x_nod,f(x_nod), x_dis)             % spline not-a-knot (matlab)
p = polyval(polyfit(x_nod,f(x_nod),1),x_dis)  % minimi quadrati, grado 1
p = polyval(polyfit(x_nod,f(x_nod),2),x_dis)  % minimi quadrati, grado 2
p = polyval(polyfit(x_nod,f(x_nod),4),x_dis)  % minimi quadrati, grado 4

% CALCOLO ERRORE (y_dis = f(x_dis))
err_c = abs(f_nod - p);                       %errore calcolato (uguale per tutti i tipi)
err_max_c = max(err_c);                       %in norma infinito

% STIMA ERRORE
% su nodi equispaziati:
df = deriva(f, (n+1));
err_s = (1/(4*(n+1)))*(((b-a)/n)^(n+1))*(max(abs(df(x_dis))));
% su nodi CGL:
df = deriva(f, (n+1));
[omega_n, ~] = omega_eval(a,b, n, x_nod);
e_s = (1/factorial(n+1))*omega_n*(max(abs(df(x_dis))));

dp = polyder(p);        %derivata del polinomio interpolante (con polyfit)

p = polyfit(x_nod,y_nod,1);                     %retta di regressione (1)

% COSTANTE DI LEBESGUE
leb_eq = (2^(n+1))/(exp(1)*n*(log(n)+0.5));     %equispaziati:instabile per n grande
leb_cgl = (2/pi)*(log(n)+a) + pi/(72*(n^2));    %cgl : stabile anche per n grande

%% MINIMI QUADRATI NON LINEARI E RETI NEURALI

% TEMPLATE COSTRUZIONE GRADIENTE ED HESSIANA
% per f di due variabili, con syms, ottenendo function handles
clear
clc
syms x y;
Phi_s = 3*x.^2 + y.^2 -x./4 -y./6 +exp(-2*x.*y);    %funzione
% 
d_Phi_x = diff(Phi_s, x, 1);
d_Phi_x = matlabFunction(d_Phi_x);
d_Phi_y = diff(Phi_s, y, 1);
d_Phi_y = matlabFunction(d_Phi_y);
GradPhi_s = @(x,y) [d_Phi_x; d_Phi_y];
% 
d2_Phi_x = diff(Phi_s, x, 2);
d2_Phi_x = matlabFunction(d2_Phi_x);
d2_Phi_y = diff(Phi_s, y, 2);
d2_Phi_y = matlabFunction(d2_Phi_y); 
d_Phi_xy = diff(d_Phi_x, y, 1);
d_Phi_xy = matlabFunction(d_Phi_xy);
% d_Phi_yx = diff(d_Phi_y, x, 1);   %in alternativa
% d_Phi_yx = matlabFunction(d_Phi_yx);
HessPhi_s = @(x,y) [d2_Phi_x, d_Phi_xy;
                    d_Phi_xy, d2_Phi_y];
% 
% eventualmente:
% Phi_s = matlabFunction(Phi_s);
% 
% ATTENZIONE:
% non si possono costruire gradphi e hessphi come array di funzioni
% [nel senso che Matlab dà errore]
% quindi conviene scrivere esplicitamente le componenti di vettore e
% matrice
% 
% definire phi,  gradphi, hessphi come sopra -> applicare syms,
% ma scrivere grad + hess a mano (array di funzioni non funzionano)
% ATTENZIONE agli spazi in grad + hess: 
% o metterli tutti o non metterne nessuno
% [es. NON scrivere (6*y -1/4 -2) -> SI:  (6*y - 1/4 - 2)]

% ESERCIZIO SVOLTO SU GAUSS-NEWTON
% (hessiana e gradiente non si calcolano -> semplificazioni)
clear
clc

d = 1;              %diametro
a = 0.8;            %distanza assiale
U = 1;              %valore vero di U (cioè w(1))
A = 20;             %valore vero di A (cioè w(2))
f = @(x,w) (d*w(1)./a).*exp((-w(2).*((x./a).^2)));          %funzione da def. (u)
r = @(x,y,w) y - f(x,w);                                    %residuo, da def
%jacobiana del residuo (ATTENZIONE ALLE PARENTESI)
Jr =  @(x,y,w) [-(d./a).*exp(-w(2).*(x./a).^2), ...
                (d*w(1)./a).*exp(-w(2).*(x./a).^2).*(x./a).^2];
% dati da passare:
w_true = [U,A]';
x_nod = nodes(-0.5,0.5,49,1);                               %49 perchè qui n = n+1
x_nod = x_nod';
y_nod = f(x_nod,w_true);
% applicazione gauss-newton
w0 = [2,2]';
toll = 1e-6;
maxit = 1000;
[w_vect, it] = gauss_newton(x_nod, y_nod, r, Jr, w0, toll, maxit);
it                                                          %numero iterazioni
w_vect(:,end)                                               %soluzione approssimata

%% FUNZIONI DA USARE RETI NEURALI
% FUNZIONI FORNITE / IMPLEMENTATE
y = act_fn(x, type);            %funzione con cui scegliere funzione di attivazione
% casi possibili: 'Sigmoid' ~ 'Tanh' ~ 'ReLU'

y = dact_fn(x, type);           %funzione che deriva la funzione di attivazione
% casi possibili: 'Sigmoid' ~ 'Tanh' ~ 'ReLU'

[y_hat, h, z] = nn_forward(x,params,activation_fn);     %rete neurale con feed-forward
% INPUT -> X [vettore input rete] 
% + parametri [pesi e bias, ordine: w1-b1-w2-b2]
% + stringa [scelta tra 'Sigmoid' ~ 'Tanh' ~ 'ReLU'] - poi richiama act_fn
% OUTPUT -> y_hat [vettore output rete, cioè approssimazione di f]
% + h e z (hidden states e pre-attivazioni)

% praticamente funzione di back-propagation
[loss, grads] = nn_backward(y, y_hat, x, h, z, params, activation_fn);
% INPUT -> y [funzione di partenza esatta] + y_hat [output rete, f approx]
% + x[input rete] + h e z [hidden states e pre-attivazioni]
% + parametri [pesi e bias, ordine: w1-b1-w2-b2]
% + stringa [scelta tra 'Sigmoid' ~ 'Tanh' ~ 'ReLU'] - poi richiama act_fn
% OUTPUT: loss [funzione di perdita o errore]
%  + grads [gradienti di back-propagation, calcolati ricorsivamente]

% metodo del gradiente stocastico
[params] = sgd_step(params, grads, lr);
% INPUT -> parametri della rete (inizializzati casualmente) 
% + gradienti (ottenuti con nn_backward) + learning rate
% OUTPUT -> parametri ottimizzati, che minimizzano la loss function
% [tramite sgd - cioè calcolando gradienti
% di singoli elementi del training set ad ogni passo]

% funzione per selezionare minibatch (sottoinsieme dati training set)
[x_minibatch, y_minibatch] = get_minibatch(x_data,y_data,minibatch_size);
% passo dati in input, output e dimensione del batch che voglio
% ottengo in e out del minibatch

% adam_step (da capire durante esercizio)
[params, m, v] = adam_step(params, grads, m, v, lr, beta1, beta2, it);

%% ESERCIZIO SVOLTO RETI NEURALI - COPIA INCOLLA

% INIZIALIZZAZIONE PARAMETRI
clear
clc

% opzioni activation_fn : 'Sigmoid' ~ 'Tanh' ~ 'ReLU'
activation_fn = 'Sigmoid';                  %stringa f di attivazione rete neurale
f = @(x) x.*(sin(4.*pi.*x))+(x.^2);         %f da approssimare
maxit = 5e4;                                %numero massimo di iterazioni training

% inizializzo parametri specifici per Adam
lr = 2e-2;
beta1 = .8;
beta2 = .8;
m = {0*W1, 0*b1, 0*W2, 0*b2};
v = {0*W1, 0*b1, 0*W2, 0*b2};

%inizializzo input x 
% (devo sceglierne 100 casuali da distibuzione uniforme in [0,1]
n_train = 100;
x_train = rand(1,n_train);
y_train = f(x_train);

% dimensioni input, output e hidden
d_in = 1;               %rete neurale a singolo strato
d_out = 1;
d_hidden = 20;          %dimensione hidden layer

% inizializzazione weights matrices e bias vectors 
W1 = 2*sqrt(d_in)*rand(d_hidden, d_in)-sqrt(d_in);
b1 = 2*sqrt(d_in)*rand(d_hidden, 1)-sqrt(d_in);
W2 = 2*sqrt(d_hidden)*rand(d_out, d_hidden)-sqrt(d_hidden);
b2 = 2*sqrt(d_hidden)*rand(d_out, 1)-sqrt(d_hidden);
params = {W1, b1, W2, b2};      %vettore parametri inizializzato

minibatch_size = 32;            %dim minibatch da estrarre

% FOR CON MINIBATCH - ma randsize dà errore
for i = 1:maxit
    [x_minibatch, y_minibatch] = get_minibatch(x_train,y_train,minibatch_size);
    [y_hat, h, z] = nn_forward(x_minibatch,params,activation_fn);
    [~, grads] = nn_backward(y_minibatch, y_hat, x_minibatch, h, z, params, activation_fn);
    lr = (1e-2)*((0.9)^(i/maxit));          %learning rate da traccia
    % [params] = sgd_step(params, grads, lr); %gradiente stocastico
    % [params, m, v] = adam_step(params, grads, m, v, lr, beta1, beta2, i); %adam
end

% FOR SENZA MINIBATCH
for i = 1:maxit
    [y_hat, h, z] = nn_forward(x_train,params,activation_fn);
    [~, grads] = nn_backward(y_train, y_hat, x_train, h, z, params, activation_fn);
    lr = (1e-2)*((0.9)^(i/maxit));          %learning rate da traccia
    % [params] = sgd_step(params, grads, lr); %gradiente stocastico
    % [params, m, v] = adam_step(params, grads, m, v, lr, beta1, beta2, i); %adam
end

%% INTEGRAZIONE / QUADRATURA
% NOTAZIONE
% [N o M = numero sottointervalli (per formule composite)]
% [f = funzione da integrare]
% [a,b = estremi intervallo di integrazione]

% FORMULE SEMPLICI
x_m = (a+b)/2; 
I = (b-a)*f(x_m);                         %punto medio
I = (b-a)*(0.5*f(a) + 0.5*f(b));          %trapezio
x_m = (a + b)/2; 
I = ((b-a)/6)*(f(a) + 4*f(x_m) + f(b));   %simpson

% FORMULE COMPOSITE
I = pmedcomp(a,b,N,f);      %punto medio
I = trapcomp(a,b,N,f);      %trapezio
I = simpcomp(a,b,N,f);      %simpson
I = gausscomp(a,b,N,f);     %quadratura di gauss-legendre

%NODI GAUSS-LEGENDRE
[z,p] = zplege(n,a,b);
%z = vettore dei nodi di quadratura
% p = vettore dei pesi di quadratura

% PASSAGGIO DA H A N/M E VICEVERSA
h = (b-a)/n;        %passo di discretizzazione
n = (b-a)/h;        %numero di sottointervalli

% STIMA ERRORE - FORMULE SEMPLICI
% df2 = deriva(f,2);
% df4 = deriva(f,4);
err_s = ((b-a)^3/24)*df2;        %punto medio semplice
err_sc = (-(b-a)^3/12)*df2;      %trapezio semplice
err_sc = (-(b-a)^5/2880)*df4;    %simpson semplice

% STIMA ERRORE - FORMULE COMPOSITE [SE CONOSCO H]
% df2 = deriva(f,2);
% df4 = deriva(f,4);
err_sc = ((b-a)/24)*(h^2)*df2;       %punto medio composita
err_sc = (-(b-a)/12)*(h^2)*df2;      %trapezio composita
err_sc = (-(b-a)/2880)*(h^4)*df4;    %simpson composita

% [SE CONOSCO N (O M - NUMERO SOTTOINTERVALLI)]
% df2 = deriva(f,2);
% df4 = deriva(f,4);
err_sc = (((b-a)^3)/24)*(n^2)*df2;       %punto medio composita
err_sc = (-((b-a)^3)/12)*(n^2)*df2;      %trapezio composita
err_sc = (-((b-a)^5)/2880)*(n^4)*df4;    %simpson composita

% [SE CONOSCO M E p (ORDINE DI ACCURATEZZA)]
p = 2;
e1 = 1e-1;
M1 = 10;
M2 = 100;
e2 = ((M1/M2)^p)*e1
% formula: ((M1)^p)*e1 = ((M2)^p)*e2
% inversa(se chiede numero minimo di intervalli):
M2 = ((e1/e2)^(1/p))*M1 
% --> p = 2 per pmedcomp e trapcomp; 4 per simpson

%SE DEVO CALCOLARE p
base = M1/M2;
val = e1/e2;
% p = log_(M1/M2)[e1/e2]
% log_a(b) = log_c(b)/log_c(a)
p = abs(log(val)/log(base))

% ESATTEZZA r E ACCURATEZZA p:
%  r = grado di esattezza 
% -> se r = 2, errore nullo per polinomi fino a quel grado
% (in altre parole: integrazione esatta per polinomi fino a grado r)
% p = ordine di accuratezza
% -> se p = 2, l'errore è proporzionale ad H^2

% --> r = 1 per pmed e trap, 3 per simpson, n+1 per newton-cotes pari,
% n per newton-cotes dispari, 2n+1 per gauss-legendre, 2n-1 per gll
% --> p = 2 per pmedcomp e trapcomp; 4 per simpson,
% n+3 per newton-cotes pari,  n+2 per newton-cotes dispari

% NUMERO MINIMO DI PASSI PER AVERE ERR<TOLL
% df2 = deriva(f,2);
% df4 = deriva(f,4);
K2 = max(abs(df2(x_dis)));              %max der seconda
K4 = max(abs(df4(x_dis)));              %max der quarta
toll = 1e-5;
N = ceil(sqrt(((b-a)^3 * K2)/(24*toll)));        %pmedcomp 
N = ceil(sqrt(((b-a)^3 * K2)/(12*toll)));        %trapcomp
N = ceil((((b-a)^5 * K4)/(2880*toll))^(1/4));    %simpcomp

% AGGIUNGERE QUADRATURA DI GAUSS LEGENDRE

%% TEORIA PROBLEMI DI CAUCHY

% ESISTENZA E UNICITA' LOCALE DELLA SOLUZIONE AL PROBLEMA DI CAUCHY
% (valide per equazioni di primo grado, sistemi ed eq di grado>1)
% soluzione unica in intorno di y0 se
% (1) f di classe c0 (continua) rispetto a t e y(t)
% (2) f lipschitziana rispetto a y(t) in un intorno di y0, cioè
% abs(f(t,y1)-f(t,y2)) <= L*abs(y1-y2), con L>=0
% cioè se, per ogni coppia di punti, la pendenza del
% segmento che li unisce è controllata da una costante

% ESISTENZA E UNICITA' GLOBALE DELLA SOLUZIONE AL PROBLEMA DI CAUCHY
% come sopra, ma la (2) deve valere su tutto l'intervallo
% di definizione di f (altrimenti y non è unica)
% 
% La proprietà (2) garantisce anche stabilità del problema di Cauchy

% PERTURBAZIONE SUI DATI
% abs(w(t)) <= (1+ abs(t-t0))*epsilon*exp(L*abs(t-t0))
% [w = pertubazione sulla soluzione,
% epsilon = perturbazione sui dati,
% L = costante di Lipschitz].

% DIFFERENZE FINITE PER LA DERIVATA PRIMA
% delta_f_p = (f(x+h)-f(x)) / h                  % in avanti
% delta_f_m = (f(x)-f(x-h)) / h                  % all'indietro
% delta_f_c= (f(x+h)-f(x-h)) / 2*h               % centrate
% delta_c_0 = (-3*f(x0)+4*f(x1)-f(x2))/2*h       %decentrate nodo 0
% delta_c_n = (f(x_n-2)-4*f(x_n-1)+3*f(x2))/2*h  %decentrate nodo n
% 
% ERRORI ASSOCIATI ALLE DIFFERENZE FINITE PER DF1
% e_h_p = -1/2*h*df2(xi+)                        % in avanti
% e_h_m = 1/2*h*df2(xi-)                         % all'indietro
% e_h_c = -1/12*(h^2)*(df3(xi+)+df3(xi-))        % centrate
% 
% p = 1 per differenze in avanti e all'indietro
% p = 2 per differenze centrate e decentrate
% 
% df centrate COINCIDONO CON polinomio interpolante di grado 2 agli estremi

% DIFFERENZE FINITE (CENTRATE) PER DERIVATA SECONDA
% delta_2f_c= (f(x+h)-2*f(x)+f(x-h)) / 2*h      %formula
% e_h_2c = -1/24*(h^2)*(df4(xi+)+df4(xi-))      %errore
% p = 2

%% EDO

% COPIA E INCOLLA - PROBLEMA IN VERSIONE SCALARE
f = @(t,y) t*y;
tmax = 10;
y0 = 1;
h = 0.1;
% t0 = 0;
[t_h,u_h] = eulero_avanti(f,tmax,y0,h);
% [t_h,u_h,iter_pf] = eulero_indietro(f,t_max,y0,h);
[t_h,u_h,vett_it_pf] = eulero_indietro_pto_fisso(f,tmax,y0, h);
[t_h,u_h,vett_it_newton] = eulero_indietro_newton(f,df_du,tmax,y0,h);
[t_h,u_h,iter_pf] = Crank_Nicolson(f,tmax,y0,h);
[t_h,u_h] = Heun(f,tmax,y0,h);
[t_h, u_h, iter_pf] = theta_gen(f,t_max,y0,h, theta);
%indice parte da 0 -> istante 1 = indice 2

% COPIA E INCOLLA - PROBLEMA IN VERSIONE VETTORIALE
clear
clc
tv = [0; 1];        %vettore istanti iniziale e finale
y0 = [9 3]';
h = 0.1;
% Nh = ( tv( end ) - tv( 1 ) ) / h;
Nh = 10;
A = [-2 1; 2 -3];
F = @(t,y) A*y;
[t,u] = eulero_avanti_sistemi(F,tv,y0,Nh);
[t_h,u_h,it_pf] = ei_ptofis_sistemi(F,tv,y0,Nh);
[t,u] = heun_sys(F,tv,y0,Nh);
[t_h, u_h, iter_pf] = cn_sistemi(F,tv,y0,Nh);
[t_h, u_h, iter_pf] = theta_gen_sys(F,tv,y0,Nh, theta);
% sintassi soluzione: u_h(:,n+1)
% (perchè indice parte da 0 
% quindi sol. t1 = u_h(:,2))

% PARAMETRI THETA METODO:
% theta = 0 -> eulero in avanti
% theta = 1 -> eulero all'indietro
% theta = 1/2 -> crank-nickolson

% COPIA E INCOLLA - RUNGE KUTTA ESPLICITO SCALARE
f = @(t,y) -(t+1).*(y.^2);
t0 = 0;
y0 = 9;
h = 0.1;
n = 100;
A1 = [ 0 0; 1 0];   %matrice
b = [1/2 1/2];      %vettore riga
c = [0 1]';         %vettore colonna
s = 2;              %numero stadi
[t_h,u_h] = rk_gen_e(f,1000, y0,h, A1, b, c, s);
u_h(1,2)            %indice parte da 0 -> istante 1 = indice 2

% METODO DI EULERO IN AVANTI
% u_n+1 = u_n + h*f(t_n,u_n);            %sintassi normale
% u_h(it)=u_old+h*f(t_h(it-1),u_old);    %sintassi matlab

% METODO DI EULERO ALL'INDIETRO
% u_n+1 = u_n + h*f(t_n+1,u_n+1);        %sintassi normale
% phi=@(u) u_old + h * f(th(it),u);      sintassi matlab
% [u_pf, it_pf] = ptofis(u_old, phi, N_max, toll);
% u_h(it)=u_pf(end);

% METODO DI CRANK-NICOLSON
% u_n+1 = u_n + (h/2)*(f(t_n,u_n)+f(t_n+1,u_n+1));        %sintassi normale
% u_old=u_h(it-1);                                        %sintassi matlab
% f_old=f(t_h(it-1),u_old);
% t_pf=t_h(it);
% phi=@(u) u_old + 0.5*h * ( f_old + f( t_pf, u ) ) ;
% [u_pf, it_pf] = ptofis(u_old, phi, N_max, toll);
% u_h(it)=u_pf(end);

% METODO DI HEUN
% u°_n+1 = u_n + h* f(t_n, u_n);                            %sintassi normale
% u_n+1 = u_n + (h/2)*(f(t_n,u_n)+f(t_n+1,u°_n+1));
% u_h(it)= u_h(it-1) +(h/2)*(f(t_h(it-1), u_h(it-1)) + ... %sintassi matlab
%          f(t_h(it), u_h(it-1) + h * f(t_h(it-1), u_h(it-1)))); 
% u_old = u_h(it-1); t_old = t_h(it-1);
% u_s = u_old + h*f(t_old, u_old);
% u_h(it) = u_old +(h/2)*(f(t_old, u_old) + f(t_h(it), u_s));

% ERRORE DEI METODI (TEORIA)
% E_h = max(abs(y_n - u_n));        %definizione di errore totale
% si scompone in due componenti -> troncamento + propagazione
% e_t = max(abs((y_n - u°_n)/h));   %errore di troncamento
% e_p = (u°_n - u_n);               %errore di propagazione
% [con u°_n = soluzione a t_n applicando metodo a t_n+-1]
% 
% errore di troncamento legato a consistenza (tende a 0 per h->0).
% errore di propagazione legato a stabilità (perturbazioni
% tendono a 0 andando verso infinito).
% consistenza + stabiità = convergenza (lax-richtmeyer)
% 
% p = 1 per eulero in avanti ed eulero all'indietro, se f di classe c2
% p = 2 per crank-nicolson e heun, se f di classe c3
% 
% ordine 1 vuol dire errore totale <= C*h
% mentre ordine 2 vuol dire errore totale <= C*(h^2).
% la costante C dipende da L (cost. Lipschitz) -> da qui c2,c3...

% STIMA ORDINE DI CONVERGENZA
% p = log_h1/h2 (en1/en2);
% o meglio -> p = log(en1/en2)/log(h1/h2);

% ZERO-STABILITA' DEI METODI 
% [Zero-stabilità] -> perturbazioni legate al metodo numerico controllate
% su intervallo limitato.
% La costante che controlla l'errore dipende da costante 
% di Lipschitz + ampiezza dell'intervallo considerato.
% Se f lipschitziana rispetto a y -> cauchy stabile -> metodo zero-stabile.
% Metodo consistente + zero-stabile = convergente.
% Metodo convergente + consistente = zero-stabile. 

% ASSOLUTA STABILITA' DEI METODI 
% [Assoluta stabilità] -> perturbazioni legate al metodo numerico controllate
% su intervallo illimitato (~ come stabilità asintotica).
% Il problema di Cauchy dev'essere asintoticamente stabile (altrimenti 
% non ha senso studiare assoluta stabilità).
% 
% AS se lim(n->inf) abs(un) = 0. [un = soluzione approssimata].
% Metodo incondizionatamente assolutamente stabile se vale per ogni h>0.
% Metodo condizionatamente assolutamente stabile se vale per 0<h<hmax.
% 
% FUNZIONI DI ASSOLUTA STABILITA'
% f = @(z) 1 + z;                % eulero in avanti ea
% f = @(z) 1 / (1- z);           % eulero all'indietro ei
% f = @(z) (1+z/2)/(1-z/2);      % crank-nicolson cn
% f = @(z) 1 + z + (z^2)/2       % heun
% z = h*lambda
% 
% eulero all'indietro + crank-nicolson = incondizionatamente AS
% [abs(f(z))<1 per ogni h].
% eulero in avanti + heun = condizionatamente AS
% [abs(f(z))<1 per h tra 0 e hmax].
% 
% VALORI DI HMAX PER EA + HEUN
% hmax_ea_re = 2/abs(lambda).                       %lambda reali
% hmax_ea_c = -2*(real(lambda))/(abs(lambda)^2).    %lambda complessi
% hmax_heun_re = 2/abs(lambda).                     %lambda reali
% 
% A-STABILITA'
% metodo A-stabile se è IAS per ogni lambda con re(lambda)<0
% [cioè regioni di assoluta stabilità che includano parte sx asse y]
% ei + cn = A-stabili. ea + heun = NON A-stabili.

% METODI RUNGE-KUTTA
% Metodo consistente solo se somma componenti vettore b = 1
% (consistente = errore di troncamento limitato).
% Zero-stabili se f lipschitziana rispetto a y.
% f = @(z) 1 + z + ... (1/factorial(s))*(z^s);      %funzione di stabilità
% [s = numero di stadi]
% Regione di assoluta stabilità cresce all'aumentare di s.
% RK1 = EA; RK2 (espl) = Heun; RK4 ha p = 4.

% THETA METODO
% tendenzialmente si usa per sistemi.
% ordine di convergenza p = 1 per theta in (0,1], theta =/= 1/2
% p = 2 per theta = 1/2 (perchè è metodo di crank-nicolson)
%% PDE

% funzioni che funzionano:
[xnodes, u_d] = dir_dtr_upwind(mu, eta, sigma, N, a, b, alpha, beta, f);
[xnodes, u_d] = dir_dtr_basic(mu, eta, sigma, N, a, b, alpha, beta, f);
[xnodes, u_d] = rob_dtr_bk(mu, eta, sigma, N, a, b, alpha, beta, f, p);
[xnodes, u_d] = rob_dtr_fw(mu, eta, sigma, N, a, b, alpha, beta, f, p);
% [per approssimazione di elemento 9 = uso indice 10] - e così via

