%% test interpolazione

%% appello 1 2021 - stima errore interpolazione senza costruire interpolante
% [versioni che non funzionano -> perchè calcolo omega_n]
% [in realtà non conviene calcolare omega_n, esiste stimatore]
clear
clc

%  n + 1 = 6 -> quindi n = 5
% (abbiamo 6 nodi, ma il grado n è 5)
f = @(x) exp(2.*x);
a = -1;                     %estremi intervallo
b = 1;
n = 5;
x_dis = -1:0.01:1;          %intervallo
h = (b-a) / n;              %passo                  
x_nod = a:h:b;              %vettore dei nodi (n+1)
[omega_n, ~] = omega_eval(a,b, n, x_nod);



df_6 = deriva(f, 6);        %derivata di ordine n+1
val = max(abs(df_6(x_dis)));%si valuta sull'intervallo intero
% val = max(abs(df_6));
err_stim = (1/factorial(n+1))*val*omega_n

%% stima errore interpolazione senza costruire interpolante
% [versione che funziona]
% [il problema in quella sopra è con omega_eval]

clear
clc

%  n + 1 = 6 -> quindi n = 5
% (abbiamo 6 nodi, ma il grado n è 5)
f = @(x) exp(2.*x);
df = deriva(f, 6);        %derivata di ordine n+1
n = 5;
a = -1;
b = 1;
x_dis = a: 0.01 : b; 

err_s = (1/(4*(n+1)))*(((b-a)/n)^(n+1))*(max(abs(df(x_dis))))
% 0.0807 -> giusto
% 
% omega_val = (factorial(n)/4)*(((b-a)/n)^(n+1))
% omega_n

%% appello 1 2021 - minimi quadrati, grado 2, coppie dati

clear
clc

x_nod = [1:8];                                      %giorni 
y_nod = [679, 776, 882, 794, 932, 808, 480, 907];   %casi
p_mq2 = polyval(polyfit(x_nod,y_nod,2),10)          %grado 2
% 584.6429 -> giusto
% valuto al giorno 10 perchè i dati sono fino al 6 luglio
% quindi 8 luglio = giorno 10

%% appello 1 2021 - interpolante quadratico a tratti

clear
clc

f = @(x) exp(x./2);

% creo i 3 sottointervalli in [0,3]
n1 = 3;
a1 = 0;
b1 = 3;
h1 = (b1-a1)/n1;
x_t = a1:h1:b1;

P_q = [];

n2 = 2;
for i = 1:3
    a = x_t(i);
    b = x_t(i+1);
    [x_nod] = nodes(a,b,n2, 1);
    f_nod = f(x_nod);
    p = polyfit(x_nod,f_nod,n2);
    P_q = [P_q; p];
end

val = polyval(P_q(1,:), 0.75)
% 1.4563 -> giusto          [ma attenzione agli indici]
% [prima riga di P_q = polinomio nel primo sottointervallo, ecc]

%VERSIONE PIù INTUITIVA
% mi serve in 0.75 -> è nel primo sottointervallo, tra 0 e 1
% quindi divido quel sottointervallo 
% in modo da costruire polinomio di grado 2
a2 = 0;
b2 = 1;
n2 = 2;
h2 = (b2-a2)/n2;
x2 = a2:h2:b2; 
f2 = f(x2);
val2 = polyval(polyfit(x2,f2,n2),0.75)
% 1.4563 -> giusto


%% appello 2 2021 - interpolante grado 5 equispaziati

clear
clc

f = @(x) sqrt(x + sin(2*pi*x) + 3);
a = -1;
b = 1;
n = 5;
h = (b-a)/n;
x_nod = nodes(a,b,n,1);
f_nod = f(x_nod);
% x_dis = a:0.01:b;
p = polyval(polyfit(x_nod,f_nod,n),0.4)
% 2.0819 -> giusto

%% appello 2 2021 - stima errore cgl 

clear
clc

a = -1;
b = 1;
max_abs_df = 1e3;
n = 5;
x_nod = nodes(a,b,n,2);
[omega_n, ~] = omega_eval(a,b, n, x_nod);
e_s = (1/factorial(n+1))*omega_n*max_abs_df
% 0.0868 -> giusto

%% appello 2 2021 - interpolante a tratti grado 4

clear
clc

% n1 = 3;
% a1 = 0;
% b1 = 3;
% h1 = (b1-a1)/n1;
% x_t = a1:h1:b1;

f = @(x) exp(x./6);
a2 = 1;
b2 = 2;
n2 = 4;
h2 = (b2-a2)/n2;
x2 = a2:h2:b2; 
f2 = f(x2);
val2 = polyval(polyfit(x2,f2,n2),1.5)
% 1.2840 -> giusto

%% appello 3 2021 - interpolante di grado 5 + errore interpolazione

clear
clc

f = @(x) exp(x).*(sin(pi*x));
a = -1;
b = 1;
n = 5;
h = (b-a)/n;
x_nod = nodes(a,b,n,1);
f_nod = f(x_nod);
x_dis = a:0.01:b;
p = polyval(polyfit(x_nod,f_nod,n),x_dis);
err_s = max(abs(f(x_dis) - p))
% 0.1022 -> dovrebbe essere 0.1024 ma va bene

%% appello 3 2021 - minimi quadrati con temperatura

clear
clc

x_nod = [1:9];                                              %giorni 
y_nod = [6.0, 5.5, 6.0, 4.5, 4.0, 3.5, 4.0, 4.5, 5.0];      %temperature
p_mq2 = polyval(polyfit(x_nod,y_nod,2),10)                  %grado 2
% 5.4048 -> giusto

%% appello 3 2021 - stima errore interpolazione con parametro
% interpolante lineare a tratti su 10 intervalli

clear
clc

gamma = 0;                   
y = sym('gamma');
f = @(x) x.^y;
a = 0;
b = 1;
n = 10;
h = (b-a)/n;
x_nod = nodes(a,b,n,1);
% f_nod = f(x_nod);
% f_nod = matlabFunction(f_nod);
% fn2 = subs(f_nod,x_nod);
% x_dis = a:0.01:b;
% f_dis = f(x_dis);
% f_dis = matlabFunction(f_dis);
% fd2 = subs(f_dis, x_dis);
% p = interp1(x_nod,f_nod, x_dis);

err_s = [];
    % f = matlabFunction(f);

for i = 1 : n
    a1 = x_nod(i);
    b1 = x_nod(i+1);
    x_d = a1:0.01:b1;
    p = polyfit(a1,b1,1);
    p2 = @(x) p(1)*x + p(2);
    % pval = p2(x_d);
    % f_v = f(x_d);
    % e_s = @(x) f-p2;
    e_s = @(x) (x.^y)-(p(1)*x + p(2));
    % e_s = matlabFunction(e_s);
    % d_e = deriva(e_s,1);
    syms z
    e_s = e_s(z);
    d_e = diff(e_s,z,1);
    for j = 1:size(x_d,2)
        d(j) = d_e(x_d(j));
        if d(j) == 0
            e_v = e_s(x_d(j));
        end
    end
    % e_v = abs(e_s(x_d));
    err_s = [err_s, e_v];
end

err_max = max(err_s)
% err_s = max(abs(f_dis - p))

% BOH

%% appello 4 2021 - interpolante coppia di dati

clear
clc

n = 4;
x_nod = [0:4];
y_nod = [3,1,3,4,5];
val = polyval(polyfit(x_nod,y_nod,n),1.5)
% 1.9531 -> giusto

%%  appello 4 2021 - stima errore interpolazione equispaziati

clear
clc

a = 0;
b = 2;
n = 4;
x_dis = a:0.01:b;
f = @(x) exp(x);
df = deriva(f, (n+1));
err_s = (1/(4*(n+1)))*(((b-a)/n)^(n+1))*(max(abs(df(x_dis))))
% 0.0115 -> giusto

%% appello 4 2021 - interpolante polinomiale a tratti di grado 2

clear
clc

f = @(x)x.^3 + sin(pi*x);
a2 = 1;
b2 = 2;
n2 = 2;
h2 = (b2-a2)/n2;
x2 = a2:h2:b2; 
f2 = f(x2);
val2 = polyval(polyfit(x2,f2,n2),1.5)
% 2.3750 -> giusto

%% itinere 2021 - errore massimo di interpolazione + punto in cui è realizzato
clear
clc

f = @(x) exp(2.*x + sin(pi*x));
a = -1;
b = 1;
n = 5;                        
h = (b-a)/n;
x_nod = nodes(a,b,n,1);     %equispaziati
f_nod = f(x_nod);
x_dis = a:0.01:b;
f_dis = f(x_dis);
p = polyval(polyfit(x_nod,f_nod,n),x_dis);     % lagrange, grado n

x_b = 0;
err_max = 0;
err_s = zeros(1,size(x_dis,2));

for i = 1:size(x_dis,2)
    err_s(i) = abs(f_dis(i)-p(i));
    if err_s(i) == max(err_s)
        err_max = err_s(i);
        x_b = x_dis(i);
    end
end

err_max     %1.6121 - ma dovrebbe essere 1.6122
x_b         %0.8600 - ma dovrebbe essere 0.8588
% più o meno siamo lì, ma boh

%% itinere 2021 - valore massimo interpolante lineare a tratti

clear 
clc
x_nod = [0:0.25:1];
y_nod = [1, 0.5, 1.5, -0.25, 1];
a = 0;
b = 1;
n = 4;
% p = interp1(x_nod,y_nod);             %non funziona perchè serve funzione
max_v = zeros(1,n);                     %vettore in cui salvo max di ogni intervallo

for i = 1:n
    a1 = x_nod(i);
    b1 = x_nod(i+1);
    x_i = [a1 b1];                      %nodi locali, lungo x
    x_dis = a1:0.01:b1;                 %intervallo su cui valutare, lungo x
    c1 = y_nod(i);
    d1 = y_nod(i+1);
    y_i = [c1 d1];                      %nodi locali, lungo y
    p = polyfit(x_i,y_i,1);             %costruisco interpolante lineare su ogni sottoint
    p_f = @(x) p(1).*x + p(2);          %trasformo il polinomio in funzione
    y_dis = p_f(x_dis);                 %valori della funzione in y   
    max_l = max(abs(y_dis));            %salvo il massimo locale
    max_v(i) = [max_l];                 %vettore dei massimi locali
end
% max(abs(p)) -- no

val = max(max_v)
% 1.5 -> giusto

%% itinere 2021 - interpolante a tratti di grado 2 (simile a molte sopra)

clear
clc

f = @(x) 2.*(abs(sin(pi*x)));
a2 = 1;
b2 = 2;
n2 = 2;
h2 = (b2-a2)/n2;
x2 = a2:h2:b2; 
f2 = f(x2);
val2 = polyval(polyfit(x2,f2,n2),1.75)
% 1.5 -> giusto