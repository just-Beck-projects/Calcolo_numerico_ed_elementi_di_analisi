function [err_s] = stima_err(n, df, a, b)
% 
% NON funziona come file a parte
% però va nello script
% 
% stima dell'errore di interpolazione per nodi equispaziati
% 
% INPUT
% n = grado polinomiale 
% df = derivata di grado (n+1) della funzione 
% [da calcolare prima]
% a, b = estremi dell'intervallo
% 
% OUTPUT
% err_s = stima dell'errore

x_dis = a: 0.01 : b; 
% x_dis = intervallo su cui valutare df
% [NON è il vettore dei nodi di interpolazione]               
err_s = (1/(4*(n+1)))*(((b-a)/n)^(n+1))*(max(abs(df(x_dis))));

end