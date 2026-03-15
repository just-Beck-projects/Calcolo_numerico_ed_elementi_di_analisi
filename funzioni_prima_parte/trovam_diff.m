function [mol] = trovam_diff(f, alpha)
% 
% funzione che calcola la molteplicità di uno zero
% [serve per applicare metodo di newton modificato]
% 
% INPUT
% f         funzione di cui si vuole calcolare la molteplicità
% alpha     valore esatto dello zero
% 
% OUTPUT
% 
% mol       molteplicità dello zero
% 
% principio: derivo f(alpha) finchè la derivata non si annulla

ordine = 1;
g = f;
syms y
g = g(y);

df = diff(g,y,ordine);
df = matlabFunction(df);

val = df(alpha);
toll = 1e-7;                        %definisco tolleranza per avere valori accurati
% [altrimenti rischio che m sia diverso]

if (val ~=0 ||abs(val)>toll)
    mol = 1;
else
    while (abs(val) <= toll)        %se il valore è circa zero
        syms y
        g = g(y);
        df = diff(g,y,ordine);
        df = matlabFunction(df);
        val = df(alpha);
        mol = ordine;
        ordine = ordine + 1;    
    end
end
end
