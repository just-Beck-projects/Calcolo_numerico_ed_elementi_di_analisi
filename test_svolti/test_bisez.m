%% test bisezione + biseznewton

%% itinere 21 - biseznewton

clear
clc

a = -10;
b = 10;         %estremi intervallo di partenza
nmax_b = 2;     %nmax iterazioni bisezione
nmax_n = 2;     %nmax iterazioni newton
toll = 1e-6;    %standard

fun = @(x) 8/(1+x^2) -x;
dfun = @(x) (-16*x)./((1+x^2).^2) - 1;
[xvect,it] = biseznewton(a,b,nmax_b,nmax_n,toll,fun,dfun);
xvect(end)      %valore approssimato -> 1.8281 -> giusto