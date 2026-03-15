% formula del trapezio composita con coppie di dati

clear
clc

a = 0;                             %estremi intervallo a e b
b = 1;
n = 4;
x_nod =[0 0.25 0.5 0.75 1];        %vettore dei nodi lungo x
y_nod = [2 0.5 -0.5 0.5 3];        %valore di f nei nodi

I = 0;
for i = 1:n                         
    a0 = abs(x_nod(1,i));
    b0 = abs(x_nod(1,i+1));
    c0 = y_nod(1,i);
    d0 = y_nod(1, i+1);
    I = I + (b0-a0)*(0.5*c0 + 0.5*d0);
end
