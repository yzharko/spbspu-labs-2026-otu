clc; clear;
syms s
W1 = 1/(s + 1);
W2 = 2;
W3 = 5/(s^2 + 3*s + 2);
W4 = 4;
A = 1 + W2*(1 + W1);
B = 1 + W2*W4;
W_final = simplify(W3*A/(1 + W3*B + W3*A*W4));
disp('Эквивалентная передаточная функция:');
pretty(W_final)
[N, D] = numden(W_final);
Numerator = double(sym2poly(expand(N)))
Denominator = double(sym2poly(expand(D)))
