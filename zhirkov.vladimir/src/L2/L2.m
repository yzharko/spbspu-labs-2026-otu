clc;
clear;
close all;

syms s

W1 = 1 / (s + 1);
W2 = 2;
W3 = 5 / (s^2 + 3*s + 2);
W4 = 4;

W_final = W1*(W2 + W3) / (1 + W2 + W1*W2 - W1*W2*W3);

W_final = simplify(W_final)

[num, den] = numden(W_final);
Numerator   = sym2poly(num)
Denominator = sym2poly(den)

