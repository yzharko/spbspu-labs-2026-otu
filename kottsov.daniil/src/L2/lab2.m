clear; clc; close all;

syms s;

W1 = 1 / (s + 1);
W2 = 2;
W3 = 5 / (s^2 + 3*s + 2);
W4 = 4;

res = (1 + W2 * W3) / (W1 * W2 * W3 * W4 + W3 * W4 + W2 * W3 + 1);

pretty(simplify(res));
