syms s;
W1 = 1 / (s + 1);
W2 = 2;
W3 = 5 / (s^2 + 3*s + 2);
W4 = 4;

W_eq = simplify((W1 - W3*W4) / (1 + W3*W4 + W2*W3*W4 + W1*W2*W3*W4));

disp('Эквивалентная передаточная функция:');
pretty(W_eq);

[num_sym, den_sym] = numden(W_eq);
num = double(sym2poly(expand(num_sym)));
den = double(sym2poly(expand(den_sym)));

disp('Коэффициенты передаточной функции:');
fprintf('b = [');
fprintf('%.4g ', num);
fprintf(']\n');

fprintf('a = [');
fprintf('%.4g ', den);
fprintf(']\n');

fprintf('Порядок числителя: %d\n', length(num) - 1);
fprintf('Порядок знаменателя: %d\n', length(den) - 1);
