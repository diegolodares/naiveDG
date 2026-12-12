% x is rhonutilde, mu is the molecular viscosity
syms x real
syms mu real

X = x / mu;


% dft2 / drhountilde
syms ct3 ct4 real
ft2(x) = ct3 * exp(-ct4 * X^2);
syms ft2_ real
syms X_ real
pretty(subs(subs(diff(ft2, x), ft2, ft2_), X, X_))


% dfv2 / drhountilde
syms cv1_3 real
fv1(x) = X^3 / (X^3 + cv1_3);
fv2(x) = 1. - X / (1. + fv1 * X);
syms fv1_ real
pretty(subs(subs(diff(fv2, x), fv1, fv1_), X, X_))


% dfw / dg
syms g real
syms cw3_6 one_p_cw3_6
nuc(g) = one_p_cw3_6 / (g^6 + cw3_6);
fw(g)  = g * nuc^(1 / 6);
syms nuc_ real
pretty(subs(diff(fw, g), nuc, nuc_))


% dS
syms c3 c2 real
syms ReS real
syms Sbar real

Shat(Sbar) = ReS + ReS * (c2^2 * ReS + c3 * Sbar) / ((c3 - 2 * c2) * ReS - Sbar);

pretty(simplify(diff(Shat, Sbar)))




