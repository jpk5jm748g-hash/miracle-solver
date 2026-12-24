# Certifies (book p. 9968, Theorem 34 / eq. 10.2.132, Table 10.2.19 row nu = 5e-5):
# with i_m = i_o = 1/10, J = 20, W = 5 (common rate unit, MHz/2pi), f = 5 GHz, T = 0.1 K,
# n_m = 1/(exp(h f/(k_B T)) - 1) with the exact SI h, k_B; a_min = i_m (1 + n_m/nu); X = pi J^2/(2W):
#   (1) the hypothesis a_min >= X + 2 i_m of Theorem 34 holds (with a wide margin, ~74);
#   (2) x* = min(X, a_min/(1+2 a_min i_o/J^2)) = X, and the converse value lies in (0.91795, 0.91796).
# Standard library only (decimal, 60 digits; exp/ln correctly rounded; pi from a 60-digit literal);
# a 1e-40 margin dominates rounding errors.
from decimal import Decimal as D, getcontext
getcontext().prec = 60
PI = D('3.14159265358979323846264338327950288419716939937510582097494')
h = D('6.62607015e-34'); kB = D('1.380649e-23')
f = D('5e9'); T = D('0.1'); nu = D('5e-5')
im = io = D(1)/D(10); J = D(20); W = D(5)
nm = 1/((h*f/(kB*T)).exp() - 1)
amin = im*(1 + nm/nu)
X = PI*J**2/(2*W)
m = D('1e-40')
print("n_m =", nm); print("a_min =", amin); print("X + 2 i_m =", X + 2*im)
assert amin - m >= X + 2*im + m, "hypothesis not certified"
y = amin/(1 + 2*amin*io/J**2)
assert y - m > X + m
eta = 4*(amin - im)*(X - io*X**2/J**2)/(amin + X)**2
print("eta bound =", eta)
assert D('0.91795') < eta - m and eta + m < D('0.91796')
print("CERTIFIED: a_min >= X + 2 i_m, x* = X, and 0.91795 < eta_band bound < 0.91796")
