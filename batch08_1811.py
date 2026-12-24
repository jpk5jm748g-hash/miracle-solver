# Certifies: lambda_{4/5}(sigma=256 t) = 2 G_s (4 + 2^{1-s}) (t/sigma)^s < 1/2 at s = 4/5,
# with G_s = 2^{-s/2} Gamma((1-s)/2)/sqrt(pi)  (Theorem 4.4.20.2 / 4.4.29.4, pp. 3561, 3580).
# Interval arithmetic (mpmath.iv); all operations outward rounded.
from mpmath import iv
iv.dps = 40
s = iv.mpf(4)/5
G = iv.power(2, -s/2) * iv.gamma((1-s)/2) / iv.sqrt(iv.pi)
lam = 2*G*(4 + iv.power(2, 1-s)) * iv.power(iv.mpf(1)/256, s)
print("G_{4/5} in", G)
print("lambda_{4/5}(256t) in", lam)
assert lam.b < iv.mpf(1)/2
# threshold (2 G (4+2^{1/5}))^{5/4} quoted as 106.56178...
thr = iv.power(2*G*(4+iv.power(2, iv.mpf(1)/5)), iv.mpf(5)/4)
print("sigma*/t in", thr)
assert thr.b < 256
print("CERTIFIED: lambda_{4/5}(256 t) < 1/2 and sigma*/t < 256")
