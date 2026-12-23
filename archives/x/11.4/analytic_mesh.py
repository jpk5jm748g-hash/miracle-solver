"""Evaluate exact closed-form continuum/discrete roots and analytic bound."""
import cmath as c, math, json
x,y=math.exp(-.12),math.exp(-.04)
t=2*math.sqrt(x*y)/(x+y)
tr=t*(x*c.exp(.002j)+y);det=x*y*c.exp(.002j)
d=c.sqrt(tr*tr/4-det);z=[c.log(tr/2+d),c.log(tr/2-d)]
rows=[]
for n in [16,32,64,128]:
    err=max(abs(n*(c.exp(w/n)-1)-w) for w in z)
    bound=max(abs(w)**2/(2*n)*math.exp(abs(w)/n) for w in z)
    rows.append({'n':n,'error':err,'bound':bound})
print(json.dumps({'mesh':rows,'principal_roots':[[v.real,v.imag] for v in z]},indent=2))
