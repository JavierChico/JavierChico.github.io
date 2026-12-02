"""Check the compiled stencil against independent NumPy updates on a small grid."""
import subprocess
import numpy as np
n, steps = 64, 25
u = np.ones((n,n), dtype=np.float32); v = np.zeros_like(u)
s = 42
for cy,cx in ((.5,.5),(.28,.3),(.72,.68),(.3,.72),(.7,.28)):
    yy,xx = int(cy*n),int(cx*n); radius = max(3,n//32)
    for y in range(max(0,yy-radius), min(n-1,yy+radius)+1):
        for x in range(max(0,xx-radius),min(n-1,xx+radius)+1):
            if (y-yy)**2+(x-xx)**2<=radius**2:
                s=(1664525*s+1013904223)&0xffffffff;u[y,x]=.5+(s/4294967296-.5)*.04
                s=(1664525*s+1013904223)&0xffffffff;v[y,x]=.25+(s/4294967296-.5)*.04
for _ in range(steps):
    lu=np.roll(u,1,0)+np.roll(u,-1,0)+np.roll(u,1,1)+np.roll(u,-1,1)-4*u
    lv=np.roll(v,1,0)+np.roll(v,-1,0)+np.roll(v,1,1)+np.roll(v,-1,1)-4*v
    reaction=u*v*v
    u,v=u+.16*lu-reaction+.05*(1-u),v+.08*lv+reaction-(.05+.063)*v
raw=subprocess.check_output(['./simulate-check',str(n),str(steps)])
out=np.frombuffer(raw,dtype=np.float32).reshape(n,n)
err=float(np.max(np.abs(v-out)))
print('Max absolute V difference:',err)
assert err < 2e-6
