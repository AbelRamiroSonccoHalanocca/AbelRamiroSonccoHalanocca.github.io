import sys; sys.path[:0]=['codigo']
import numpy as np
np.set_printoptions(precision=4,suppress=True,linewidth=170)
from ligaduras import *; from puente import *; from viga import *; from portico import Portico
from edificios import marco
p=perfil_termico([(0,1,.4)],lambda y:20*max(0,1-(1-y)/.4),[.6],1e-5,30e6)
print({k:float(v) for k,v in p.items() if k!='residuo'},p['residuo'](np.array([0,.5,.6,1.]))/1e3)
s=seccion();EI=30e6*s['I'];print('cajon',{k:float(v) for k,v in s.items() if k!='residuo'},s['residuo'](np.array([0,.25,1.2083,1.6,1.75,2.]))/1e3,'EIk0',EI*s['k0'])
for d in (0,-.00678):
    v=Viga([0,12,24],[1.2e6]*2,{(1,0):0,(2,0):d,(3,0):0},[[("q",-30,-30)]]*2);r=v.reacciones[(1,0)];print(d,v.extremos(0)[3],r,r*r/60)
print('--enderezar'); xy=[(0,0),(0,4),(6,4),(6,0)];ap={(a,d):0 for a in(1,4) for d in range(3)}
for EAp,dg,d0 in ((1.2e6,1e5,.01320),(1e10,1e5,.01320)):
    L=np.hypot(6,4)
    P=Portico(xy,[(1,2),(2,3),(4,3),(1,3)],[EAp]*3+[dg],[24000]*3+[1e-6],ap,{4:[("e",-d0/L)]});print(P.u.reshape(-1,3)[:4]*1e3,[P.extremos(e) for e in (1,2,3,4)])
print('--reparto')
for kd in (0,5,20,100,1667,1e9): u1=(22.5+9*kd)/(40+9*kd);u2=9-8*u1;print(kd,u1,u2,40*u1,10*u2,kd*(u2-u1))
print('--nave')
for nb,L0 in ((10,60),(5,30)):
  for op in ({},):
    m=marco([4],[6]*nb,1.2e6,24000,1.2e6,24000);nc=nb+1
    P=Portico(m.xy,m.barras,1.2e6,24000,{(j+1,d):0 for j in range(nc) for d in range(3)},{nc+k+1:[("e",-3e-4)] for k in range(nb)})
    U=P.u.reshape(-1,3)[nc:];print('u',U[:,0]*1e3,'giro',U[:,2]*1e3);print('Mbase',[round(P.extremos(j+1)[2],2) for j in range(nc)],'Mcab',[round(P.extremos(j+1)[5],2) for j in range(nc)],'Nv',[round(P.extremos(nc+k+1)[3],1) for k in range(nb)])
    # diafragma rigido
    K=P.K;f=np.zeros(len(K))
    for k in range(nb):
        i=3*(nc+k);f[i]+=1.2e6*3e-4;f[i+3]-=1.2e6*3e-4
    l=np.arange(3*nc,6*nc);Kl=K[np.ix_(l,l)];D=np.zeros((nb,3*nc))
    for k in range(nb):D[k,3*k]=-1;D[k,3*k+3]=1
    u,mu=multiplicadores(Kl,f[l],D,np.zeros(nb));print('diaf',u[::3]*1e3,mu)
print('--puente')
for nom,a in (('w',dict(w=140)),('asiento P1 15',dict(asientos=(0,-.015,0,0))),('termico',dict(T0=15)),('P1 -15 todo',dict(w=140,T0=15,asientos=(0,-.015,0,0)))):
    x,M,R=tablero(**a);print(nom,'M apoyos',M[[0,10,20,30]],'max',M.max(),x[M.argmax()],'min',M.min(),x[M.argmin()],'R',R, 'M centro2',M[15],'M tramo',M[:11].max(),x[M[:11].argmax()],M[10:21].max(),x[10+M[10:21].argmax()],M[20:].max(),x[20+M[20:].argmax()])
K8=np.zeros((8,8))
for e,LL in enumerate((30,40,30)): K8[2*e:2*e+4,2*e:2*e+4]+=rigidez_viga(EI,LL)
print(rigidez_apoyos(K8,[0,2,4,6]))
k=np.array([3000,51840,18892,3000.]);X=np.array([0,30,70,100.]);x0=k@X/k.sum();print('x0',x0,k.sum());e=2.5e-4+s['e0']*0
print(e*(X-x0)*1e3,k*e*(X-x0)); 
EA=4.2*30e6;P=np.zeros((4,4))
for i,LL in enumerate((30,40,30)):P[i:i+2,i:i+2]+=EA/LL*np.array([[1,-1],[-1,1]])
f=np.zeros(4)
for i in range(3): f[i]-=EA*e;f[i+1]+=EA*e
u=np.linalg.solve(P+np.diag(k),f);print('real',u*1e3,k*u)
