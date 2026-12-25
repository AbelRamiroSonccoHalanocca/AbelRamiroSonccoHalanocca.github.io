import sys; sys.path[:0]=['codigo']
import numpy as np
np.set_printoptions(precision=4,suppress=True,linewidth=150)
from ligaduras import *; from puente import *; from viga import *; from portico import Portico; from edificios import marco
print('--conductor'); K=np.diag([30000.,60000.]); D=np.array([[-1.,1.]]); c=.0108
for F in (0,90): 
    print(F,transformar(K,np.array([F,0.]),D,c),multiplicadores(K,np.array([F,0.]),D,c)); 
    for e in (66667,2e5,2e6,2e7): print('  eta',e,penalizar(K,np.array([F,0.]),D,c,e))
print('--perfil rect .4x1.0, 20C a 0.4');p=perfil_termico([(0,1,.4)],lambda y:20*max(0,1-(1-y)/.4),[.6],1e-5,30e6)
print({k:v for k,v in p.items() if k!='residuo'},p['residuo'](np.array([0,.6,1.]))/1e3)
s=seccion();print('--cajon',{k:v for k,v in s.items() if k!='residuo'},s['residuo'](np.array([0,.25,1.6,1.75,2.]))/1e3,'EI',30e6*s['I'], 'EIk0',30e6*s['I']*s['k0'])
print('--inclinado beta 30'); L,EI,EA,w=6,24000,1.2e6,32
b=np.radians(30);
from portico import rigidez_local, equivalentes as eq
Kb=rigidez_local(EA,EI,L)[3:,3:]; f=eq([("q",-w,-w)],EA,EI,L)[3:]
Di=np.array([[-np.sin(b),np.cos(b),0]]);print(Kb,f)
u,r=transformar(Kb,f,Di,0);print(u*1e3,r); print(multiplicadores(Kb,f,Di,0))
fe=rigidez_local(EA,EI,L)[:,3:]@u-eq([("q",-w,-w)],EA,EI,L);print('extremos',fe)
print('--gato 2 tramos 12 m, w 30, EI 1.2e5');
for d in (0,-.01):
    v=Viga([0,12,24],[1.2e5]*2,{(1,0):0,(2,0):d,(3,0):0},[[("q",-30,-30)]]*2);print(d,v.extremos(0)[3],v.reacciones)
print('--asientos 3 tramos 8,10,8 EI 1.5e5')
x=[0,8,18,26];v=Viga(x,[1.5e5]*3,{(1,0):0},resortes={(2,0):1,(3,0):1,(4,0):1});
K8=np.zeros((8,8))
for e,LL in enumerate((8,10,8)): K8[2*e:2*e+4,2*e:2*e+4]+=rigidez_viga(1.5e5,LL)
Ks=rigidez_apoyos(K8,[0,2,4,6]);print(Ks, np.linalg.eigvalsh(Ks)); xx=np.array(x,float)
for g in ([-10,-18,-22,-12],[0,-10,0,0],[0,0,-10,0],[0,-10,-10,0]):
    g=np.array(g)/1e3; r=Ks@g; print(g*1e3,'r',r,'MB',r[0]*8,'MC',r[3]*8)
    ks=20000*np.eye(4); print('   suelo elastico k=2e4: r',np.linalg.solve(np.eye(4)+Ks/20000,Ks@g))
g=np.array([-10,-18,-22,-12.]);G=np.c_[np.ones(4),xx];co=np.linalg.lstsq(G,g,rcond=None)[0];print('ajuste',co,g-G@co)
lin=g[0]+(g[3]-g[0])*xx/26;print('dist respecto recta extremos',g-lin)
