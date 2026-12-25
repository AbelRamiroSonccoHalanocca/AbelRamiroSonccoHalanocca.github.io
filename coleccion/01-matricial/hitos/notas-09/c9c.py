import sys; sys.path[:0]=['codigo']
import numpy as np
np.set_printoptions(precision=4,suppress=True,linewidth=170)
from ligaduras import *; from puente import *; from viga import *; from portico import Portico
from edificio3d import edificio; from edificios import marco
E1=dict(a=5,b=8,alturas=[4,3],columna=(3.75e6,29336,28125,78125),viga=(3.75e6,29336,78125,28125))
import re; from secciones import *
ns={}

sys.path.insert(0,"pruebas")
from test_07_teoria import COL
ns=dict(E1=dict(a=5,b=8,alturas=(4,3),columna=COL,viga=COL),ORIG=(0,0,90,90),MEJ=(0,90,0,90),FX=[(60,0),(100,0)])
for g in ('ORIG','MEJ'):
    p=edificio(**ns['E1'],giros=ns[g],F=ns['FX']);R=(p.K@p.u.ravel()).reshape(-1,6);print(g,'fuerzas de losa sobre nudos piso1\n',R[4:8][:,[0,1,5]],'\npiso2\n',R[8:][:,[0,1,5]])
    xy=p.xyz[4:8,:2]-(2.5,4)
    for q in (R[4:8],R[8:]): print('res',q[:,0].sum(),q[:,1].sum(),(xy[:,0]*q[:,1]-xy[:,1]*q[:,0]+q[:,5]).sum(),'AB',q[:2,0].sum(),'CD',q[2:,0].sum())
# por multiplicadores/penalizacion en 48 GDL
p=edificio(**ns['E1'],giros=ns['ORIG'],F=ns['FX']);K=p.K[24:,24:];f=np.zeros(48);D=[];
# nudo maestro ficticio: A del piso; carga centrada = reparto estatico: F/4 en cada nudo
for k,F in enumerate((60,100)):
    f[24*k+6*np.arange(4)]=F/4; xyz=p.xyz[4:8,:2]
    for a in range(1,4):
        dx,dy=xyz[a]-xyz[0]
        for (i,co) in ((0,dy),(1,-dx),(5,None)):
            r=np.zeros(48);r[24*k+6*a+i]=1;r[24*k+i]=-1
            if co is None: pass
            else: r[24*k+5]+=co
            D.append(r)
D=np.array(D);u,_=transformar(K,f,D,np.zeros(len(D)));print('dif transf',abs(u-p.u.ravel()[24:]).max(),D.shape,np.linalg.matrix_rank(D))
um,mu=multiplicadores(K,f,D,np.zeros(len(D)));print('mult',abs(um-u).max(), 'inercia',(np.linalg.eigvalsh(np.block([[K,D.T],[D,np.zeros((18,18))]]))<0).sum())
kc=1/np.linalg.eigvalsh(D@np.linalg.solve(K,D.T));print('kc',kc.min(),kc.max())
for e in 10.**np.arange(4,21,1):
    try: up,_=penalizar(K,f,D,np.zeros(len(D)),e);print('%.0e %.2e'%(e,abs(up-u).max()/abs(u).max()))
    except Exception as x: print(e,x)
print('--conductor barrido');Kc=np.diag([30000.,60000.]);
print('--ej tres');Kt=np.diag([10.,20,30]);print(transformar(Kt,np.array([0,0,60.]),np.array([[1,-2,1.]]),0),multiplicadores(Kt,np.array([0,0,60.]),np.array([[1,-2,1.]]),0))
print('--nave articulada')
for nb in (10,5):
    m=marco([4],[6]*nb,1.2e6,24000,1.2e6,24000);nc=nb+1
    P=Portico(m.xy,m.barras,1.2e6,24000,{(j+1,d):0 for j in range(nc) for d in range(2)},{nc+k+1:[("e",-3e-4)] for k in range(nb)});print(P.u[3*nc]*1e3,P.extremos(1),P.extremos(2),max(P.extremos(nc+k+1)[3] for k in range(nb)))
for a in (dict(w=140,asientos=(0,-.0,0,0)),dict(asientos=(0,-.047,-.047,0)),dict(w=140,asientos=(0,-.047,-.047,0)),dict(T0=-7),dict(asientos=(0,0,-.025,0)),dict(w=140,T0=-7,asientos=(0,0,-.025,0))):
    x,M,R=tablero(**a);print(a,M[[0,10,20,30]],M[15],M[:11].max(),x[M[:11].argmax()],M[10:21].max(),x[10+M[10:21].argmax()],M[20:].max(),x[20+M[20:].argmax()],R)
