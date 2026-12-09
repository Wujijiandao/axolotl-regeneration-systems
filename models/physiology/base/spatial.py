"""Point-source quasi-steady reduction inspired by Lyubaykina 2025, NOT their original solver.
Dimensionless. Sources are boundary fluxes. No inference of absolute molecular concentrations.
"""
import math
from dataclasses import dataclass

def profile(L,x,lam,amp,side):
    z=(L-x if side=='left' else x)/lam
    w=L/lam
    # stable cosh(z)/sinh(w)
    return amp*(math.exp(z-w)+math.exp(-z-w))/(-math.expm1(-2*w))

def fields(L,animal,mode='static',a=1.,p=1.,n=200):
    scale=animal if mode=='static' else 2*L if mode=='dynamic' else 1.
    lam=.5*scale; amp=2.0; theta=1.
    vals=[]
    for i in range(n):
        x=(i+.5)*L/n
        vals.append((x,a*profile(L,x,lam,amp,'left'),p*profile(L,x,lam,amp,'right')))
    return vals

def overlap(L,animal,mode='static',a=1.,p=1.,rule='and',n=200):
    v=fields(L,animal,mode,a,p,n)
    return sum((s>1 and f>1) if rule=='and' else (s>1 or f>1) for x,s,f in v)/n

def stop_width(animal,mode):
    return 2*.5*(animal if mode=='static' else 1.)*math.asinh(1.) if mode!='dynamic' else None

def fd_profile(L,lam,amp,n):
    # finite-volume independent solver for -lambda^2 c''+c=0, left inward flux, right reflecting
    dx=L/n; r=lam*lam/(dx*dx); diag=[1+2*r]*n;diag[0]=diag[-1]=1+r
    rhs=[0.]*n;rhs[0]=amp*lam/dx
    for j in range(1,n):
        z=-r/diag[j-1];diag[j]+=z*r;rhs[j]-=z*rhs[j-1]
    out=[0.]*n;out[-1]=rhs[-1]/diag[-1]
    for j in range(n-2,-1,-1):out[j]=(rhs[j]+r*out[j+1])/diag[j]
    return out
