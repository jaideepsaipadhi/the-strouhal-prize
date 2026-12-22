"""usage: build.py part nparts [K]: factor and cache P_k, k=0..K-1 split round-robin"""
import sys;from common import *;from pc import PC
a,b=int(sys.argv[1]),int(sys.argv[2]);K=int(sys.argv[3]) if len(sys.argv)>3 else 26
R=Reduced(SPEC%1,r_d=8.0,M_in=96,n=40,s=1.2,m0=16);cp,Om=orbit(1);PC(R,Om,list(range(a,K+1,b)),keep=False);print('ALLDONE')
