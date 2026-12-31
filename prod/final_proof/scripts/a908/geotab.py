"""923: makes the table of the angular map (geo914.py) for a mesh: the file that GEOC (rig9.py, rigc.py, flowerr.py) or GEOM (xn17.py) names.
   rig9.py, rigc.py and flowerr.py make the table themselves if the file is missing; xn17.py only reads it.
   usage: geotab.py OUT [RMAX]     env MESH , WAKE , M (nodes) as for rig9.py
   The tables of the proof:  geoM16.npz: rkM3.npy, M=16, RMAX=202000 ;  geoR12c.npz: rkR3.npy, M=12 ;  geoR12d.npz: rkR3.npy, M=12, RMAX=33660220619.366 ;  geoR14d.npz: the same with M=14 ;  geoM5.npz: rkM5.npy, M=10, RMAX=1085 ;  geoF14.npz: rkF.npy, M=14"""
import sys,os;OUT=sys.argv[1];RM=float(sys.argv[2]) if len(sys.argv)>2 else 1e99;sys.argv=['x'];from rig9 import *
rk=np.load(os.environ['MESH']);kn=np.log(rk)[:int(np.argmin(abs(rk-min(RM,rk[-1]))))+1];Orbit([],kn,{}).geometry(OUT)
