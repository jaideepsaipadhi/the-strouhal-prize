import os,numpy as np
pts=[(10,1.0),(20,1.0),(40,2.0),(60,2.0),(80,2.0)]
res={}
for tag,orb,size in [('E12M48','/home/claude/the-strouhal-prize/data/re50/orbit_Re50_R100_12_10_48_10.npz','12,10,48,10'),('E12M96','/tmp/res96/orbit.npz','12,10,96,10'),('E18M48','/tmp/res18/orbit.npz','18,10,48,10')]:
    os.environ.update(ORB=orb,SIZE=size,RR='100')
    g={'__file__':os.path.abspath('w_s1.py')}; exec(open('resscan.py').read().split("h=0.02")[0],g)
    xs=np.array([p[0] for p in pts],float); ys=np.array([p[1] for p in pts]); o=g['sample'](xs,ys)
    res[tag]=(o[0][1].real,o[1][1])
for tag in res: print(tag,'om0',np.round(res[tag][0],6),' |om1|',np.round(abs(res[tag][1]),6))
