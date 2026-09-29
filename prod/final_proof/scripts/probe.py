import time, cE_bb, math
from cE_bb import bound
# initial grid size and worst initial boxes
rr=1.0; boxes=[]
while rr<1.5:
    r1=min(1.5,rr*1.02); w=1/math.sqrt(2*65/4*rr)
    edges=[0.0]+[w*k*0.25 for k in range(1,40)]+[min(1.0,w*10*1.3**j) for j in range(1,60)]
    edges=sorted(set(e for e in edges if e<1.0))+[1.0]
    boxes+=[(rr,r1,edges[j],edges[j+1]) for j in range(len(edges)-1)]; rr=r1
t=time.time(); b=[(bound(*x),x) for x in boxes]; print(len(boxes),"boxes", time.time()-t,"s")
b.sort(reverse=True); print(b[:8])
