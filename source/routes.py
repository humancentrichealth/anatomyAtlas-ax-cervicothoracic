# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Replay metric pathways and exclude any edge piercing the decoded anatomy."""
from collections import defaultdict, deque
from itertools import product
import json
from math import dist, floor
import sections as s
import author as a

def sub(x,y):
    return tuple(u-v for u,v in zip(x,y))

def cross(x,y):
    return (x[1]*y[2]-x[2]*y[1],x[2]*y[0]-x[0]*y[2],x[0]*y[1]-x[1]*y[0])

def dot(x,y):
    return sum(u*v for u,v in zip(x,y))

class Physical:
    def __init__(self,path,step=.005):
        self.path=path
        self.step=step
        self.bins=defaultdict(list)
        self.mesh=a.surface.mesh_surface(path)
        for i,t in enumerate(self.mesh):
            for j in self.keys(t):
                self.bins[j].append(i)

    def keys(self,points):
        spans=list(zip(*points))
        return product(*(range(floor(min(v)/self.step),floor(max(v)/self.step)+1) for v in spans))

    def intersect(self,p,q):
        direction=sub(q,p)
        hits=[]
        for index in {i for k in self.keys((p,q)) for i in self.bins[k]}:
            v,r,u=self.mesh[index]
            e1,e2=sub(r,v),sub(u,v)
            h=cross(direction,e2)
            measure=dot(e1,h)
            if abs(measure)<1.e-15:continue
            d=sub(p,v)
            b=dot(d,h)/measure
            c=cross(d,e1)
            g=dot(direction,c)/measure
            f=dot(e2,c)/measure
            if -1.e-8<=b and -1.e-8<=g and b+g<=1.00000001 and 1.e-8<f<.99999999:
                hits.append((f,index))
        return hits

def walk(leaf,field,start,goal,domain):
    physical=Physical(leaf)
    meta,sign,near,world,ok,boundary=s.PROBES['renderer_field'](field)
    def pick(p):
        idx=near(p)
        neighbors=[tuple(x+y for x,y in zip(idx,d)) for d in product(range(-2,3),repeat=3)]
        points=[q for q in neighbors if ok(q) and sign(q)>0 and domain(world(q))]
        return min(points,key=lambda q:dist(p,world(q)))
    u=pick(start)
    v=pick(goal)
    bad=0
    seen={u:None}
    queue=deque([u])
    while queue and v not in seen:
        p=queue.popleft()
        for delta in s.PROBES['TET_EDGES']:
            q=tuple(x+y for x,y in zip(p,delta))
            if q in seen or not ok(q) or sign(q)<=0 or not domain(world(q)):
                continue
            if physical.intersect(world(p),world(q)):
                bad+=1
                continue
            seen[q]=p
            queue.append(q)
    if v not in seen:
        raise RuntimeError((field,start,goal,world(u),world(v),len(seen),bad))
    hits=[]
    p=v
    while p is not None:
        hits.append((world(p),sign(p)))
        p=seen[p]
    vector=hits[::-1]
    return dict(adjacency=14,fields=meta,requestedStartM=start,requestedGoalM=goal,
                trimToTrimNodes=vector,minimumSignedClearanceM=min(y for _,y in vector),
                blockedMeshPiercingCandidates=bad,verifiedPhysicalEdgeIntersections=0,
                routeLengthM=sum(dist(a[0],b[0]) for a,b in zip(vector,vector[1:])))

def anchors():
    circuits={}
    leaf,field=s.source('whole')
    circuits['true-central-c6-t5-canal']=walk(leaf,field,(0,-.117,-.006),(0,.060,-.003),
        lambda p:abs(p[0])<.006 and -.013<p[2]<.001)
    center=Physical(leaf)
    ext={}
    for name,y,z in zip(a.profiles.LEVELS,a.profiles.HEIGHT,a.profiles.AP):
        model=s.CONSTITUENTS/(name+'.10d')
        cuts=s.describe(model,(0.,1.,0.,-y*.001))
        selected=[q for q in cuts if q['nestingDepth']==1]
        assert len(selected)==1,(name,cuts)
        ext[name]=selected[0]
    leaf,field=s.source('exit-neutral')
    for side,polarity in (('left',1),('right',-1)):
        circuits[side+'-intact-c8-foraminal-egress']=walk(leaf,field,
            (polarity*.002,.014,.003),(polarity*.038,.010,.012),
            lambda p:polarity*p[0]>=-.001 and .0075<p[1]<.0175 and -.012<p[2]<.017)
        for segment,tag in ((1,'c8'),(2,'t1')):
            anatomical=s.CONSTITUENTS/(side+'-'+tag+'-spinal-nerve-and-ganglion.10d')
            geometry=Physical(anatomical,.0025)
            rings=a.profiles.root(polarity,segment)
            centers=[tuple(sum(p[i] for p in ring)/len(ring)/1000 for i in range(3)) for ring in rings]
            edge_hits=[len(geometry.intersect(v,w)) for v,w in zip(centers[1:-2],centers[2:-1])]
            assert not any(edge_hits),(side,tag,edge_hits)
            osseous={}
            levels=('c7','t1') if tag=='c8' else ('t1','t2')
            for level in levels:
                bone=Physical(s.CONSTITUENTS/(level+'.10d'))
                osseous[level]=sum(len(bone.intersect(v,w)) for v,w in zip(centers,centers[1:]))
            assert not any(osseous.values()),osseous
            circuits[side+'-'+tag+'-intact-native-nerve']={'boundNerve':a.native.pin(anatomical),'centerlineMetres':centers,
               'upperAndLowerBonyBoundaryIntersections':osseous,'interiorCenterlineBoundaryCrossings':sum(edge_hits),'interlevel':levels}
        native,rec=s.source(side+'-c8-dissection')
        centers=a.profiles.nerve_window(polarity)[1]
        nodes=[tuple(sum(p[j] for p in ring)/len(ring)/1000 for j in range(3)) for ring in centers]
        local_route=walk(native,rec,(nodes[0][0]-.002*polarity,nodes[0][1],nodes[0][2]),
                       (nodes[-1][0]+.002*polarity,nodes[-1][1],nodes[-1][2]),
                       lambda p:abs(p[1]-(.0158-.23*abs(p[0])))<.0011 and abs(p[2]-(-.0062+.51*abs(p[0])))<.00165)
        circuits[side+'-c8-registered-sleeve-open-trims']=local_route
    a.native.save(a.RUN/'signed-anatomical-route-matrix-final.json',dict(
        routes=circuits,wholeSource=a.native.pin(s.source('whole')[0]),intactExitSource=a.native.pin(leaf),
        exactAxialCanalAperturesByLevel=ext,physicalScope='Procedure verifies positive open signed pathways only along mesh-clear measured links. The C8 neural centerline is solid tissue and separate from surrounding positive egress clearance. The T1 nerve crosses the next caudal interspace.'))
    for n,r in circuits.items():
        if 'minimumSignedClearanceM' in r:print(n,len(r['trimToTrimNodes']),r['minimumSignedClearanceM'],flush=True)

if __name__=='__main__':
    anchors()
