# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Replay the bony C7 actuator and its superior child in two prescribed poses."""
from math import cos, dist, radians, sin
import author as a

def pitch(point,angle):
    x,y,z=point
    y0,z0=.013,.0194
    t=radians(angle)
    return (x,y0+cos(t)*(y-y0)-sin(t)*(z-z0),z0+sin(t)*(y-y0)+cos(t)*(z-z0))

def run():
    folder=a.RUN/'pose'
    rows=[a.NOTICE.replace('# ','// '),'requires [capability("capability.invoke")];']
    assets={}
    for i,level in enumerate(a.profiles.LEVELS[:3]):
        for suffix,angle in [('rest',0),('flexion',.8),('extension',-.55)]:
            name=level+suffix
            f=0 if i==2 else angle
            rings=[[tuple(1000*v for v in pitch(tuple(.001*t for t in p),f)) for p in ring] for ring in a.profiles.bone(i)]
            mesh=a.loft(rows,name,rings,periodic=True)
            rows.append(a.native.invoke(name+'leaf','manifold.compile_10d',f'{{mesh:{mesh},entity_iri:"{a.ASSET}#{level}-{suffix}"}}'))
            assets[level+'-'+suffix+'.10d']=name+'leaf'
    a.native.execute_vibe(folder,a.native.source(rows,assets),'poses.hmc')
    proof={}
    source=a.RUN/'whole/raw/export/constituents'
    for i,level in enumerate(a.profiles.LEVELS[:3]):
        primary=source/(level+'.10d')
        original,faces=a.native.decode_geometry(primary)
        observations=[]
        for suffix,angle in [('rest',0),('flexion',.8),('extension',-.55)]:
            leaf=folder/'export'/(level+'-'+suffix+'.10d')
            moved,body=a.native.decode_geometry(leaf)
            assert body==faces
            expected=[pitch(p,0 if i==2 else angle) for p in original]
            error=max(map(dist,moved,expected))
            assert error<.000004,(level,angle,error)
            observations.append(dict(state=suffix,angleDegrees=0 if i==2 else angle,native=a.native.pin(leaf),
                                     maxPointMoveM=max(map(dist,original,moved)),maxCoordinateResidualM=error))
        proof[level]=dict(intactSource=a.native.pin(primary),observations=observations)
    a.native.save(a.RUN/'native-rig-motion.json',dict(control=a.ASSET+'#c7',superiorChild=a.ASSET+'#c6',
        stationaryBase=a.ASSET+'#t1',rotationAxis=[1,0,0],pivotM=[0,.013,.0194],bones=proof,
        scope='Geometric rigid axis teaching check of the C7 control and C6 child above stationary T1. Loaded contact, soft-tissue deformation and physiological ranges require additional validation.'))

if __name__=='__main__':
    run()
