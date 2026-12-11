# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Registered anatomical planes and exact signed centroid acceptance."""
import inspect
import json
from math import acos, degrees, sqrt
from pathlib import Path
import runpy
from struct import pack, unpack
import sys

import author as a

PROBES=runpy.run_path(str(a.PROD/'anatomy-wave76/dig-full-bowel-tract-r3/supervisor/independent-cap-centroids.py'))
DIAG={
    'midsagittal-c6-t5-transition-column':(1.,0.,0.,0.),
    'coronal-c6-t5-pedicles-and-thoracic-inlet':(0.,0.,1.,.003),
    'axial-c7-t1-disc-and-foramina':(0.,1.,0.,-.013),
}
CONSTITUENTS=a.RUN/'whole/raw/export/constituents'

def vector(*data):
    d=sqrt(sum(x*x for x in data))
    return tuple(x/d for x in data)

def coefficients(n,p):
    return (*n,-sum(i*j for i,j in zip(n,p)))

def exit_plane(side):
    return coefficients(vector(side*.88,-.26,.45),(side*.0161,.01165,.00194))

def all_cuts():
    for n,p in DIAG.items():
        yield n,'whole',p,None
    for side,sgn in (('left',1),('right',-1)):
        yield f'oblique-{side}-c8-open-foraminal-control','exit-neutral',exit_plane(sgn),None
    yield 'oblique-t1-vertebral-canal-registered-companion','canal',coefficients(vector(.10,.98,.12),(0,0,-.002)),'canal'
    yield 'axial-c7-t1-intact-nucleus-tissue','intact',DIAG['axial-c7-t1-disc-and-foramina'],None
    yield 'axial-c7-t1-nucleus-removal-interface','nucleus',DIAG['axial-c7-t1-disc-and-foramina'],'nucleus'
    for side,sgn in (('left',1),('right',-1)):
        yield f'oblique-{side}-c8-intact-ganglion-tissue',side+'-c8-intact',exit_plane(sgn),None
        yield f'oblique-{side}-c8-foraminal-dissection-interface',side+'-c8-dissection',exit_plane(sgn),'exit'

def source(scope):
    root=a.RUN/scope/'field/export'
    return root/'section-source.10d',root/((a.SLUG if scope=='whole' else scope)+'.sdfb')

def f32(v):
    return unpack('<f',pack('<f',v))[0]

def caps_function():
    body=inspect.getsource(PROBES['section_caps'])
    body=body.replace('def section_caps(path, plane):','def section_caps(path, plane, negative=False):')
    body=body.replace('s=[sample(c) for c in cells]','s=[(-1 if negative else 1)*sample(c) for c in cells]')
    body=body.replace('q=p[0]','q=tuple(map(f32,p[0])); r=tuple(map(f32,r)); t=tuple(map(f32,t))')
    body=body.replace('if area_tri<1.e-18:continue','if area_tri==0:continue')
    env={**PROBES,'f32':f32}
    exec(body,env)
    return env['section_caps']

CAPS=caps_function()

def inside(q,loop):
    x,y=q
    return sum((u[1]>y)!=(v[1]>y) and x<(v[0]-u[0])*(y-u[1])/(v[1]-u[1])+u[0]
               for u,v in zip(loop,loop[1:]+loop[:1]))%2

def area(loop):
    return abs(sum(u*w-v*z for (u,v),(z,w) in zip(loop,loop[1:]+loop[:1])))/2

def emit():
    rows=[a.NOTICE.replace('# ','// '),'requires [capability("capability.invoke")];']
    ins=[]
    out={}
    for i,(name,scope,plane,_) in enumerate(all_cuts()):
        token=f'parent{i}'
        ins.append((token,'10d',source(scope)[0]))
        rows.append(a.native.invoke(f'section{i}','manifold.configure_interactive_cutaway',f'{{source:"{token}",plane_abcd:{list(plane)}}}'))
        out[name+'.json']=f'section{i}.descriptor'
    a.native.execute_vibe(a.RUN/'descriptors-final',a.native.source(rows,out),'cuts.hmc',ins)

def describe(source,plane):
    measured=a.surface.cut_contours(a.surface.mesh_surface(source),plane)
    return [dict(areaMm2=c['areaMm2'],centroidM=c['centroidM'],nestingDepth=c['nestingDepth'])
            for c in measured['loops']]

def probe():
    data={}
    for name,scope,plane,kind in all_cuts():
        leaf,field=source(scope)
        descriptor=a.RUN/'descriptors-final/export'/(name+'.json')
        d=json.loads(descriptor.read_bytes())
        normalError=max(abs(x-y) for x,y in zip(d['plane_abcd'],plane))
        assert d['source_sha256']==a.native.sha(leaf) and normalError<1e-7,(name,normalError)
        plane=tuple(d['plane_abcd'])
        row=dict(section=a.native.pin(descriptor),sectionSource=a.native.pin(leaf),signedField=a.native.pin(field),planeAbcd=plane,
                 rawNativeLumenTriangles=d['lumen_triangles'],rawNativeTissueTriangles=d['cut_wall_triangles'],
                 physicalContours=describe(leaf,plane),member=('outputs/sections/' if kind else 'outputs/diagnostics/')+name+'.json')
        data[name]=row
        if not kind:
            print(name,'raw',row['rawNativeLumenTriangles'],row['rawNativeTissueTriangles'],flush=True)
            continue
        side=name.split('-')[1] if kind=='exit' else None
        axes=[k for k in range(3) if k!=max(range(3),key=lambda i:abs(plane[i]))]
        def project(p):
            return tuple(p[k]*1e8 for k in axes)
        seed=(0.,0.,-.002) if kind=='canal' else (0,.013,.0191) if kind=='nucleus' else (
               (.0161 if side=='left' else -.0161),.01165,.00194)
        loops=PROBES['mesh_planes'](leaf,plane)
        matched=[p for p in loops if inside(project(seed),p)]
        assert len(matched)==2,(name,len(matched),row['physicalContours'])
        inner=min(matched,key=area)
        positive=CAPS(field,plane)
        negative=CAPS(field,plane,negative=True)
        assert len(positive)==row['rawNativeLumenTriangles'],(name,len(positive),row['rawNativeLumenTriangles'])
        row['independentTissueCount']=len(negative)
        row['tissueTriangles']=sum(sum(inside(project(p),loop) for loop in loops)%2 for p in negative)
        row['targetIri']=a.TARGETS[kind]
        row['sourceSha256']=a.native.sha(leaf)
        row['registeredInnerBoundaryCapTriangles']=sum(inside(project(p),inner) for p in positive)
        if kind=='canal':
            row['mode']='true-lumen'
            row['genuineLumenTriangles']=row['registeredInnerBoundaryCapTriangles']
            row['wholePhysicalReference']=describe(CONSTITUENTS/'t1.10d',plane)
        else:
            row['mode']='tissue-occupied-dissection-interface'
            tissue=CONSTITUENTS/('c7-t1-nucleus-pulposus.10d' if kind=='nucleus' else side+'-c8-spinal-nerve-and-ganglion.10d')
            intact_scope='intact' if kind=='nucleus' else side+'-c8-intact'
            intact_name='axial-c7-t1-intact-nucleus-tissue' if kind=='nucleus' else f'oblique-{side}-c8-intact-ganglion-tissue'
            intact_leaf,intact_field=source(intact_scope)
            occupying=PROBES['mesh_planes'](tissue,plane)
            assert len(occupying)==1,(name,len(occupying))
            occ=occupying[0]
            qualified=sum(inside(project(i),inner) and inside(project(i),occ) for i in positive)
            nt=CAPS(intact_field,plane,negative=True)
            actual=PROBES['mesh_planes'](intact_leaf,plane)
            tissue_registered=sum(inside(project(p),occ) and sum(inside(project(p),loop) for loop in actual)%2 for p in nt)
            ratio=area(occ)/area(inner)
            row.update(genuineLumenTriangles=qualified,trueRemovedOccupantCentroidCount=qualified,
                       intactTissueSection=a.native.pin(a.RUN/'descriptors-final/export'/(intact_name+'.json')),
                       intactTissueMember='outputs/diagnostics/'+intact_name+'.json',
                       intactTissueSourceSha256=a.native.sha(intact_leaf),
                       intactTissueSource=a.native.pin(intact_leaf),qualifiedIntactTissueTriangles=tissue_registered,
                       originalOccupant=a.native.pin(tissue),qualifiedOriginalOccupantAreaMm2=area(occ)*1e-10/abs(plane[max(range(3),key=lambda i:abs(plane[i]))]),
                       originalOccupancyAreaFraction=ratio,
                       radialDepth={'dMin':0.,'dMax':min(1.,sqrt(ratio)),'criterion':'Area-equivalent normalized intrinsic cross-sectional radial extent; full original native occupant centroid inclusion is the scoring mask.'})
        row['offTargetComponents']=0
        row['excludedBoundaryTriangles']=row['rawNativeLumenTriangles']-row['genuineLumenTriangles']
        print(name,'qualified',row['genuineLumenTriangles'],'raw',row['rawNativeLumenTriangles'],'tissue',row['tissueTriangles'],'intact',row.get('qualifiedIntactTissueTriangles'),flush=True)
    a.native.save(a.RUN/'native-section-probe-final.json',data)

if __name__=='__main__':
    {'emit':emit,'probe':probe}[sys.argv[1]]()
