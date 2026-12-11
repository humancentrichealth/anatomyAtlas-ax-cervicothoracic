# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Wave 59 A native profile/part assembly with direct regional depth sources."""
import importlib.util
import json
import os
from pathlib import Path
import sys
import profiles

HERE=Path(__file__).resolve().parent
PROD=HERE.parent.parent

def load(name,path):
    spec=importlib.util.spec_from_file_location(name,path)
    module=importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module

gold=load('wave59_a',PROD/'anatomy-wave59/limb-ankle-subtalar-r2/author.py')
native=load('native_profile_util',PROD/'anatomy-wave68/rt-actions-vibescript-r2/author.py')
surface=load('section_geometry',PROD/'anatomy-wave67/found-field-topology-r2/author.py')
native.HERE=HERE
ASSET='urn:qualia:anatomy:medical-atlas:cervicothoracic:adult-reference:female-complete-c6-to-t5-cervicothoracic-vertebrae-discs-zygapophyseal-capsules-ligamentum-nuchae-and-first-rib-sibson-dome-skl2:r3'
SLUG=ASSET.split(':')[-2]
JOB='AX-CERVICOTHORACIC'
PRODUCER='w82-p1-ax-cervicothoracic-c6-t5'
NOTICE=native.NOTICE
TARGETS={key:ASSET+'#'+suffix for key,suffix in (
    ('canal','cervicothoracic-c6-t5-vertebral-canal-lumen'),
    ('nucleus','cervicothoracic-c7-t1-nucleus-pulposus-chamber'),
    ('exit','cervicothoracic-c8-t1-intervertebral-foraminal-exit'))}
WALL=ASSET+'#cervicothoracic-osseous-and-soft-tissue'
NEUTRAL=ASSET+'#neutral-section-positive'
RUN=HERE/os.environ.get('W82_C6T5_RUN','attempt-e')
COLOURS={'bone':[.86,.83,.72,1],'core':[.47,.74,.90,1],'disc':[.59,.60,.70,1],
         'facet':[.58,.43,.61,1],'rib':[.86,.83,.72,1],'dome':[.59,.75,.73,1],
         'nerve':[.86,.64,.33,1],'ligament':[.72,.61,.64,1]}

def part_names():
    levels=profiles.LEVELS
    segments=[a+'-'+b for a,b in zip(levels,levels[1:])]
    return (list(levels)+[f'{s}-disc-annulus' for s in segments]+[f'{s}-nucleus-pulposus' for s in segments]+
            [f'{side}-{s}-zygapophyseal-capsule' for s in segments for side in ('left','right')]+
            [f'{side}-{key}' for key in ('first-rib','sibson-suprapleural-dome','c8-spinal-nerve-and-ganglion','c8-foraminal-epineurial-sleeve','t1-spinal-nerve-and-ganglion') for side in ('left','right')]+
            ['nuchal-to-supraspinous-ligament'])

def rig():
    rows=[f'{{iri:"{ASSET}",swing_twist_rad:[0,0,0,0]}}']
    parent={}
    for i,name in reversed(list(enumerate(profiles.LEVELS))):
        p=len(rows)-1
        n=profiles.HEIGHT[max(0,i-1)]-profiles.HEIGHT[i] or 23
        parent[name]=len(rows)
        angle=.11 if i<2 else .075
        rows.append(f'{{iri:"{ASSET}#{name}",parent:{p},bone_length_m:{n*.001},swing_twist_rad:[{angle},{angle},-{angle},{angle}],epistemic_tier:6,confidence_q8:153}}')
    for name in part_names()[7:]:
        p=next((parent[level] for level in profiles.LEVELS if name.startswith(level+'-') or '-'+level+'-' in name),parent['t1'])
        rows.append(f'{{iri:"{ASSET}#{name}",parent:{p},bone_length_m:0.008,swing_twist_rad:[0,0,0,0]}}')
    rows.extend(f'{{iri:"{item}",parent:0,bone_length_m:0.02,swing_twist_rad:[0,0,0,0]}}' for item in TARGETS.values())
    return '['+','.join(rows)+']'

def loft(rows,name,rings,periodic=False):
    encoded=json.dumps([[[round(v*.001,9) for v in p] for p in ring] for ring in rings],separators=(',',':'))
    rows.append(native.invoke(name,'manifold.loft',f'{{sections:{encoded},interpolation:"linear",caps:{str(not periodic).lower()}}}'))
    if periodic:
        welded=name+'_welded'
        rows.append(native.invoke(welded,'manifold.realize_instances',f'{{instances:{{prototype:{name},points:[[0,0,0]]}}}}'))
        return welded
    return name

def make(scope,field=False):
    geometry_scope='exit' if scope=='exit-neutral' else scope
    rows=[NOTICE.replace('# ','// '),'requires [capability("capability.invoke")];']
    parts=[]
    outputs={}
    def add(name,var,style,export=False):
        parts.append(f'{{key:"{name}",semantic_id:"{ASSET}#{name}",mesh:{var},color:{COLOURS[style]},shading:"smooth"}}')
        if export and not field:
            tag='leaf'+str(len(parts))
            rows.append(native.invoke(tag,'manifold.compile_10d',f'{{mesh:{var},entity_iri:"{ASSET}#{name}"}}'))
            outputs['constituents/'+name+'.10d']=tag

    for i,name in enumerate(profiles.LEVELS):
        if scope=='whole' or scope=='canal' and i==2 or geometry_scope=='exit' and i in (1,2):
            var=loft(rows,'bone'+str(i),profiles.bone(i),True)
            add(name,var,'bone',True)
    for i,(above,below) in enumerate(zip(profiles.LEVELS,profiles.LEVELS[1:])):
        name=above+'-'+below
        if scope=='whole' or geometry_scope in ('nucleus','intact','exit') and i==1:
            outer=loft(rows,'disc'+str(i),profiles.disc(i))
            core=loft(rows,'interface'+str(i),profiles.disc(i,True))
            shell='annulus'+str(i)
            rows.append(native.invoke(shell,'manifold.boolean_3d',f'{{a:{outer},b:{core},op:"difference"}}'))
            add(name+'-disc-annulus',shell,'disc',True)
            if scope!='nucleus':
                inner=loft(rows,'core'+str(i),profiles.disc(i,True,.07))
                add(name+'-nucleus-pulposus',inner,'core',True)
    for side,sign in (('left',1),('right',-1)):
        if geometry_scope in ('whole','exit'):
            for i,(above,below) in enumerate(zip(profiles.LEVELS,profiles.LEVELS[1:])):
                if scope=='whole' or i==1:
                    key=side+'-'+above+'-'+below+'-zygapophyseal-capsule'
                    tag=key.replace('-','_')
                    outer=loft(rows,tag+'_capsule',profiles.facet(i,sign))
                    inner=loft(rows,tag+'_space',profiles.facet(i,sign,True))
                    rows.append(native.invoke(tag,'manifold.boolean_3d',f'{{a:{outer},b:{inner},op:"difference"}}'))
                    add(key,tag,'facet',True)
            key=side+'-c8-spinal-nerve-and-ganglion'
            add(key,loft(rows,side+'_root',profiles.root(sign)),'nerve',True)
            key=side+'-c8-foraminal-epineurial-sleeve'
            add(key,loft(rows,side+'_c8_sleeve',profiles.nerve_window(sign)[0],True),'ligament',True)
            if scope=='whole':
                key=side+'-t1-spinal-nerve-and-ganglion'
                add(key,loft(rows,side+'_root_t1',profiles.root(sign,2)),'nerve',True)
        if scope in (side+'-c8-intact',side+'-c8-dissection'):
            sleeve,occupied=profiles.nerve_window(sign)
            name=side+'-c8-foraminal-epineurial-sleeve'
            add(name,loft(rows,'drg_sleeve',sleeve,True),'ligament',True)
            if scope.endswith('intact'):
                add(side+'-c8-spinal-nerve-and-ganglion',loft(rows,'drg_occupant',occupied),'nerve',True)
        if scope=='whole':
            add(side+'-first-rib',loft(rows,side+'_rib',profiles.first_rib(sign)),'rib',True)
            add(side+'-sibson-suprapleural-dome',loft(rows,side+'_dome',profiles.dome(sign)),'dome',True)
    if scope=='whole':
        add('nuchal-to-supraspinous-ligament',loft(rows,'band',profiles.posterior_band()),'ligament',True)
    rows.append(native.invoke('joined','manifold.sweep_assembly_profile','{title:"C6 to T5 anatomical transition",parts:['+','.join(parts)+']}'))
    outputs.update({'profile-assembly.10d':'joined.container_10d'})
    if field:
        entity=ASSET if scope=='whole' else ASSET+'#'+scope+'-section-source'
        res=56 if scope=='whole' else 48
        iri=TARGETS['exit'] if scope.endswith('-c8-dissection') else TARGETS.get(scope,NEUTRAL)
        args=f'{{mesh:joined.mesh,entity_iri:"{entity}",wall_iri:"{WALL}",lumen_iri:"{iri}",resolution:{res},padding:0.003,narrow_band_voxels:4.0}}'
        rows.append(native.invoke('sealed','manifold.seal_sdf_brick_10d',args))
        outputs.update({'section-source.10d':'sealed.asset',(SLUG if scope=='whole' else scope)+'.sdfb':'sealed.field'})
        if scope=='whole':
            rows.append(native.invoke('rigged','kinetics.compile_skl2_rig',f'{{source:sealed.asset,joints:{rig()}}}'))
            outputs[SLUG+'.10d']='rigged.container_10d'
    folder=RUN/scope/('field' if field else 'raw')
    native.execute_vibe(folder,native.source(rows,outputs),'profile.hmc')
    leaf=folder/'export/profile-assembly.10d'
    if not field:
        native.save(folder/'topology.json',native.inspect_leaf(leaf))
        native.save(folder/'crossings.json',native.intersection_screen(native.decode_geometry(leaf)))
    return leaf

if __name__=='__main__':
    make(sys.argv[1],len(sys.argv)>2 and sys.argv[2]=='field')
