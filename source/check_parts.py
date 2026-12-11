# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
"""Locate physical crossing pairs in the authored constituent assembly."""
from bisect import bisect_right
from collections import Counter
from itertools import accumulate
import json
import author as a

folder=a.RUN/'whole/raw'
elements=list((folder/'export/constituents').glob('*.10d'))
byname={x.stem:x for x in elements}
names=[]
segments=[u+'-'+v for u,v in zip(a.profiles.LEVELS,a.profiles.LEVELS[1:])]
names.extend(a.profiles.LEVELS)
for segment in segments:
    names.extend((segment+'-disc-annulus',segment+'-nucleus-pulposus'))
for side in ('left','right'):
    names.extend(side+'-'+s+'-zygapophyseal-capsule' for s in segments)
    names.extend(side+'-'+k for k in ('c8-spinal-nerve-and-ganglion','c8-foraminal-epineurial-sleeve','t1-spinal-nerve-and-ganglion','first-rib','sibson-suprapleural-dome') if side+'-'+k in byname)
names.append('nuchal-to-supraspinous-ligament')
b=list(accumulate(len(a.native.decode_geometry(byname[key])[1]) for key in names))
p,t=a.native.decode_geometry(folder/'export/profile-assembly.10d')
assert b[-1]==len(t)
crossings=json.loads((folder/'crossings.json').read_bytes())['properNonAdjacentCrossings']
pairs=Counter(tuple(sorted(names[bisect_right(b,i)] for i in entry)) for entry in crossings)
for k,n in pairs.most_common():
    print(n,*k)
