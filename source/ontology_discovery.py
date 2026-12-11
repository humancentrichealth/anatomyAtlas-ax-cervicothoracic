# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
import json
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import author as a

LABELS=['sixth cervical vertebra','seventh cervical vertebra','first thoracic vertebra','second thoracic vertebra','third thoracic vertebra','fourth thoracic vertebra','fifth thoracic vertebra','first rib','vertebral canal','nucleus pulposus','annulus fibrosus disci intervertebralis','intervertebral foramen','eighth cervical spinal nerve','first thoracic spinal nerve','ligamentum nuchae','supraspinous ligament','suprapleural membrane','zygapophysial joint','facet joint','intervertebral disc','spinal nerve ganglion','spinal nerve','articular capsule','dorsal root ganglion','cervical vertebra','thoracic vertebra','epineurium']
RDFS='http://www.w3.org/2000/01/rdf-schema#label'

def lookup(record):
    kind,term=record
    base=Path('C:/github/ontology/biomedical')/kind/(kind.casefold()+'.q42')
    log=a.HERE/'ontology-discovery'/(kind+'-'+term.replace(' ','-')+'.log')
    query='SELECT ?iri WHERE { ?iri <'+RDFS+'> '+(json.dumps(term.capitalize())+'@en' if kind=='FMA' else json.dumps(term))+' . }'
    return (kind,term,a.native.sparql(base,query,log))

if __name__=='__main__':
    pairs=[(kind,term) for kind in ('FMA','uberon') for term in LABELS]
    with ThreadPoolExecutor(max_workers=4) as ex:
        rows=list(ex.map(lookup,pairs))
    a.native.save(a.HERE/'ontology-discovery/exact-labels.json',{'results':rows})
    for x in rows:
        if x[2]:print(x)
