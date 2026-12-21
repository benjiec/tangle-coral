"""Stage a run locally. Publishing requires passing the checks in test_run.py."""
from hashlib import sha256
from collections import Counter
import reannotate as a
import trees, pathways, gaps, flanks
from pathlib import Path

def digest(path):
    return sha256(path.read_bytes()).hexdigest()

def inputs():
    sources=list(a.SEQUENCES.glob('*.tsv'))+[a.SEQUENCES/n for n in ['sequences_all.faa','sequences_all_unique.faa','README','Annotation_Instructions','Speculation']]
    return [(p.name,digest(p)) for p in sorted(sources) if p.name!='sequence_cluster_annotation.tsv']+[(a.BASE.name,digest(a.BASE))]

def run():
    before=inputs()
    data=a.prepare()
    pathways.apply(data)
    gaps.screen(data)
    flanks.run(data)
    baseline={p:f.copy() for p,f in data.items()}
    trees.apply(data,trees.study())
    assert all({k:v for k,v in f.items() if k not in (a.NOTE,a.CITE)}==
               {k:v for k,v in baseline[p].items() if k not in (a.NOTE,a.CITE)} for p,f in data.items())
    a.save(data)
    changes=[]
    for c,p in a.rep.items():
        prev=next(m for m in a.clusters[c] if a.old[m])
        for t in sorted(a.old[prev].keys()|data[p].keys()):
            v,w=a.old[prev].get(t,''),data[p].get(t,'')
            if v!=w and t not in (a.NOTE,a.CITE):
                changes.append((c,prev,p,t,v,w))
    trees.write('changes.tsv','Cluster|Previous member|Member|Field|Before|After',changes)
    assert before==inputs()
    trees.write('inputs.tsv','File|SHA256',before)
    print(Counter(r[3] for r in changes))
if __name__=='__main__':run()
