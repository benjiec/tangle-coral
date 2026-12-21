"""Compare motif flanks without using the matching six residues for scoring."""
import re
import reannotate as a
from trees import write

def compare(x,i,y,j):
    # One-based motif starts. Fixed offsets penalize indels and missing flanks.
    def identical(offset):
        left=i-1+offset; right=j-1+offset
        return (0<=left<len(x) and 0<=right<len(y) and
                x[left]==y[right] and x[left] in 'ACDEFGHIKLMNPQRSTVWY')
    return sum(map(identical,range(-12,0))),sum(map(identical,range(6,18)))

def run(data):
    out=[]
    for c,p in a.rep.items():
        f=data[p]
        site=re.search(r'(\S+) carries ([A-Z]{6}) at (\d+)–',f[a.NOTE])
        if not site:continue
        src,word,start=site.groups()
        if not {'Death','DED'}&set(a.ordered(src)):continue
        start=int(start)
        if any(h.start<=start+5 and h.end>=start for h in a.arch[src]):continue
        species={}; observed=set()
        for m in a.clusters[c]:
            if m in a.human or m in a.invalid or a.species[m]==a.species[src] or not a.db[m]:continue
            if not set(a.ordered(m))&set(a.ordered(src))&{'Death','DED'}:continue
            sp=a.species[m]; observed.add(sp)
            for j,w in a.strict(m):
                if any(h.start<=j+5 and h.end>=j for h in a.arch[m]): continue
                x,y=compare(a.seq[src],start,a.seq[m],j)
                rank=(min(x,y),x+y,m,j,w,x,y)
                if sp not in species or rank>species[sp]:species[sp]=rank
        for sp in sorted(observed):
            hit=species.get(sp)
            out.append([c,src,word,start,sp]+(list(hit[2:]) if hit else ['']*5))
        if observed:
            n=sum(h[0]>=6 for h in species.values())
            f[a.NOTE]+=f' For {word} at {start} in {src}, {n}/{len(observed)} other sampled species have a strict motif with at least 6 of 12 identical residues on each flank (ungapped).'
            f[a.CITE]+=', annotation_runs/20261220/flanks.tsv:'+c
    write('flanks.tsv','Cluster|Reference|Motif|Start|Other species|Best member|Start in member|Member motif|Left identities of 12|Right identities of 12',out)
