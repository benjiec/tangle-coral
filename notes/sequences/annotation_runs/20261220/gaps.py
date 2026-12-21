"""Screen for missing connections, without treating species co-presence as binding."""
import reannotate as a
from trees import write

def screen(data):
    myd=set();tnfr=set();traf=set()
    for m in a.group:
        if m in a.human or not a.db[m] or m in a.invalid:continue
        s=a.layout(m)
        if 'Death' in s and 'TIR' in s and a.ko.get(m)=='K04729':myd.add(a.species[m])
        if 'TNFR_c6' in s and 'Death' in s and len(a.membrane(m))==1:
            if all(any(z==side and u<=h.start and h.end<=v for z,u,v in a.tm[m])
                   for h in a.arch[m] for term,side in [('TNFR_c6','outside'),('Death','inside')] if a.short(h)==term):
                tnfr.add(a.species[m])
        if a.ko.get(m)=='K03175' and 'MATH' in s:traf.add(a.species[m])
    rows=[]; kinase=[]
    for c,p in a.rep.items():
        if p in a.human:continue
        members=[];words=[];clean=[];flagged=[]
        for m in a.clusters[c]:
            if m in a.human or m in a.invalid or 'Death' not in a.ordered(m):continue
            members.append(m)
            for start,w in a.strict(m):
                words.append(m)
                if any(h.start<=start+len(w)-1 and h.end>=start for h in a.arch[m]):
                    flagged.append(m)
                else:clean.append(m)
        if not members:continue
        dual=[m for m in members if any(h.id in a.PK for h in a.arch[m])]
        for m in dual:
            profiles=sorted({prof for t,d,dc in a.domains[m] if t=='PK' for score,prof in a.prof[d] if 'STE11' in prof})
            kinase.append([c,p,m,a.species[m],a.layout(m),a.ko.get(m,''),','.join(profiles),
                          ', '.join(f'{w} {start}–{start+len(w)-1}' for start,w in a.strict(m))])
        if dual:
            example=next((m for m in dual if m in clean),dual[0])
            data[p][a.NOTE]+=f' DD and kinase occur together in {len(dual)} nonhuman members, including {example} ({a.layout(example)}). {len(set(dual)&set(clean))} of these carry a strict TRAF6 motif outside the resolved domains.'
            data[p][a.CITE]+=', annotation_runs/20261220/dd_kinase.tsv:'+c

        spp={a.species[m] for m in clean}
        ex=next((m for m in clean if a.species[m] in traf&myd),next(iter(clean),''))
        rows.append([c,p,a.layout(p),len(set(members)),len(set(words)),len(set(flagged)),len(set(clean)),len(spp),
                     len(spp&traf),len(spp&traf&myd),len(spp&traf&tnfr),ex,', '.join(sorted(spp&traf&myd)),', '.join(sorted(spp&traf&tnfr))])
        if 'Death' in a.ordered(p) and words:
            data[p][a.NOTE]+=f' In this cluster {len(set(clean))}/{len(members)} nonhuman DD-bearing proteins have a TRAF6 pattern outside resolved Pfam spans after excluding incompatible topology where available. Among species with these motifs, {len(spp&traf&myd)} also have both K03175 MATH and K04729 DD–TIR proteins. Co-occurrence leaves physical recruitment untested.'
            data[p][a.CITE]+=', annotation_runs/20261220/bridge_screen.tsv:'+c
    write('bridge_screen.tsv','Cluster|Member|Selected architecture|DD proteins|Motif carriers|Has overlapping motif|Has nonoverlapping motif|Species with nonoverlapping motif|Also TRAF6 proxy|Also TRAF6 and MyD88 proxies|Also TRAF6 and TNFR proxies|Example|MyD88 overlap species|TNFR overlap species',sorted(rows,key=lambda r:-r[9]))
    write('dd_kinase.tsv','Cluster|Selected|Member|Species|Pfam order|Passing KO|STE11 profile hit|TRAF6 motif positions',kinase)
    print('anchor species',len(myd),len(traf),len(tnfr))
