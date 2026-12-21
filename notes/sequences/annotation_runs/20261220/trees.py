"""Tree coverage and leave-one-sequence-cluster-out comparison."""
from collections import Counter, defaultdict
import csv
import re
import reannotate as a

core={'DD':{'Death'},'TIR':{'TIR','TIR_2'},'CARD':{'CARD','CARD_2'},'DED':{'DED'}}

def write(file,header,records):
    with (a.RUN/file).open('w',newline='') as out:
        w=csv.writer(out,delimiter='\t',lineterminator='\n')
        w.writerow(header.split('|'))
        w.writerows(records)

def vote(mapping,holdout):
    counts=Counter(v for k,v in mapping.items() if k!=holdout and v)
    if counts:
        val,n=counts.most_common(1)[0]
        if n>=2 and n*2>sum(counts.values()):
            return val
    return ''

def mode(values):
    c=Counter(values)
    if c:
        v,n=c.most_common(1)[0]
        if 2*n>sum(c.values()):
            return v
    return ''

def context(t,p):
    if p in a.invalid or not core[t].intersection(a.ordered(p)):return ''
    return '+'.join(sorted(set(a.ordered(p))-core[t])) or 'alone'

def study():
    nodes={(t,i):(parent,int(n),s,b) for t,i,parent,n,s,b,l in a.rows('domain_tree_nodes.tsv')}
    leaves=defaultdict(set)
    for t,i,r in a.rows('domain_tree_members.tsv'):
        assert r not in leaves[t,i]
        leaves[t,i].add(r)
    assert set(leaves)==set(nodes)
    strong={}
    for key,(parent,n,s,b) in nodes.items():
        assert len(leaves[key])==n
        if parent:assert leaves[key]<leaves[key[0],parent]
        if s and b and float(s)>=80 and float(b)>=95:strong[key]=n
    proteins=defaultdict(set)
    for dc,d,p,t in a.rows('domain_cluster.tsv'):
        if t in core:proteins[t,dc].add(a.alias[p])
    assert set(proteins)=={(t,next(iter(ds))) for (t,i),ds in leaves.items() if len(ds)==1}
    def inventory(t,ps):
        grouped=defaultdict(list)
        for p in sorted(ps):
            if p not in a.human and (v:=context(t,p)):
                grouped[a.group[p]].append(v)
        return {c:mode(v) for c,v in grouped.items()}
    summaries=[]; near={}; inv={}; bench=[]
    for (t,i),n in sorted(strong.items(),key=lambda item:item[1]):
        ds=leaves[t,i]
        for d in ds:near.setdefault((t,d),i)
        ps=set.union(*(proteins[t,d] for d in ds))
        inv[t,i]=inventory(t,ps)
        parent,_,s,b=nodes[t,i]
        summaries.append([t,i,n,s,b,len(ps),len(ps&a.human),len({a.group[p] for p in ps}),
                          a.spcount(ps),len(inv[t,i]),max(len(proteins[t,d]) for d in ds),
                          ', '.join(sorted(ds))])
    write('branches.tsv','Type|Node|Leaves|SH-aLRT|UFBoot|Proteins|Human|Sequence clusters|Species|Nonhuman clusters with Pfam|Largest leaf proteins|Representatives',summaries)
    for (t,d),i in sorted(near.items()):
        dc=inventory(t,proteins[t,d])
        for c,obs in dc.items():
            if not obs:continue
            base=vote(dc,c)
            pooled=vote(inv[t,i],c)
            present=lambda mp:vote({k:v for k,v in mp.items() if v!='alone'},c)
            bench.append([t,i,d,c,obs,base,pooled,base==obs if base else '',pooled==obs if pooled else '',present(dc),present(inv[t,i])])
    write('tree_holdout.tsv','Type|Node|Domain cluster|Held out sequence cluster|Observed context|Domain vote|Tree vote|Domain correct|Tree correct|Domain vote excluding alone|Tree vote excluding alone',bench)
    return near,nodes,proteins

def apply(data,study_results):
    near,nodes,proteins=study_results
    audit=[]
    def node(t,short):
        return next(i for k,i in nodes if k==t and i.startswith(short))
    def members(t,short):
        return set.union(*(proteins[t,d] for k,i,d in a.rows('domain_tree_members.tsv') if k==t and i.startswith(short)))
    first=members('TIR','N3feb86')
    second=members('TIR','N30dc64')
    tandem=a.clusters['CAH3144373.1']
    assert set(tandem)<=first&second
    for p in tandem:
        h=[x for x in a.arch[p] if x.id=='PF13676']
        assert len(h)==2 and h[0].end<h[1].start
        for idx,prefix in enumerate(['N3feb86','N30dc64'],1):
            assert any(t=='TIR' and d.endswith('_domain_'+str(idx)) and near[t,dc].startswith(prefix) for t,d,dc in a.domains[p])
    dd=members('DD','N632a22')
    tir=members('TIR','N44666c')
    both=dd&tir
    for c,p in a.rep.items():
        f=data[p]
        hits={(t,near[t,d]) for t,_,d in a.domains[p] if (t,d) in near}
        note=''; tag='No supported branch for selected member'
        if hits:tag='No additional assignment'
        if c=='CAH3144373.1':
            tag='Copy distinction'
            note=f'All {len(tandem)} proteins have separate TIR_2 spans. First copies map to TIR N3feb86 and second copies to N30dc64 across {a.spcount(tandem)} species. Distinct partners remain unresolved.'
        elif p in both and 'Death' in a.ordered(p) and 'TIR' in a.layout(p):
            tag='Recurring combination'
            hits.update([('DD',node('DD','N632a22')),('TIR',node('TIR','N44666c'))])
            note='DD N632a22 and TIR N44666c coincide in this protein and recur together across multiple clusters. Human MyD88 NP_001166039.2 shares this TIR branch but its DD maps elsewhere. Do not transfer the human DD partner.'
        elif any(i.startswith('N47af66') for t,i in hits) and p not in a.human:
            tag='Mixed context warning'
            note='CARD N47af66 includes human BCL10 and proteins with PDZ or C14 regions. Branch membership alone cannot resolve recruitment specificity.'
        elif any(i.startswith('N53811') for t,i in hits) and 'NHL' in a.ordered(p):
            tag='Architecture corroboration'
            note='Both DED clusters in N53811 include NHL-bearing proteins. Check repeat copy number before grouping isoforms.'
        elif any(i.startswith('Nefe7a') for t,i in hits) and 'TRADD-like_N' in a.ordered(p):
            tag='Architecture corroboration'
            note='Both DED clusters in Nefe7a include TRADD-like_N contexts. This leaves TNFR recruitment unresolved.'
        if note:
            f[a.NOTE]+=' '+note
            f[a.CITE]+=', '+', '.join('domain_tree_members.tsv:'+t+'/'+i for t,i in sorted(hits))
        audit.append([c,p,tag,','.join(t+'/'+i for t,i in sorted(hits)),note])
    write('tree_effect.tsv','Cluster|Member|Decision|Supported nodes used or nearest|Added text',audit)
