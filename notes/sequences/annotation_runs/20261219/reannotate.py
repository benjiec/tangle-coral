"""Rebuild annotations from local evidence. Run with venv-coral from any directory."""
import csv
import re
from bisect import bisect_right
from collections import Counter, defaultdict, namedtuple
from pathlib import Path
from statistics import median
from Bio import SeqIO, Align
from Bio.Align import substitution_matrices

RUN = Path(__file__).resolve().parent
SEQUENCES = RUN.parents[1]
BASE = RUN / 'pre_reannotation_20261219.tsv'
OUT = RUN / 'reannotated.tsv'
AUDIT = RUN / 'evidence.tsv'
HEADER = ['Cluster Member', 'Annotation Type', 'Annotation Value']
PK = {'PF00069','PF07714'}
Hit = namedtuple('Hit','id start end left right score')
def fasta(path):
    with open(SEQUENCES / path) as stream:
        yield from SeqIO.parse(stream, 'fasta')

def rows(path, delimiter='\t'):
    with open(SEQUENCES / path, newline='') as f:
        reader = csv.reader(f, delimiter=delimiter, quoting=csv.QUOTE_NONE)
        next(reader)
        yield from reader

def architecture(hits):
    # Retain the strongest overlapping model. Stitch complementary kinase segments
    # only when they progress along the same HMM rather than restarting it.
    kept = []
    for h in sorted(set(hits), key=lambda h:(-h.score,h)):
        if not any(min(h.end,k.end)-max(h.start,k.start)+1 >
                   .45*min(h.end-h.start+1,k.end-k.start+1) for k in kept):
            kept.append(h)
    out = []
    for h in sorted(kept,key=lambda x:x.start):
        prev = next((x for x in reversed(out) if x.id in PK), None)
        if (prev and h.id == prev.id and prev.right < 225 and h.left >= prev.right-30
                and h.right > prev.right and h.left > 35):
            out[out.index(prev)] = Hit(h.id,prev.start,h.end,prev.left,h.right,prev.score+h.score)
        else:
            out.append(h)
    return out

clusters, domains, dmembers, prof, motifs, tm, pf, kos, labels = [defaultdict(list) for _ in range(9)]
scores, human_scores = defaultdict(list), defaultdict(list)
species, human, old, loc, rna, db = {}, set(), defaultdict(dict), {}, Counter(), defaultdict(set)
def load():
    global names, seq, clan, arch, group, ko, rep
    for table in (clusters, domains, dmembers, prof, motifs, tm, pf, kos, labels,
                  scores, human_scores, species, human, old, loc, rna, db):
        table.clear()
    genomes = {r[0]:r for r in rows('genomes.tsv')}
    for p,g,_,_,length in rows('sequences.tsv'):
        if int(length)<1:
            raise ValueError(p)
        db[p].add(g)
        species[p] = genomes[g][-1] or genomes[g][2]
        if genomes[g][2]=='9606':
            human.add(p)
    global alias
    first={}
    originals={}
    for folder in 'dd ded card tir pk tnfr traf p62 birc2 tak1 ikk ikb nfkb sod2'.split():
        for r in fasta(f'../{folder}/sequences_all.faa'):
            protein=str(r.seq)
            first.setdefault(protein,r.id)
            originals[r.id]=protein
    seq={accession:protein for protein,accession in first.items()}
    alias={p:first[protein] for p,protein in originals.items()}
    assert len(first)==len(seq)
    global invalid
    invalid={p for p,g,_,_,length in rows("sequences.tsv") if len(seq[p])!=int(length)}
    names = dict(rows('sequence_assigned_names.tsv'))
    clan = {r[0]:r[3:] for r in rows('Pfam-A.clans.tsv')}
    for c,p in rows('sequence_cluster.tsv'):
        clusters[c].append(p)
    group = {p:c for c,ms in clusters.items() for p in ms}
    assert len(group)==sum(map(len,clusters.values()))
    for p in group.keys()-species.keys():
        assert "_TRINITY_" in p and "|" in p
        species[p]=p.split("|")[-1].replace("_"," ").capitalize()
    if not group.keys() <= species.keys() or group.keys()!=seq.keys():
        raise ValueError('Cluster and FASTA inventories disagree')
    for p,t,v in rows(BASE):
        old[p][t]=v
    for r in rows('sequence_deeploc.tsv',','):
        loc[r[0].split(':')[-1]]=r[1:4]
    for r in rows('sequence_deeptm.tsv'):
        tm[r[3]].append((r[6],int(r[10]),int(r[11])))
    for r in rows('locus_rnaseq_evidence.tsv'):
        rna[r[3]]+=float(r[4])
    for t,p in rows('profiles.tsv'):
        p=alias.get(p,p)
        if t not in labels[p]:
            labels[p].append(t)
    for r in rows('protein_pfam.tsv'):
        if r[3] not in invalid and r[4] in db[r[3]] and int(r[11])<=len(seq.get(r[3],'')):
            pf[r[3]].append(Hit(r[6].split('.')[0],*map(int,r[10:14]),float(r[15])))
    arch = {p:architecture(pf[p]) for p in group}
    for r in rows('protein_ko_assigned.tsv'):
        if r[3] not in invalid and r[4] in db[r[3]] and r[16] and float(r[18])==1 and float(r[15])>=float(r[16]):
            kos[r[3]].append(r[6])
    ko = {p:ks[0] for p,ks in kos.items() if len(set(ks))==1}
    for r in rows('sequence_motifs.tsv'):
        p=r[3]
        if p in group:
            a,b=int(r[10])+1,int(r[11])
            assert seq[p][a-1:b]==r[9]
            motifs[p].append((r[6],a,b,r[9]))
    accessions={}
    for dc,d,p,t in rows('domain_cluster.tsv'):
        canonical=alias[p]
        if p==canonical or not any(x==t and z==dc for x,y,z in domains[canonical]):
            domains[canonical].append((t,d,dc))
        dmembers[dc].append(canonical)
        accessions[d]=canonical
    for p,ds in domains.items():
        main={(t,dc) for t,d,dc in ds if d.startswith(p+'_')}
        domains[p]=[(t,d,dc) for t,d,dc in ds if d.startswith(p+'_') or not any(x==t for x,z in main)]
    for r in rows('domain_profile.tsv'):
        d,t,s=r[3],r[6],float(r[15])
        prof[d].append((s,t))
        scores[t].append(s)
        if accessions.get(d) in human:
            human_scores[t].append(s)
    for ss in scores.values():
        ss.sort()
    rep = {c:choose(c,ms) for c,ms in clusters.items()}

def choose(c,ms):
    candidates=[p for p in ms if p not in human]
    for p in candidates:
        if "Human Curated Name" in old[p]:
            return p
    if not candidates or c in candidates:
        return c
    typical = median(len(seq[p]) for p in candidates)
    return max(candidates,key=lambda p:(bool(arch[p]), -abs(len(seq[p])-typical),rna[p]>0,p))

def reference_matches():
    """Shortlist distinct human domains by shared tripeptides within each domain cluster."""
    domainseq={}
    for folder,stem in [('pk','pk'),('dd','dd'),('card','card'),('ded','ded'),
                        ('tir','tir'),('tnfr','tnfr'),('traf','math')]:
        for r in fasta(f'../{folder}/{stem}.faa'):
            domainseq[r.id]=re.sub('[^ARNDCQEGHILKMFPSTWYVBZX]','X',str(r.seq))
    refs=defaultdict(dict)
    index=defaultdict(lambda:defaultdict(list))
    def kmers(s):
        return {s[i:i+3] for i in range(len(s)-2)}
    for p in sorted(human):
        for _,d,dc in domains[p]:
            s=domainseq[d]
            if s not in refs[dc]:
                refs[dc][s]=p
                for word in kmers(s):
                    index[dc][word].append(s)
    aligner=Align.PairwiseAligner(mode='local',substitution_matrix=substitution_matrices.load("BLOSUM62"),
                                  open_gap_score=-11,extend_gap_score=-1)
    results={}
    for p in rep.values():
        if p in human:
            continue
        for t,d,dc in domains[p]:
            if not refs[dc]:
                continue
            s=domainseq[d]
            freq=Counter(r for w in sorted(kmers(s)) for r in index[dc][w])
            if not freq:
                continue
            sc,r=max((aligner.score(s,r),r) for r,_ in freq.most_common(6))
            if sc<=0:
                continue
            al=aligner.align(s,r)[0]
            paired=sum(b-a for a,b in al.aligned[0])
            results[d]=(refs[dc][r],round(100*al.counts().identities/al.length),
                        round(100*paired/max(len(s),len(r))),int(paired))
    return results

def short(h):
    return clan[h.id][0]

def ordered(p):
    return [short(h) for h in arch[p]]

def runs(items):
    from itertools import groupby
    for label,grouped in groupby(items):
        n=len(list(grouped))
        yield label if n==1 else f'{label} ×{n}'

def layout(p):
    return '–'.join(runs(ordered(p)))

def spcount(ms):
    return len({species[m] for m in ms})

def leading(ms):
    counts=Counter(ko[m] for m in ms if m in ko)
    if not counts:
        return '',0
    k,n=counts.most_common(1)[0]
    return (k,n) if n>sum(counts.values())/2 else ('',0)

def profile(t,d):
    ranked=sorted(prof[d],reverse=True)
    if not ranked:
        return ''
    s,k=ranked[0]
    pct=100*bisect_right(scores[k],s)/len(scores[k])
    desc=f'{t} best profile {k} {s:g} bits (at or above {pct:.0f}% of reported hits'
    if human_scores[k]:
        desc+=f', human median {median(human_scores[k]):.1f}'
    desc+=')'
    if len(ranked)>1:
        desc+=f' vs {ranked[1][1]} {ranked[1][0]:g}'
    return desc

def kinase_sites(p,h):
    # Use a local p38 reference alignment to distinguish catalytic sites from incidental hits.
    anchor=next(x for x in arch['NP_620582.1'] if x.id in PK)
    ref=seq['NP_620582.1'][anchor.start-1:anchor.end]
    query=seq[p][h.start-1:h.end]
    al=site_aligner.align(ref,re.sub('[^ARNDCQEGHILKMFPSTWYVBZX]','X',query))
    mapped={}
    if al.score>=55:
        for (i,j),(u,v) in zip(*al[0].aligned):
            mapped.update(zip(range(i,j),range(u,v)))
    def site(i,n):
        if all(mapped.get(i+x,-2)==mapped.get(i,-10)+x for x in range(n)):
            j=mapped[i]
            return query[j:j+n],j+h.start
        return '',0
    k=site(ref.index('VAVK')+3,1)
    hr=site(ref.index('HRD'),3)
    df=site(ref.index('DFG'),3)
    hits=[(kind,a,b) for kind,a,b,s in motifs[p] if h.start<=a<=b<=h.end]
    pairs=[(a,u) for t,a,b in hits for z,u,v in hits if t=='kinase_hrd' and
           z=='kinase_dfg' and 13<=u-a<=40 and 55<=a-h.start+h.left<=195]
    if len(pairs)==1:
        a,u=pairs[0]
        hr,df=('HRD',a),('DFG',u)
        lys=[b for t,_,b in hits if t=='kinase_beta3_lysine' and 55<=a-b<=145 and b-h.start+h.left<=65]
        if len(lys)==1 and k[0]!='K':
            k=('K',lys[0])
    # A strict beta3 motif near the N-lobe can resolve a one-residue register shift.
    near=[b for t,_,b in hits if t=='kinase_beta3_lysine' and
          14<=b-h.start+h.left<=52 and (not k[1] or abs(b-k[1])<=4)]
    if len(near)==1 and k[0]!='K':
        k=('K',near[0])
    complete=h.left<=35 and h.right>=220
    canonical=k[0]=='K' and hr[0]=='HRD' and df[0]=='DFG' and k[1]<hr[1]<df[1]
    sites='/'.join(f'{s}{pos}' if s else '?' for s,pos in (k,hr,df))
    wnk=re.search('GRGSFKTVYK',query[:35])
    if ko.get(p)=='K08867' and wnk:
        alternative=h.start+wnk.start()+5
        verdict=f'WNK-like alternative β2 lysine K{alternative}, compare with human WNK1 K233'
    elif not complete:
        verdict='partial model coverage, activity unresolved'
    elif canonical:
        verdict='canonical sites support catalysis'
    elif any(s and 'X' not in s and s[i]!='D' for (s,_),i in [(hr,2),(df,0)]) or (k[0] and k[0] not in ['K','X'] and 'K' not in seq[p][k[1]-4:k[1]+3]):
        verdict='possible pseudokinase, check alternative catalytic residues by structural alignment'
    else:
        verdict='check the active-site alignment for noncanonical or unresolved residues'
    return canonical and complete,f'Kinase {h.start}–{h.end}, β3/HRD/DFG equivalents {sites} ({verdict}).'

site_aligner=Align.PairwiseAligner(mode='local',substitution_matrix=substitution_matrices.load('BLOSUM62'),
                                  open_gap_score=-11,extend_gap_score=-1)

def membrane(p):
    return [a for t,a,b in tm[p] if t=='membrane']

def strict(p):
    return [(a,s) for t,a,b,s in motifs[p] if t=='traf6_binding_strict' and
            (not tm[p] or any(u<=a and b<=v for z,u,v in tm[p] if z=='inside'))]

def docking(p,ms):
    # Report recurring words separately from alignment-based positional conservation.
    if p in human or p=='XP_032221863.1':
        return ''
    possible=[m for m in ms if m not in human and m not in invalid and strict(m)]
    if not possible:
        return ''
    m=p if p in possible else max(possible,key=lambda m:(spcount([q for q in possible if
        set(s for _,s in strict(q)) & set(s for _,s in strict(m))]),m))
    sites=strict(m)
    a,s=max(sites,key=lambda x:sum(any(v==x[1] for _,v in strict(q)) for q in possible))
    recurrence=spcount([q for q in possible if any(v==s for _,v in strict(q))])
    if recurrence<2 and not (group[p] in links or group[p] in conserved or any(t in layout(m) for t in ('Death','DED','CARD','TNFR','CUE'))):
        return ''
    context='inside by DeepTMHMM' if tm[m] else 'accessibility unresolved'
    return (f'Speculative TRAF6 docking to cluster {group["XP_032221863.1"]} via {m} {s} at {a}–{a+5} '
            f'({context}, exact motif in {recurrence} species). Check aligned flanks and surface exposure.')

def align_info(p):
    return [(t,d,match[d]) for t,d,c in domains[p] if d in match]

def clean(name):
    return re.split(r' isoform | precursor$',name)[0]

def kin_family(p,ms,top):
    # Accept a family only with substantial alignment and independent agreement.
    for t,d,(q,i,c,n) in align_info(p):
        if t!='PK' or c<70 or n<160 or i<40:
            continue
        k=ko.get(q)
        same=k and ko.get(p)==k and top==k
        support=sum(ko.get(m)==k for m in ms) if k else 0
        concordant=k and k==top and support>=2 and ko.get(p) in (None,k)
        if not (same or concordant or q in ms or i>=60):
            continue
        title=clean(names[q])
        for pattern,label in KIN_FAMILIES:
            if re.search(pattern,title,re.I):
                if 'receptor' in label and not re.search('I-set|Ig_|fn3|Ephrin|Recep_L|V-set|Furin|WIF|DDR1',layout(p)):
                    return '',q
                if (same or concordant or q in ms) and i>=45 or (i>=60 and c>=85):
                    return label+'-like',q
        if (i>=60 and (same or concordant) and 'kinase' in title.lower()
                and 'receptor' not in title.lower() and 'isoform' not in title.lower()):
            return title.removesuffix('-like')+'-like',q
    return '',''

KIN_FAMILIES=[
    ('kinase Sgk','SGK kinase'),('kinase Src$|kinase Yes$|kinase Fyn$','Src-family kinase'),
    ('aurora kinase','Aurora kinase'),('SRSF protein kinase','SR protein kinase'),
    ('MAP kinase-activated protein kinase','MAPK-activated kinase'),
    ('protein kinase TAO','TAO kinase'),('kinase MRCK','MRCK kinase'),
    ('glycogen synthase kinase','GSK kinase'),('tau-tubulin kinase','Tau-tubulin kinase'),
    ('microtubule-associated serine/threonine-protein kinase','MAST kinase'),
    ('insulin receptor|insulin-like growth factor','Insulin receptor kinase'),
    ('kinase RYK','RYK receptor kinase'),('kinase TTK','TTK/MPS1 kinase'),
    ('kinase CLK','CLK kinase'),('kinase PLK','Polo kinase'),
    ('cdc2-inhibitory','Wee/Myt kinase'),('SCY1-like','SCYL kinase domain'),
    ('nuclear receptor-binding protein','NRBP kinase domain'),('tousled-like','Tousled kinase'),
    ('LIM domain kinase','LIM kinase'),('kinase PIM','Pim kinase'),
    ('serine/threonine-protein kinase PINK1','PINK1 kinase'),
    ('kinase-interacting serine','MNK kinase'),('kinase RIP','RIP kinase'),
    ('mitogen-activated protein kinase kinase kinase kinase ','MAP4K'),
    ('mitogen-activated protein kinase kinase kinase ','MAP3K'),
    ('mitogen-activated protein kinase kinase ','MAP2K'),
    ('mitogen-activated protein kinase ','MAPK'),
    ('cyclin-dependent kinase-like','CDKL kinase'),
    ('cyclin-dependent kinase','cyclin-dependent kinase'),
    ('dual specificity tyrosine-phosphorylation','DYRK kinase'),
    ('calcium/calmodulin-dependent protein kinase type II ','CaMKII'),
    ('calcium/calmodulin-dependent protein kinase','CaM kinase'),
    ('ribosomal protein S6 kinase','ribosomal S6 kinase'),
    ('fibroblast growth factor receptor','FGF receptor kinase'),
    ('ephrin type','Eph receptor kinase'),
    ('receptor tyrosine-protein kinase erbB','ErbB receptor kinase'),
    ('myosin light chain kinase','myosin light-chain kinase'),
    ('kinase Nek','Nek kinase'),('kinase WNK','WNK kinase'),
    ('kinase ULK','ULK kinase'),('protein kinase C ','protein kinase C'),
    ('protein kinase D[123]$','protein kinase D'),('kinase DCLK','Doublecortin kinase'),
    ('kinase BRSK','BRSK kinase'),('RAC-(alpha|beta|gamma) serine/threonine-protein kinase','Akt kinase'),
    ('polo-like kinase','Polo kinase'),('casein kinase','casein kinase'),
    ('protein kinase PAK','PAK kinase'),('homeodomain-interacting','HIPK kinase'),
    ('G protein-coupled receptor kinase','GRK kinase'),
    ('protein kinase MARK','MARK kinase'),('protein kinase SIK','SIK kinase'),
    ('protein kinase ARAF|B-raf|RAF proto','RAF kinase')]

ROLE='Receptor Signaling Role'
STIM='Immune Pathway to Respond To'
NF='Involved in NFkB signaling'
MAP='Involved in p38/JNK signaling'
AP='Involved in Apoptosis'
NAME='Codex Curated Name'
NOTE='Codex Annotation'
CITE='Codex Citation'
LEGACY='Immune System Role'
MANUAL='Human Curated Name'
AD='Adaptor/Bridge'
VOCAB={ROLE:{AD,'Receptor','Effector','Inhibitor'},
       STIM:{'Pathogen','RNA/DNA','Signaling Molecule','Env Stress','Internal Stress','Chemical','Other'},
       NF:{'Yes','No'},MAP:{'Yes','No'},AP:{'Yes','No'},LEGACY:{'Pro-inflammatory','Apoptotic'}}

def classify(p,ms,sites):
    text=[]
    citations=[]
    fields={}
    def add(title,msg,pmid=None,role='',stim='',paths=()):
        if title:
            fields[NAME]=title
        if msg:
            text.append(msg)
        if pmid:
            citations.append('PMID:'+str(pmid))
        if role:
            fields[ROLE]=role
        if stim:
            fields[STIM]=stim
        for path in paths:
            fields[path]='Yes'
    a=ordered(p)
    types=set(a)
    s=layout(p)
    k,n=leading(ms)
    ok=ko.get(p)==k and n>=2
    count=len(sites)
    if p in human:
        title=names[p]
        status='Predicted human isoform' if p.startswith('XP_') else 'Human reference'
        add(title,status+' '+p+'. '+title.rstrip('.')+'.')
        if 'FAS-associated death domain protein' in title:
            add('','FADD couples Fas to DED-mediated caspase recruitment.',40465623,AD,'Signaling Molecule',[AP])
        elif 'superfamily member 6 ' in title:
            add('','Fas family receptor. Verify the transmembrane segment and death domain before transferring the full signaling mechanism to this isoform.',40465623,'Receptor','Signaling Molecule',[AP])
        elif 'caspase-8 ' in title and 'Peptidase_C14' in a and 'DED' in a:
            add('','Initiator caspase family recruited through tandem DEDs. Processing and catalytic competence are isoform dependent.',40465623,'Effector','',[AP])
        elif 'apoptotic protease-activating factor' in title and 'NB-ARC' in a:
            add('','Nucleotide-dependent scaffold for caspase recruitment in the apoptosome.',9651578,AD,'Internal Stress',[AP])
        elif 'mitochondrial antiviral' in title:
            add('','MAVS links antiviral RNA sensing to transcriptional responses.',16125763,AD,'RNA/DNA',[NF])
        elif 'interleukin-1 receptor-associated kinase 4' in title or p=='NP_001561.3':
            add('','IRAK family member in the MyD88 pathway. Isoform-specific recruitment depends on death-domain retention.',9734363,AD,'',[NF])
        elif 'MyD88' in title and 'Death' in a and 'TIR' in s:
            add('','The TIR domain recruits the adaptor and the death domain organizes IRAK assembly.',19592493,AD,'',[NF])
        elif 'receptor-interacting serine/threonine-protein kinase 2 ' in title and 'CARD' in s:
            add('','RIPK2 connects NOD signaling to NF-κB via CARD-dependent assembly.',30279485,AD,'Pathogen',[NF])
        elif 'caspase recruitment domain-containing protein 9 ' in title:
            add('','CARD9 can recruit BCL10 in NF-κB signaling.',11053425,AD,'',[NF])
        elif 'type 1-associated DEATH domain' in title:
            add('','TRADD mediates TNFR1-dependent recruitment in cell death and NF-κB responses.',7758105,AD,'Signaling Molecule',[NF,AP])
        elif 'superfamily member 1A ' in title and 'Death' in a:
            add('','TNFR1 can recruit TRADD through its death domain.',7758105,'Receptor','Signaling Molecule',[NF,AP])
        elif re.search(r'mitogen-activated protein kinase (10|14) ',title):
            add('','Stress-responsive MAP kinase. Check isoform-specific substrate docking residues.',7535770,'Effector','Signaling Molecule,Env Stress',[MAP])
        elif 'mitogen-activated protein kinase kinase kinase 7 ' in title:
            add('','TAK1 regulates stress kinase and NF-κB responses in a cell-context-dependent manner.',22226633,'Effector','',[NF,MAP])
        elif 'receptor' in title.lower() and ('receptor tyrosine' in title.lower() or 'growth factor receptor' in title.lower()) and count and len(a)>1:
            add('','Receptor kinase family. Verify membrane topology for this isoform.',12368087,'Receptor','Signaling Molecule')
    elif p=='XP_032221863.1':
        add('TRAF6-like RING ubiquitin ligase and adaptor','The RING and TRAF zinc fingers accompany a C-terminal MATH docking domain. K03175 predominates, but this cluster includes other architectures. Check the individual MATH surface before transferring partners.',9734363,AD,'',[NF])
    elif p=='XP_048581338.1':
        add('CARD-containing ZO-1-like junctional scaffold','Three PDZ domains, SH3 and a guanylate kinase region support a junctional MAGUK scaffold. The CARD adds a possible recruitment site. Compare CARD interfaces before assigning immune signaling.',22030391)
    elif p=='KAK2553203.1':
        add('Death-domain-flanked OTU-like protease','The flanking death domains could recruit a ubiquitin-editing enzyme. Compare the OTU active site and ubiquitin-binding surfaces before inferring chain preference or inhibition.',23827681)
    elif p=='XP_067047121.1':
        add('','Speculative nucleotide-dependent scaffold. AAA and TPR regions could regulate assembly through the ZU5 and death domains. Compare the ATPase fold with NACHT and other AAA proteins before assigning sensor function.',21183612)
    elif p=='CAH3132287.1':
        add('KH–Roc–COR death-domain protein','The KH repeats could couple nucleic-acid binding to a Roc GTPase switch and death-domain assembly. Compare KH binding loops and nucleotide-contacting residues.',14654223)
    elif p=='XP_022786301.1':
        add('Ankyrin-like cytoskeletal scaffold','Ankyrin repeats followed by ZU5, UPA and death domains favor a structural scaffold. Compare the ZU5 region with human ankyrins before assigning partners.')
    elif 'Peptidase_C14' in a and 'Death' in a and ok and k=='K07369':
        add('MALT1-like paracaspase','The N-terminal death domain and C14 region support a paracaspase scaffold. Speculative partners include BCL10-like clusters XP_031561870.1 and XP_046859254.1. Compare the binding surfaces and substrate pocket before assigning downstream activity.',29881386,AD)
    elif ok and k=='K07368' and a==['CARD'] and any('CARD_BCL10' in max(prof[d],default=(0,''))[1] for t,d,dc in domains[p]):
        add('BCL10-like CARD adaptor','CARD profile and recurrent BCL10 assignment support a recruitment scaffold. Compare the MALT1-binding region with the candidate paracaspase cluster XP_058970169.1.',29881386,AD)
    elif a[:2]==['DED','Death'] and count:
        add('FADD-like DED–death domain fusion with a STE-like kinase' if ok and k=='K02373' and 'STE' in str([prof[d] for t,d,c in domains[p] if t=='PK']) else '',
            'A FADD-like recruitment module could assemble DED partners next to a kinase. K02373 covers the adaptor hypothesis only. Check conservation of DED contacts with tandem-DED caspases.',40465623,AD if ok and k=='K02373' else '')
    elif 'DED' in a and 'Death' in a and k=='K02373' and ok:
        add('FADD-like adaptor' if len(a)==2 else 'FADD-like adaptor with '+s,
            'The DED and death domain could connect receptor-associated complexes to tandem-DED proteins. Compare the interfaces with caspase cluster NP_001193471.1.',40465623,AD)
    elif 'Peptidase_C14' in a:
        if count:
            add('','Speculative recruitment of a kinase and a C14 protease through a DED. Check both catalytic centers and splice junctions before inferring a signaling switch.',32788218)
        elif a==['DED','DED','Peptidase_C14'] and k=='K04398' and n>=2:
            add('Caspase-8-like tandem-DED protease','The DED pair supports recruitment to an adaptor complex. Compare processing sites with characterized caspases before assigning an apoptotic outcome.',40465623)
        elif a==['CARD','Peptidase_C14'] and any(t=='caspase_catalytic_cysteine' for t,*_ in motifs[p]):
            add('CARD-containing caspase-like protease','CARD recruitment could control protease assembly. Substrate preference requires comparison with characterized coral enzyme pockets.',32788218)
        else:
            add('','C14 fold with a recruitment region. Resolve caspase versus paracaspase ancestry by aligning the catalytic dyad, substrate pocket and processing sites.',32788218)
    elif 'Death' in a and 'TIR' in s and k=='K04729' and n>=2 and a[0]=='Death':
        add('MyD88-like adaptor' if len(a)==2 else 'MyD88-like adaptor with '+s,
            'TIR-mediated recruitment could nucleate a death-domain assembly. Compare the IRAK-contacting surface against the Myddosome structure.',19592493,AD)
    elif 'LRR_' in s and 'TIR' in s:
        confident=ok and k in ['K18809','K10170'] and s.startswith('LRR') and s.count('TIR')==1
        add('Toll-like receptor' if confident else '','Leucine-rich repeats and a TIR region suggest ligand recognition coupled to adaptor recruitment. Check membrane topology and TIR compatibility with MyD88-like cluster XP_073236312.1.',29109290,'Receptor' if confident else '')
    elif 'RIG-I_C-RD' in a and 'Helicase_C' in a and 'CARD' in s:
        add('RIG-I-like RNA helicase receptor' if k in ("K12646","K12647") and n>=2 and len(a)==5 else '',
            'A helicase and C-terminal RNA recognition region could couple RNA binding to CARD recruitment. Compare RNA contacts before assigning a specific ligand.',22000019,'Receptor' if n>=2 else '','RNA/DNA' if n>=2 else '')
    elif 'NB-ARC' in a and 'APAF1_C' in a:
        add('APAF1-like '+a[0]+' assembly scaffold' if ok and k=='K02084' else '',
            'A nucleotide-dependent assembly could recruit partners via the N-terminal region. Compare with APAF1 CARD interfaces and verify repeat completeness before inferring caspase recruitment.',9651578)
    elif 'NACHT' in a or 'NB-ARC' in a:
        add('','Candidate nucleotide-dependent oligomerization module. Compare the nucleotide pocket and recruitment domains with cnidarian NLRs to distinguish an immune sensor from another assembly factor.',21183612)
    elif 'ZU5' in a and 'Death' in a and 'UPA' in s:
        named=ok and k=='K07521' and 'TSP_1' in a
        add('UNC5-like receptor' if named else '','ZU5, UPA and death domains may form a regulated recruitment unit. Compare the N-terminal region and membrane topology with UNC5 before assigning ligand specificity.',19328064,'Receptor' if named else '')
    elif 'TNFR_c6' in a:
        outside=any(t=='outside' and u<=h.start and h.end<=v for t,u,v in tm[p] for h in arch[p] if short(h)=='TNFR_c6')
        receptor=outside and len(membrane(p))==1 and types<={'TNFR_c6','Death'}
        if receptor:
            add('Death-domain TNFR-like receptor' if 'Death' in a else 'TNFR-like membrane receptor',
                'A cysteine-rich extracellular region precedes a membrane span. '+('The death domain could recruit an intracellular complex. ' if 'Death' in a else '')+'Compare ligand-contact residues to resolve specificity.',1313418,'Receptor','Signaling Molecule')
        else:
            add('','TNFR-type repeat suggests extracellular recognition. Check signal sequence, membrane orientation and additional domains to distinguish receptor, soluble binding protein and incomplete model.',1313418)
    elif 'RHD_DNA_bind' in a and 'RHD_dimer' in a and labels[p]:
        add('NF-κB-like precursor' if 'Ank' in s else 'NF-κB-like Rel transcription factor',
            'Rel DNA-binding and dimerization regions support transcriptional regulation. '+('Ankyrin repeats suggest processing-dependent regulation.' if 'Ank' in s else 'Check the locus for a longer precursor isoform.'),29167511,'Effector','',[NF])
    elif 'IKBKB_SDD' in a and count and ('IKK-like' in labels[p] or p=='XP_032238098.2'):
        add('IκB kinase-like protein','A scaffold/dimerization region accompanies the kinase. Compare substrate-recognition sites with cnidarian IKK.',29080785,'Effector','',[NF])
    elif 'UCH' in a and 'CAP_GLY' in a and 'Death' in a and k=='K08601' and ok:
        add('Death-domain CYLD-like deubiquitinase','CAP-Gly and UCH regions suggest ubiquitin editing with an additional recruitment domain. Verify catalytic residues and linker continuity before inferring NF-κB inhibition.',12917690)
    elif 'TBK1_ULD' in a and 'TBK1_CCD1' in a and count:
        add('TBK1-like kinase','Ubiquitin-like and coiled-coil regions support a regulated kinase assembly. Check adaptor-binding residues for partner specificity.')
    elif 'BIR' in a and 'zf-C3HC4' in s and labels[p]:
        add('BIR–RING IAP-like protein','BIR recruitment and a RING region suggest ubiquitin-dependent regulation. Compare BIR pockets before assigning direct caspase inhibition.',11032169)
    elif 'PB1' in a and 'ZZ' in a and 'K14381_p62' in labels[p]:
        add('p62-like cargo scaffold' if 'UBA_5' in a else '','PB1 and ZZ support a p62-like scaffold. Check the UBA and LC3-interacting regions for selective autophagy.',22017874)
    elif 'Sod_Fe_N' in a and 'Sod_Fe_C' in a:
        add('Fe/Mn superoxide dismutase','Both halves of the dismutase fold support superoxide detoxification. Check targeting peptides before transferring subcellular localization between members.')
    elif 'BTRC' in labels[p]:
        add('β-TrCP-like F-box substrate receptor' if 'F-box' in s else '','WD40 repeats may recognize substrates of an SCF complex. Verify F-box integrity and degron-binding residues.',10075690)
    elif any(t.startswith('IkB') for t in labels[p]):
        add('IκB-family ankyrin regulator' if ok and k=='K09258' else '','Candidate IκB-family regulator. Ankyrin repeats alone cannot distinguish inhibition from other Rel-binding functions. Compare the Rel-contact surface and terminal regulatory regions.',1501714)
    elif 'TAB2_3-like' in labels[p] and 'CUE' in a:
        add('TAB2/3-like adaptor','The CUE region supports ubiquitin recognition. Check NZF and TAK1-binding segments before assigning a specific TAB paralog.')
    elif 'TAB1' in labels[p]:
        add('TAB1-like TAK1-associated protein' if 'TAB1' in labels[p] and k=='K04403' else '',
            'Candidate TAK1 cofactor. Compare the TAK1-binding region with the kinase partners in clusters NP_003179.1 and XP_020912174.1.')
    elif count:
        kinase_class(p,ms,k,ok,sites,add,citations)
    elif 'MATH' in s:
        ring='zf-C3HC4' in s
        traf='zf-TRAF' in a
        title=''
        if ring and traf and a[0].startswith('zf-C3HC4') and a.count('TRAF-mep_MATH')==1:
            title='RING-containing TRAF-like protein'
        elif (ring or traf) and a[-1]=='TRAF-mep_MATH' and any(m in human and 'TNF receptor-associated factor' in names[m] for m in ms):
            title='TRAF-like protein'
        add(title,
            ('TRAF zinc fingers accompany the MATH interaction domain. ' if traf else 'A MATH fold suggests protein docking in several possible families. ')+'Compare the binding groove and N-terminal architecture before assigning a TRAF paralog.',17633013)
    elif 'TIR' in s:
        add('','Possible TIR-mediated complex assembly. Compare the interaction loops and upstream domains to distinguish a receptor from a soluble adaptor or another TIR protein.',12773173)
    elif 'Roc' in a:
        add('','A Roc GTPase region could control recruitment through the adjacent domains. Check nucleotide-binding motifs and the Roc–COR interface.',14654223)
    elif 'Helicase_C' in a:
        add('Death-domain DDX60-like helicase' if 'WHD_DDX60' in a and k=='K20103' else '','A helicase core could couple nucleic-acid processing to protein recruitment. Check the conserved ATPase motifs and the fusion junctions.',21791617)
    elif 'Death' in a or 'DED' in a or 'CARD' in s:
        folds=[x for x in a if x in ('Death','DED','CARD','CARD_2')]
        other=[x for x in a if x not in folds]
        msg='Potential '+{'Death':'death-domain','CARD':'CARD','CARD_2':'CARD','DED':'DED'}[folds[0]]+' recruitment'
        if other:
            msg+=' coupled to '+', '.join(dict.fromkeys(other))
        elif len(folds)>1:
            msg+=' through multiple interaction surfaces'
        add('',msg+'. Compare conserved interface residues and the full gene model before assigning a partner or pathway.',11504623)
    else:
        add('','The detected region does not establish a pathway. Compare full-length orthologs and flanking exons to resolve the domain context.')
    if p=='XP_016873884.2':
        add('','Caspase-1 family inflammatory effector. Check processing sites in this predicted isoform.',15163405,'Effector')
    if p=='NP_001166037.2':
        add('','Only the death domain was detected. Check for an alternative transcript retaining the TIR region before assigning receptor coupling.',19592493)
    if p in ('XP_031553120.1','KAJ7340171.1'):
        citations.append('PMID:15327770')
    if p=='XP_032221863.1':
        citations.extend(['PMID:12140561','PMID:11598011'])
    if p=='XP_044174410.1':
        text.append('Two CAMK-group matches flank an I-set domain. The current Pfam table supplies no death-domain hit. Check the C-terminal sequence and gene model.')
    if p=='XP_032227307.1':
        text.append('The TPR region could recruit a partner independently of the paired death domains. Check conservation of exposed TPR residues.')
    if 'Peptidase_C14' in a:
        cys=[s+str(u) for t,u,v,s in motifs[p] if t=='caspase_catalytic_cysteine']
        text.append('C14 motif '+', '.join(cys)+'.' if cys else 'No strict QAC[QR]G hit. Catalysis remains unresolved.')
    return fields,text,citations

def kinase_class(p,ms,k,ok,sites,add,citations):
    a=ordered(p)
    s=layout(p)
    family,q=kin_family(p,ms,k)
    if q:
        citations.append('RefSeq:'+q)
    if '7tm_1' in a:
        add('','Rhodopsin-family seven-pass and kinase regions occur together. Check the genomic junction and helix orientation before assigning a fused receptor mechanism.')
    elif 'Ribonuc_2-5A' in a:
        title='IRE-like kinase–RNase' if ok and k=='K08852' and len(a)==2 else ('Kinase–RNase domain protein' if a==['Pkinase','Ribonuc_2-5A'] else '')
        add(title,'A kinase region could regulate the adjacent nuclease. Check the RNase active site and ER sensor topology before assigning an unfolded-protein response.',21444684)
    elif 'Guanylate_cyc' in a:
        add('Receptor guanylyl cyclase-like protein' if 'ANF_receptor' in a else '',
            'The kinase-like region could regulate cyclic nucleotide production. Verify the cyclase active site and membrane orientation.',30420416)
    elif 'Roc' in a and ('COR-A' in a or 'COR-B' in a):
        add('Roc–COR kinase' if len(sites)==1 else '','Roc suggests GTP-dependent regulation of kinase signaling. Verify the Roc nucleotide pocket and COR interaction surface.',14654223)
    elif family=='MAPK-like' and ok and k in ('K04440','K04441') and ('TPY' if k=='K04440' else 'TGY') in seq[p]:
        jnk=k=='K04440'
        prefix='JNK-like' if jnk else 'p38-like'
        full=sites[0][0]
        add(prefix+' MAP kinase'+('' if full else ' region'),
            ('TPY' if jnk else 'TGY')+' and the human domain comparison support a stress MAPK family. '+('Check docking specificity.' if full else 'Resolve the incomplete kinase region before inferring activity.'),7535770,'Effector' if full else '','',[MAP] if full else [])
    elif family=='MAP2K-like' and k=='K04431' and ok and sites[0][0]:
        add('MKK7-like MAP2K','Candidate upstream kinase for JNK-like cluster NP_001304998.1. Check substrate docking before assigning direct interaction.',9207092,'Effector','',[MAP])
    elif k=='K04427' and ok and any(t=='PK' and i>=60 and c>=85 and ko.get(r)==k for t,d,(r,i,c,n) in align_info(p)):
        add('TAK1-like MAP3K','Kinase alignment and K04427 support a TAK1-family assignment. Check the TAB-binding region before transferring regulation by specific adaptors.',22226633,'Effector','',[NF,MAP] if 'TAK1' in labels[p] and sites[0][0] else [])
    elif 'MEKK4_N' in a and k=='K04428' and ok:
        add('MEKK4-like MAP3K','MEKK4 N-terminal regions and the kinase domain support a regulated MAP3K. Verify repeat boundaries and substrate docking.')
    elif len(sites)>1:
        add('','Multiple kinase matches could represent a tandem arrangement or a gene-model fusion. Compare exon boundaries and domain order across orthologs before assigning regulatory coupling.')
    elif 'SH2' in a and 'SH3' in s:
        add(family or ('SH3–SH2-regulated tyrosine kinase-like protein' if sites[0][0] and s.startswith('SH3') else ''),
            'SH3 and SH2 regions suggest proline-rich and phosphotyrosine-dependent recruitment. Check regulatory tail residues before inferring Src-like autoinhibition.',15504335)
    elif 'Helicase_C' in a:
        add('','The helicase region could couple nucleotide processing to phosphorylation. Check the helicase ATPase motifs and continuity of the fusion.')
    elif any(x in s for x in ['I-set','Ig_','fn3','Ephrin_rec','ANF_receptor','Ldl_recept','Lectin_C']):
        likely='Transmembrane' in loc.get(p,['','',''])[2] or bool(membrane(p))
        add(family,'Candidate receptor kinase. Verify an intervening membrane helix and the extracellular orientation of the recognition region before assigning a ligand.',12368087,
            'Receptor' if likely and family and 'receptor' in family else '')
    elif any(x in s for x in ['CARD','Death','TIR','DED','MATH','TNFR']):
        add('','A recruitment domain could localize kinase signaling. Compare the docking surface and continuity of the fusion across species before assigning partners.')
    elif family:
        add(family,'Domain similarity supports the kinase family. Compare regulatory segments and substrate-docking residues to resolve paralog specificity.',12368087)
    elif 'CaMKII_AD' in a:
        add('CaMKII-like kinase' if k=='K04515' and ok else '','The association region suggests multimeric kinase regulation. Check the calmodulin-binding segment.')
    elif 'Pkinase_C' in a:
        add('','The C-terminal kinase extension suggests AGC-like regulation. Compare activation-loop and tail phosphosites with AGC references.')
    elif 'cNMP_binding' in a:
        add('','Cyclic nucleotide binding could control the kinase. Compare the binding pocket to distinguish cAMP and cGMP preference.')
    else:
        h=next(h for h in arch[p] if h.id in PK)
        partial=h.left>35 or h.right<220
        if partial:
            msg=f'Kinase model positions {h.left}–{h.right} are represented. Compare flanking exons and longer orthologs to recover missing regions before inferring function.'
        elif k=='K08852':
            msg='The IRE-like KO lacks corroboration from an adjacent RNase hit. Check downstream coding sequence and kinase phylogeny before inferring RNA cleavage.'
        elif sites[0][0]:
            msg='Predicted protein phosphorylation. Resolve substrate class by kinase-domain phylogeny and comparison of the substrate-binding loop.'
        else:
            msg='A kinase fold could support phosphorylation or a regulatory scaffold. Compare active-site geometry and the substrate-binding loop with close homologs.'
        if len(a)>1:
            msg+=' Check whether '+', '.join(dict.fromkeys(short(x) for x in arch[p] if x.id not in PK))+' recurs in full-length orthologs.'
        add('',msg)

def models():
    links=defaultdict(set)
    root = SEQUENCES.parent / 'af' / 'interactome'
    for kind in ['death','traf_slim','tir','coiled_coil','ring_ubc','tab2_ub']:
        byname={r[0]:alias.get(r[1],r[1]) for r in rows(root/f'sequence_{kind}.tsv')}
        pairs=defaultdict(set)
        with open(root/f'interactome_{kind}.tsv') as f:
            for row in csv.DictReader(f,delimiter='\t'):
                if row['confidence']=='High' and row['chemical feasibility']=='true' and row['interface']=='Canonical':
                    key=(row['fold_id'],row['patch_id'])
                    pairs[key].add(byname.get(row['sequence name']))
        for (model,_),pair in pairs.items():
            if len(pair)==2 and pair<=group.keys():
                for x,y in [sorted(pair),sorted(pair,reverse=True)]:
                    if group[x]!=group[y]:
                        links[group[x]].add((model,x,y,group[y]))
    return dict(links)

def complete_regions(m):
    return [h for h in arch.get(m,[]) if h.id in PK and h.left<=35 and h.right>=220]

def comparison(p,ms):
    """Find a more complete model to inspect. This does not transfer its function."""
    hits=[h for h in arch[p] if h.id in PK]
    if len(hits)!=1 or complete_regions(p):
        return ''
    h=hits[0]
    local=[m for m in ms if m not in human and complete_regions(m)]
    if not local:
        return ''
    def rank(m):
        return (layout(m)==layout(p), species[m]==species[p],
                any(k.id==h.id for k in complete_regions(m)),rna[m]>0,
                max(k.score for k in complete_regions(m)),m)
    m=max(local,key=rank)
    k=max(complete_regions(m),key=lambda item:item.score)
    return (f'Compare with {m} in this sequence cluster '
            f'({k.id} model positions {k.left}–{k.right}) to check for missing coding sequence.')

def evidence(c,p,ms):
    sites=[kinase_sites(p,h) for h in arch[p] if h.id in PK]
    f,msg,refs=classify(p,ms,sites)
    if MANUAL in old[p]:
        f[MANUAL]=old[p][MANUAL]
    previous_role=next((old[m][LEGACY] for m in ms if LEGACY in old[m]),None)
    if previous_role and (p in human or p=='XP_032221863.1') and (previous_role!='Apoptotic' or AP in f):
        f[LEGACY]=previous_role
    if sites:
        refs+=['PMID:28620027','RefSeq:NP_620582.1']
        if any('β2 lysine' in v for _,v in sites):
            refs+=['PMID:15242606','RefSeq:NP_061852.3']
        if 'SCYL' in f.get(NAME,''):
            refs.append('PMID:29437892')
        if 'NRBP' in f.get(NAME,''):
            refs.append('PMID:10843813')
        msg.extend(v for _,v in sites)
        candidate=comparison(p,ms)
        if candidate:
            msg.append(candidate)
    if p in ('XP_027038010.1','XP_068751234.1','XP_073236312.1'):
        refs.append('PMID:29080785')
    if p=='XP_022786301.1':
        refs.append('PMID:22310050')
    if p=='NP_001561.3':
        refs.append('PMID:9374458')

    if p in human:
        refs.append('RefSeq:'+p)
    refs+=['Pfam:'+h.id for h in arch[p]]
    msg.append('Pfam order '+layout(p)+'.')
    if p=='XP_028400162.1':
        msg.append('Mixed MAPK cluster. XP_022783466.1 passes the p38-family model K04441, so a shared p38/JNK assignment is unsafe.')
    if labels[p]:
        msg.append('Local profile membership '+', '.join(labels[p])+'.')
    k,n=leading(ms)
    counts=Counter(ko[m] for m in ms if m in ko)
    if len(counts)>1:
        alternatives=', '.join(f'{other} ({num})' for other,num in counts.most_common(4) if other!=k)
        msg.append('Additional passing KO assignments '+alternatives+'. Other members may have different functions.')
        refs.extend('KEGG:'+other for other,num in counts.most_common(4) if other!=k)
    if k:
        refs.append('KEGG:'+k)
        line=f'Rank-1 {k} meets threshold in {n}/{len(ms)} members'
        if ko.get(p)!=k:
            line+=' (selected member '+(ko.get(p) or 'has no passing assignment')+')'
        msg.append(line+'.')
    elif counts:
        msg.append('No majority among assigned members.')
    if ko.get(p) and ko[p]!=k and not k:
        msg.append('Selected member passes '+ko[p]+'.')
    if ko.get(p):
        refs.append('KEGG:'+ko[p])
    humans=[m for m in ms if m in human]
    if humans and p not in human:
        q=max(humans,key=lambda m:(layout(m)==layout(p),ko.get(m)==ko.get(p),m.startswith('NP_'),-abs(len(seq[m])-len(seq[p]))))
        msg.append(f'Human cluster member {q} ({clean(names[q])}) provides a comparator.')
        refs.append('RefSeq:'+q)
    for t,d,(q,i,cov,paired) in align_info(p):
        if i>=30 and cov>=65 and paired>=45:
            if t=='PK' and ko.get(p) and ko.get(q) and ko[p]!=ko[q] and i>=45:
                msg.append(f'Human kinase comparator passes {ko[q]}, different from {ko[p]}. Resolve paralogy before transferring its specific function.')
                refs.append('KEGG:'+ko[q])
            msg.append(f'{t} domain shares {i}% identity with human {q} ({clean(names[q])}, {paired} aligned pairs, {cov}% coverage of longer domain).')
            refs.append('RefSeq:'+q)
    for t,d,dc in domains[p]:
        desc=profile(t,d)
        if desc:
            msg.append(desc+'.')
        if NAME not in f and len(domains[p])==1:
            dc_members=set(dmembers[dc])
            msg.append(f'{t} domain cluster {dc} spans {spcount(dc_members)} species ({len(dc_members & human)} human proteins).')
            if prof[d]:
                best,key=max(prof[d])
                if human_scores[key] and best<min(human_scores[key]):
                    msg.append('Below all retained human scores for this model. Check competing families before transferring function.')
                elif len(prof[d])>1 and best-sorted(prof[d])[-2][0]<5:
                    msg.append('The leading profiles are within 5 bits. Resolve placement with a family alignment.')
    if tm[p]:
        msg.append('DeepTMHMM '+', '.join(f'{t} {u}–{v}' for t,u,v in sorted(tm[p],key=lambda x:x[1]))+'.')
    elif loc.get(p) and loc[p][0]:
        msg.append('DeepLoc predicts '+loc[p][0].replace('|',' or ')+'.')
    if len(ms)>1:
        valid=[m for m in ms if m not in invalid and db[m]]
        different=[m for m in valid if layout(m)!=layout(p)]
        if different:
            q=Counter(layout(m) for m in different).most_common(1)[0][0]
            example=next(m for m in different if layout(m)==q)
            msg.append(f'{len(different)}/{len(valid)} comparable members differ in Pfam order or copy number (e.g. {example}, {q}). Check for incomplete models or divergent functions.')
        else:
            msg.append(f'Pfam order agrees across {len(valid)} comparable members ({spcount(valid)} species).')
        if len(valid)<len(ms):
            msg.append(f'{len(ms)-len(valid)} members excluded from architecture comparison due to incomplete or inconsistent metadata.')
    else:
        msg.append('Singleton. Within-cluster replication unavailable.')
    if any(z in layout(p) for z in ('Death','CARD','DED','TIR','OTU','TNFR','TRADD','IKBKB','CUE','BIR','RHD')) or labels[p] or c in links:
        dock=docking(p,ms)
        if dock:
            msg.append(dock)
            refs.append('PMID:12140561')
            if c in conserved:
                r=conserved[c]
                msg.append(f'Local motif pattern {r[3]} occurs in {r[7]}/{r[6]} sampled genomes.')
                refs.append('traf6_conserved_death_60.tsv:'+c)
    predictions=defaultdict(list)
    for model,x,y,target in sorted(links.get(c,())):
        predictions[x,y,target].append(model)
        refs.append('Local fold:'+model)
    if predictions:
        msg.append('Speculative interactions from local interface models. '+'. '.join(
            f'{x} with {y} (cluster {target}, models {", ".join(ids)})'
            for (x,y,target),ids in predictions.items())+'. Check full-length interface accessibility.')
    if NAME not in f and 'Speculative' not in msg[0]:
        msg[0]='Unverified function (<80% confidence). '+msg[0]
    f[NOTE]=' '.join(msg).replace('Speculative ','Speculative (<80% confidence) ')
    f[CITE]=', '.join(dict.fromkeys(refs))
    return f

def validate(data):
    covered={}
    for p,f in data.items():
        c=group[p]
        if c in covered or (p in human and any(q not in human for q in clusters[c])):
            raise ValueError(('representative',p))
        covered[c]=p
        if not f.get(NOTE) or not f.get(CITE):
            raise ValueError(('missing annotation',p))
        for t,v in f.items():
            if not v.strip() or any(x in v for x in '\t\n\r') or t not in {*VOCAB,MANUAL,NAME,NOTE,CITE}:
                raise ValueError((p,t,v))
            if t in VOCAB and (not set(v.split(','))<=VOCAB[t] or (',' in v and t not in (STIM,ROLE))):
                raise ValueError((p,t,v))
    if covered.keys()!=clusters.keys():
        raise ValueError('Missing clusters')
    for p,f in old.items():
        if MANUAL in f and data.get(p,{}).get(MANUAL)!=f[MANUAL]:
            raise ValueError('Lost manual annotation')

def main():
    global links,match,conserved
    load()
    links=models()
    match=reference_matches()
    conserved={r[0]:r for r in rows('traf6_conserved_death_60.tsv')}
    data={p:evidence(c,p,clusters[c]) for c,p in rep.items()}
    validate(data)
    with open(OUT,'w') as f,open(AUDIT,'w') as g:
        print(*HEADER,sep='\t',file=f)
        print('Cluster','Selected','Members','Species','Human members','Previous accession','Previous name','Current name','Pfam order','Top KO counts','Domain clusters and species counts','Human domain matches','TRAF6 strict sites in selected','RNA counts','Previous fields','Current fields',sep='\t',file=g)
        for c,p in rep.items():
            ms=clusters[c]
            fields=data[p]
            previous=next(m for m in ms if old[m])
            def summary(values):
                return ' | '.join(t+'='+v for t,v in values.items() if t in VOCAB)
            print(c,p,len(ms),spcount(ms),len(human.intersection(ms)),previous,old[previous].get(NAME,''),fields.get(NAME,''),layout(p),
                  dict(Counter(ko.get(m,'unassigned') for m in ms)),
                  [(dc,spcount(dmembers[dc])) for _,d,dc in domains[p]],align_info(p),strict(p),rna.get(p,''),summary(old[previous]),summary(fields),sep='\t',file=g)
            for t in [NAME,NOTE,ROLE,STIM,NF,MAP,AP,CITE,MANUAL,LEGACY]:
                if t in fields:
                    print(p,t,fields[t],sep='\t',file=f)
    print(Counter(t for f in data.values() for t in f),len(links),sum(map(len,links.values())))
if __name__=='__main__':
    main()
