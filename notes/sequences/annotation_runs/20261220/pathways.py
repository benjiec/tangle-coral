"""Candidate placement is independent of the controlled outcome fields."""
import re
import reannotate as a
from trees import write

# Percentages express review judgment, not binding probabilities.
def step(p,f):
    s=a.layout(p); name=f.get(a.NAME,''); d=set(a.ordered(p))
    death='Death' in d
    pk=bool(d & {'Pkinase','PK_Tyr_Ser-Thr'})
    if p in a.human:
        return ('Human reference','Comparator','Human sequence only. Coral pathway membership remains unassessed.',None)
    if p=='KAJ7371306.1':
        return ('TLR–MyD88','Possible fused adaptor','The DD–TIR segment fits MyD88-like recruitment. The ECH region and predicted mitochondrial localization challenge a conventional receptor link. Check transcript continuity across the TIR–ECH boundary and separate the two KO signals.',55)
    if p=='CAB4036736.1':
        f[a.ROLE]=a.AD
        return ('TLR–MyD88','Candidate MyD88 family','DD–TIR order, K04729 and a MyD88-leading DD profile support an adaptor role. The singleton and divergent TIR comparator limit the specific MyD88 assignment. Check the TIR alignment before transferring receptor specificity.',70)
    if p=='CAH3154862.1':
        return ('TLR–MyD88','Possible repeated adaptor','Three DD–TIR units and a K04729 call warrant inspection of transcript boundaries. A fused model could explain the repeats. Leave both partners open.',55)
    if 'MyD88-like' in name:
        return ('TLR–MyD88','Adaptor','Compare the TIR region with TLR candidate XP_068751234.1 in shared species. The downstream DD partner and any route to TRAF6 remain unresolved. Human IRAK recruitment is a comparator only.',None)
    if 'Toll-like receptor' in name:
        return ('TLR–MyD88','Receptor','Ligand specificity remains open. Compare the cytosolic TIR with MyD88-like candidates including XP_073236312.1. The Orbicella study used human MyD88 for the binding comparison.',None)
    if 'TNFR_c6' in d:
        return ('TNFR','Receptor review','Assess ligand input separately from recruitment. '+('Check whether the DD is cytosolic before comparing TRADD-like adaptors. No RIPK platform or TRAF6 connection follows from this architecture.' if death else 'Without a detected intracellular DD, check tail motifs, topology and soluble isoforms before proposing a bridge.'),None if a.ROLE in f else 45)
    if 'TRADD-like_N' in d:
        if death:
            return ('TNFR','Candidate receptor-proximal adaptor','Review a TNFR recruitment role separately from TRAF6 docking. Compare DD position and intervening domains with XP_073254454.1. Alternative scaffolds with the same TRADD-like region remain plausible.',60 if s=='TRADD-like_N–Death' else 40)
        return ('Recruitment alternatives','TRADD-like region','A TRADD-like N-terminal region without a detected DD leaves TNFR coupling unresolved. Compare the flanking domains and full-length models before assigning an adaptor.',40)
    if 'OTU' in d and death or 'CYLD-like' in name:
        return ('Ubiquitin regulation','Candidate ubiquitin editor','DD recruitment could localize ubiquitin editing to a complex. Compare catalytic residues and domain order across orthologs. Target, linkage preference and positive versus negative regulation are open.',60)
    if p=='XP_032221863.1':
        return ('TRAF6','Ubiquitin ligase and adaptor','Review receptor-proximal recruitment separately for MyD88 and TNFR. Compare TAB-associated downstream signaling with alternative ubiquitin-dependent routes. The specific incoming and outgoing partners are unresolved.',None)
    if 'DED' in d and pk and 'Peptidase_C14' in d:
        return ('Inflammation and death','Candidate kinase–protease coupling','The DED supports a recruitment hypothesis distinct from DD recruitment. Check active-site alignments and transcript junctions. Neither a time-dependent switch nor activation of NF-κB or apoptosis is resolved.',45)
    if p=='XP_028405064.1':
        return ('Inflammation and death','Kinase–DD comparison','The DD favors the RIP1 profile, but the kinase favors STE and neither protein passes a KO model. CAB4006900.1 adds ZU5 and has incomplete kinase coverage. Check whether the TRAF6 patterns align relative to the kinase. Leave RIPK and MAP3K assignments open.',45)
    if p=='XP_044174410.1':
        return ('Inflammation and death','Member-specific DD fusion','Compare the C termini of the DD-bearing members with the representative before assigning shared DD recruitment. Check whether the fusion is restricted to one lineage or gene model.',40)
    if p=='XP_020613138.1':
        return ('Inflammation and death','Mixed kinase architectures','The selected TIR-bearing model differs from most of the cluster. Review Roc-bearing kinases separately before inferring a common DD recruitment mechanism.',40)
    if p=='XP_022786301.1':
        return ('Alternative scaffold','Ankyrin comparison','Use this structural scaffold as a specificity check on the DD plus motif screen. Neither the repeat architecture nor the motif establishes inflammatory signaling.',None)
    if p=='XP_067047121.1':
        return ('Intracellular recognition','Assembly review','Examine nucleotide-dependent assembly separately from ubiquitin signaling. Check whether the motif retains the same position relative to ZU5 in different species.',45)
    if death and pk:
        return ('Inflammation and death','Candidate recruitment scaffold','Compare receptor-proximal assembly with a separate kinase output. '+('The DED provides an alternative recruitment route. ' if 'DED' in d else '')+'A RIPK platform or a MAP3K identity requires independent family evidence. A TRAF6 motif would leave signal direction unresolved.',55)
    if 'MALT1-like' in name or 'BCL10-like' in name:
        return ('CARD signaling','Recruitment scaffold','Evaluate a BCL10–MALT1-like assembly as an alternative route to NF-κB. Distinguish the scaffold from any requirement for proteolysis. Direct contact and upstream input are unresolved.',None)
    if 'Caspase-8-like' in name or 'Peptidase_C14' in d:
        return ('Apoptosis','Candidate protease assembly','Compare recruitment context with tandem-DED and CARD families. Resolve the substrate pocket and processing sites before assigning an apoptotic rather than non-apoptotic output.',55)
    if 'BIR' in d or 'FADD-like' in name:
        return ('Apoptosis','Candidate regulation','Evaluate recruitment or regulation of protease assemblies. Check contact regions and domain completeness before inferring caspase activation or inhibition.',55)
    if 'TAK1-like' in name or name.startswith(('TAB1','TAB2')):
        return ('TAK1 complex','Regulatory assembly','Compare TAB and TAK1 regions in shared species. The upstream ubiquitin source and downstream choice between stress MAPKs and IKK remain open.',None)
    if 'IκB' in name or 'NF-κB' in name:
        return ('NF-κB','Processing and transcription','Separate precursor processing from release of a Rel factor by IκB. Compare with the Orbicella IKK and NF-κB study before transferring upstream specificity.',None)
    if name.startswith(('MKK7','JNK-like','p38-like')):
        return ('p38/JNK','Stress kinase cascade','Check activation-loop coverage and compare MAP2K docking regions. The initiating stress and dependence on TAK1 are unresolved.',None)
    if 'SRCR' in d or 'Lectin_C' in d or 'Gal-bind_lectin' in d or 'CD36' in d:
        return ('Recognition and symbiosis','Recognition screen','Inspect extracellular exposure and the orientation of any intracellular region. Adhesion and general recognition remain alternatives. No symbiont specificity, uptake, retention or rejection can be assigned from this domain.',35)
    if 'K14381_p62' in a.labels[p]:
        return ('Ubiquitin regulation','Cargo scaffold review','Distinguish ubiquitin-linked cargo handling from direct TRAF6 signaling. Compare PB1, ZZ and UBA coverage across full-length homologs before assigning a p62-dependent response.',50 if 'PB1' in d else 35)
    if 'BTRC' in a.labels[p]:
        return ('Ubiquitin regulation','Substrate recruitment','Assess degron recognition separately from IκB turnover. No specific substrate follows from an F-box or repeat region.',50)
    if any(x.startswith('IkB') for x in a.labels[p]):
        return ('NF-κB','Regulator review','Check partner-contact and turnover regions against the Rel-containing proteins. A match to the local profile alone leaves inhibition open.',45)
    if 'TBK1-like' in a.labels[p]:
        return ('Intracellular recognition','Kinase review','Check scaffold and adaptor-binding regions before linking this kinase to RNA-responsive CARD assemblies. The upstream adaptor and downstream targets are unknown.',45)
    if 'RIG-I_C-RD' in d and 'RIG-I-like' not in name:
        return ('Intracellular recognition','Repeated RNA recognition regions','Check whether the repeated helicase and CARD architecture survives transcript and gene-model review before inferring multiple recognition units.',50)
    if 'RIG-I-like' in name:
        return ('Intracellular recognition','RNA recognition','Separate RNA recognition from CARD-dependent recruitment. Identify the downstream adaptor independently. Viral specificity is unresolved.',None)
    if 'APAF1-like' in name:
        if 'CARD' in s and a.ko.get(p)=='K02084':
            f[a.ROLE]=a.AD
        return ('Apoptosis','Assembly scaffold','The assembly architecture supports recruitment. Compare the N-terminal module with CARD-bearing homologs before transferring caspase specificity or the initiating stimulus.',None)
    if 'NACHT' in d or 'NB-ARC' in d or 'APAF1_C' in d:
        return ('Intracellular recognition','Assembly review','Compare repeat architecture and nucleotide-binding model overlap. Distinguish apoptotic assembly from sensing before inferring an initiating ligand.',45)
    if 'TIR' in s:
        if p=='CAH3144373.1':
            return ('TIR signaling','Tandem TIR','Evaluate the two copies separately. The tandem architecture leaves receptor identity and soluble adaptor function open.',None)
        return ('TIR signaling','Recruitment review','Check the N-terminal context and intervening membrane spans before assigning receptor versus adaptor function. A connection to MyD88 remains open.',45)
    if 'NHL' in d and 'DED' in d:
        return ('Recruitment alternatives','DED and repeats','Compare NHL repeat boundaries with the DED-only members before proposing a recruitment scaffold. Caspase coupling is unresolved.',55)
    if death and ('TRAF6 docking' in f[a.NOTE] or p in ('XP_027043735.1','XP_058965386.1')):
        if p in ('XP_068760236.1','XP_058960490.1'):
            detail='Speculation flags an atypical model. Check the aligned motif position and domain overlap.'
        elif p=='XP_032227307.1':
            detail='Check whether both DDs and the TPR persist together in motif-bearing members.'
        else:detail='Check motif accessibility and conservation in full-length orthologs.'
        return ('MyD88 or TNFR to TRAF6','Bridge review','DD recruitment and TRAF6 docking are separate questions. The upstream partner cannot be chosen between MyD88, TNFR or another DD complex. '+detail,40)
    if 'CARD' in s or 'DED' in d or death:
        return ('Unplaced','Recruitment domain','Compare repeat position and flanking domains before assigning an immune complex. Both the initiating input and downstream response remain open.',None)
    if 'MATH' in s or 'zf-TRAF' in s:
        return ('Ubiquitin regulation','Docking review','Compare the N-terminal effector regions with TRAF and non-TRAF scaffolds. Receptor recruitment and ubiquitin dependence remain open.',40)
    return ('Unplaced','No specific immune step','',None)

def apply(data):
    records=[]
    for c,p in a.rep.items():
        f=data[p]
        # The first pass records family evidence. Place it independently in a pathway.
        route,role,comment,score=step(p,f)
        if p=='XP_058965386.2':
            comment='Check aligned flanks before inferring positional conservation. Recurrence of PTEDLF alone cannot resolve the weak conservation flagged in Speculation, a DD partner or TRAF6 recruitment.'
        if p=='XP_073254454.1':
            comment='Assess TNFR recruitment separately from TRAF6 docking. Compare this two-domain architecture against the additional HEPN region in XP_073228553.1. Neither upstream receptor nor output is resolved.'
        note=f[a.NOTE]
        # Never equate an isolated sequence word with physical docking.
        def motif(m):
            target,member,word,start,end,context=m.groups()
            assert a.seq[member][int(start)-1:int(end)]==word
            return f'TRAF6 motif screen against cluster {target}. {member} carries {word} at {start}–{end} ({context}). Binding is unresolved.'
        note=re.sub(r'Speculative \(<80% confidence\) TRAF6 docking to cluster (\S+) via (\S+) (\w+) at (\d+)–(\d+) \((.*?)\)\.',motif,note)
        note=note.replace('Unverified function (<80% confidence). ','').replace('Speculative (<80% confidence) ','Possible ')
        if score:
            intro=f'Speculative ({score}% confidence, {role.lower()}). '
        elif not f.get(a.NAME):
            intro='Specific function unresolved. '
        else:intro=''
        if 'Possible partners include' in note:
            note=note.replace('Possible partners include','Speculative partners (45% confidence from comparative architecture) include')
        if 'Candidate upstream kinase for JNK' in note:
            note=note.replace('Candidate upstream kinase for JNK','Speculative upstream kinase (60% confidence from family assignments) for JNK')
        if comment:
            if 'TIR' in a.layout(p) and ('MyD88' in route or p=='CAH3144373.1'):
                note=note.replace('Possible TIR-mediated complex assembly. Compare the interaction loops and upstream domains to distinguish a receptor from a soluble adaptor or another TIR protein. ','')
            note=intro+comment+' '+note
        else:note=intro+note
        f[a.NOTE]=note
        if a.labels[p]:f[a.CITE]+=', profiles.tsv:'+p
        if 'motif screen' in note:
            f[a.CITE]+=', sequence_motifs.tsv'
        if 'Speculation' in note:f[a.CITE]+=', Speculation:'+p.split('.')[0]
        if route in ('TLR–MyD88','NF-κB') and 'PMID:29080785' not in f[a.CITE]:f[a.CITE]+=', PMID:29080785'
        if route=='Recognition and symbiosis' and 'SRCR' in a.layout(p):f[a.CITE]+=', PMID:27896028'
        records.append([c,p,route,role,score,a.layout(p),f.get(a.ROLE,''),f.get(a.STIM,''),comment])
    write('pathway_review.tsv','Cluster|Member|Review topic|Question or role|Hypothesis percent|Architecture|Assigned role|Assigned input|Assessment',records)
