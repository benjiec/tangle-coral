"""Run with venv-coral/bin/python -m unittest test_run from this directory."""
import unittest
from collections import Counter, defaultdict
from pathlib import Path
from unittest.mock import patch

if __package__:
    from . import reannotate as a
else:
    import reannotate as a


class ArchitectureTests(unittest.TestCase):
    def test_alternative_models_do_not_duplicate_one_domain(self):
        primary = a.Hit('PF00069', 1, 269, 1, 261, 221)
        alternate = a.Hit('PF07714', 4, 267, 2, 253, 175)
        self.assertEqual(a.architecture([alternate, primary, primary]), [primary])

    def test_insertion_and_independent_repeat(self):
        first = a.Hit('PF00069', 1, 120, 1, 120, 112)
        nested = a.Hit('PF00531', 135, 205, 2, 75, 80)
        second = a.Hit('PF00069', 235, 375, 121, 261, 134)
        repeat = a.Hit('PF00069', 395, 655, 1, 261, 216)
        result = a.architecture([repeat, second, nested, first])
        self.assertEqual(len(result), 3)
        self.assertEqual(result[0], a.Hit('PF00069', 1, 375, 1, 261, 246))
        self.assertEqual(result[1:], [nested, repeat])

    def test_partial_repeats_restart_hmm(self):
        hits = [a.Hit('PF00069', 10, 145, 1, 132, 120),
                a.Hit('PF00069', 220, 401, 2, 176, 120)]
        self.assertEqual(a.architecture(hits), hits)

    def test_ko_tie_and_unassigned(self):
        with patch.object(a, 'ko', {'a': 'K1', 'b': 'K2', 'c': 'K2'}, create=True):
            self.assertEqual(a.leading('ab'), ('', 0))
            self.assertEqual(a.leading('abcd'), ('K2', 2))
            self.assertEqual(a.leading('d'), ('', 0))

    def test_extracellular_motif_excluded(self):
        with patch.object(a, 'tm', {'p': [('outside', 1, 32), ('inside', 55, 91)]}), \
             patch.object(a, 'motifs', {'p': [('traf6_binding_strict', i, i+5, 'PQEKDE')
                                           for i in (10, 52, 55, 86, 87)]}):
            self.assertEqual(a.strict('p'), [(55, 'PQEKDE'), (86, 'PQEKDE')])


class RunTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        a.load()
        cls.data = defaultdict(dict)
        path = Path(a.OUT)
        if not path.exists():
            path = a.SEQUENCES / 'sequence_cluster_annotation.tsv'
        for p,t,v in a.rows(path):
            if t in cls.data[p]:
                raise ValueError(('Duplicate field', p, t))
            cls.data[p][t] = v

    def test_coverage_and_vocabularies(self):
        a.validate(self.data)
        self.assertEqual(len(a.group), 28021)
        self.assertEqual(len(a.clusters), 4394)
        self.assertEqual(set(self.data), set(a.rep.values()))
        self.assertEqual(sum(p in a.human for p in self.data), 341)
        self.assertTrue(all(p in a.db and p not in a.invalid for p in self.data))
        self.assertFalse(any('Codex Comment' in f for f in self.data.values()))

    def test_provenance(self):
        self.assertEqual(self.data['XP_032221863.1'][a.MANUAL], 'TRAF6')
        self.assertEqual(a.rep['XP_068674252.1'], 'XP_032221863.1')
        self.assertEqual(self.data['NP_690610.1'][a.LEGACY], 'Apoptotic')
        self.assertEqual(self.data['NP_001387599.1'][a.LEGACY], 'Apoptotic')
        self.assertEqual(len(a.invalid), 4)
        self.assertEqual(set(a.group[p] for p in a.invalid), {'XP_020901899.1'})
        self.assertEqual(a.alias['XP_022780172.1'], 'XP_022780171.1')
        self.assertEqual(len(a.domains['XP_022780171.1']), 1)
        self.assertEqual(set(a.seq), set(a.group))
        self.assertEqual(len(set(a.alias.values())), len(a.seq))

    def test_conflicting_kos(self):
        p='XP_028400162.1'
        self.assertEqual(Counter(a.ko.get(m) for m in a.clusters[p])['K04441'], 28)
        self.assertNotIn(a.MAP, self.data[p])
        self.assertIn('K04441', self.data[p][a.NOTE])

    def test_missing_lysine_motif_and_noncanonical_sites(self):
        for p,expected in [('XP_020899322.1','K299/HRD393/DFG414'),
                           ('XP_020609384.1','K471/HKD565/DFG586'),
                           ('XP_032238098.2','K43/HRD141/DLG164')]:
            hit=next(h for h in a.arch[p] if h.id in a.PK)
            self.assertIn(expected, a.kinase_sites(p,hit)[1])
            self.assertIn(expected, self.data[p][a.NOTE])
        self.assertNotIn('pseudokinase',self.data['XP_032238098.2'][a.NOTE])

    def test_wnk_alternative_lysine(self):
        for p,pos in [('XP_015764277.1',85),('XP_022788181.1',91)]:
            self.assertEqual(a.seq[p][pos-1], 'K')
            self.assertIn(f'β2 lysine K{pos}',self.data[p][a.NOTE])
            self.assertNotIn('possible pseudokinase',self.data[p][a.NOTE])
            self.assertIn('PMID:15242606',self.data[p][a.CITE])

    def test_comparison_candidates(self):
        found=0
        for p,fields in self.data.items():
            for m in a.re.findall(r'Compare with (\S+) in this sequence cluster',fields[a.NOTE]):
                found+=1
                self.assertEqual(a.group[m],a.group[p])
                self.assertNotIn(m,a.human)
                self.assertTrue(a.complete_regions(m))
                self.assertFalse(a.complete_regions(p))
        self.assertGreater(found,0)

    def test_family_specificity(self):
        for p,fragment in [('KAK3699918.1','RAF'),('XP_031572509.1','BRSK'),
                           ('XP_031556949.1','Doublecortin'),('XP_058970169.1','MALT1'),
                           ('XP_048581338.1','ZO-1'),('XP_020899322.1','kinase'),
                           ('XP_067047194.1','JNK')]:
            self.assertIn(fragment,self.data[p][a.NAME])
        self.assertEqual(a.leading(a.clusters['XP_058970169.1']), ('K07369',24))
        self.assertNotIn(a.AP,self.data['XP_058970169.1'])
        self.assertNotIn(a.MAP,self.data['XP_028410836.1'])
        self.assertEqual(self.data['XP_067047194.1'][a.MAP], 'Yes')

    def test_each_architecture_reported(self):
        for p,fields in self.data.items():
            self.assertIn('Pfam order '+a.layout(p)+'.',fields[a.NOTE])
            for h in a.arch[p]:
                self.assertIn('Pfam:'+h.id,fields[a.CITE])
                if h.id in a.PK:
                    self.assertIn(f'Kinase {h.start}–{h.end}',fields[a.NOTE])

    def test_singletons_and_missing_values(self):
        for c,ms in a.clusters.items():
            fields = self.data[a.rep[c]]
            if len(ms)==1:
                self.assertIn('Singleton.',fields[a.NOTE])
            for t in (a.NF,a.MAP,a.AP):
                self.assertNotEqual(fields.get(t), 'No')

    def test_malformed_values_rejected(self):
        for field,value in [(a.ROLE,'Bridge/Adaptor'),(a.AP,'Yes,No'),(a.NAME,''),
                            (a.CITE,'bad\tvalue'),('Codex Comment','obsolete')]:
            with patch.dict(self.data['XP_032221863.1'],{field:value}):
                with self.assertRaises(ValueError):
                    a.validate(self.data)

    def test_tree_and_holdout(self):
        from trees import vote
        self.assertEqual(vote({'a':'X','b':'Y','c':'X'},'a'),'')
        self.assertEqual(vote({'a':'X','b':'Y','c':'X'},'b'),'X')
        self.assertEqual(vote({'a':'X','b':'X','c':'Y','d':'Y'},'e'),'')
        effects=list(a.rows(a.RUN/'tree_effect.tsv'))
        self.assertEqual({r[0] for r in effects},set(a.clusters))
        for c,p,tag,ids,note in effects:
            if note:self.assertIn(note,self.data[p][a.NOTE])
        for identifier in ('N3feb86','N30dc64'):
            self.assertIn(identifier,self.data['CAH3144373.1'][a.NOTE])
        self.assertNotIn(a.ROLE,self.data['CAH3144373.1'])

    def test_placement(self):
        for p in ['XP_068760236.1','XP_073254454.1','KAK2553203.1','XP_022799607.1']:
            for k in (a.NF,a.MAP,a.AP):
                self.assertNotIn(k,self.data[p])
        self.assertIn('PDEETF at 374–379',self.data['XP_068760236.1'][a.NOTE])
        self.assertEqual(self.data['CAB4036736.1'][a.ROLE],a.AD)
        self.assertNotIn(a.NAME,self.data['CAB4036736.1'])
        self.assertTrue(all('Local fold:' not in f[a.CITE] for f in self.data.values()))

    def test_bridge_screen(self):
        for row in a.rows(a.RUN/'bridge_screen.tsv'):
            n,w,o,b,s,t,m,r=map(int,row[3:11])
            self.assertTrue(n>=w>=b>=s>=t>=max(m,r))
            if row[11]:
                self.assertEqual(a.group[row[11]],row[0])
                self.assertIn('Death',a.ordered(row[11]))
            self.assertEqual(len(set(filter(None,row[12].split(', ')))),m)
            self.assertEqual(len(set(filter(None,row[13].split(', ')))),r)

    def test_input_provenance(self):
        from run import inputs
        self.assertEqual(inputs(),[tuple(r) for r in a.rows(a.RUN/'inputs.tsv')])

    def test_dd_kinase(self):
        observed={r[2] for r in a.rows(a.RUN/'dd_kinase.tsv')}
        expected={m for m in a.group if m not in a.human and 'Death' in a.ordered(m)
                  and any(h.id in a.PK for h in a.arch[m])}
        self.assertEqual(observed,expected)
        self.assertNotIn('XP_044174410.1',observed)
        self.assertEqual(len(observed.intersection(a.clusters['XP_044174410.1'])),4)

    def test_heldout_context(self):
        import trees
        for t,i,d,c,obs,v,w,*rest in a.rows(a.RUN/'tree_holdout.tsv'):
            self.assertIn(c,a.clusters)
            self.assertTrue(any(trees.context(t,p)==obs for p in a.clusters[c] if p not in a.human))
            self.assertEqual(rest[0],str(obs==v) if v else '')
            self.assertEqual(rest[1],str(obs==w) if w else '')

    def test_masked_flanks(self):
        from flanks import compare
        x='A'*12+'PDEETF'+'G'*12
        y='A'*12+'AAAAAA'+'G'*12
        self.assertEqual(compare(x,13,y,13),(12,12))
        self.assertEqual(compare(x,13,'PDEETF',1),(0,0))
        self.assertEqual(compare(x,13,'X'*30,13),(0,0))
        for c,src,w,start,sp,p,j,site,l,r in a.rows(a.RUN/'flanks.tsv'):
            self.assertNotEqual(sp,a.species[src])
            if p:
                self.assertEqual(a.group[p],c)
                self.assertEqual(a.species[p],sp)
                self.assertIn((int(j),site),a.strict(p))
                self.assertEqual(compare(a.seq[src],int(start),a.seq[p],int(j)),(int(l),int(r)))
