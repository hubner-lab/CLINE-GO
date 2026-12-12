"""The rule-graph model matches a target the way Snakemake does (finding 1748eb).

producible_patterns() used to turn every {wildcard} into [^/]+ and ignore every
constraint, so made_by() reported rule overlaps real Snakemake rejects: a
`{map}_q99` suffix twin matched plot_offset_reverse_piemap's
`genetic_offset_reverse_piemap_{view}` although that rule constrains view to
pies|points. Pinned here:
  * precedence: an inline `{name,regex}`, then the rule's wildcard_constraints,
    then the workflow-wide block (maladaptation.smk:11-15, applied by Snakemake to
    every rule wherever it sits), then Snakemake's default `.+`, which crosses '/';
  * a rule constraint the model cannot evaluate falls back to `.+`, never to the
    workflow's (Snakemake would use the rule's own);
  * a wildcard used twice must match the same text; inline braces nest one level;
  * on the real workflow every rule block evaluates, and the finding's case holds.
"""
import unittest

import _smk_harness as H


class TestPathRegex(unittest.TestCase):

    def test_precedence_inline_rule_workflow_default(self):
        rx = H.path_regex("/o/{a,x+}/{b}/{c}/{d}.txt",
                          {"a": "z+", "b": "y+"}, {"b": "q+", "c": "w+"})
        self.assertTrue(rx.match("/o/xx/yy/ww/any/depth.txt"))   # default .+ crosses '/'
        self.assertFalse(rx.match("/o/zz/yy/ww/d.txt"))          # inline beats rule
        self.assertFalse(rx.match("/o/xx/qq/ww/d.txt"))          # rule beats workflow
        self.assertFalse(rx.match("/o/xx/yy/vv/d.txt"))          # workflow applies

    def test_unevaluable_rule_constraint_never_takes_the_workflow_one(self):
        rx = H.path_regex("/o/{method}.tsv", {"method": None}, {"method": "gradient_forest"})
        self.assertTrue(rx.match("/o/EMMAX.tsv"))

    def test_repeated_wildcard_matches_the_same_text(self):
        rx = H.path_regex("/o/{m}/{m}_pvalues.tsv")
        self.assertTrue(rx.match("/o/LFMM/LFMM_pvalues.tsv"))
        self.assertFalse(rx.match("/o/LFMM/RDA_pvalues.tsv"))

    def test_inline_constraint_with_nested_braces(self):
        rx = H.path_regex("/o/{w,a{2,3}}.txt")
        self.assertTrue(rx.match("/o/aaa.txt"))
        self.assertFalse(rx.match("/o/aaaa.txt"))


class TestWorkflowConstraints(unittest.TestCase):

    @classmethod
    def setUpClass(cls):
        cls.ns = H.load(H.make_config())
        cls.per_rule, cls.workflow = H.wildcard_constraints(cls.ns)
        cls.patterns = H.producible_patterns(cls.ns)

    def made_by(self, path):
        return sorted({rule for rx, _smk, rule in self.patterns if rx.match(path)})

    def test_module_level_block_is_workflow_wide(self):
        self.assertEqual(self.workflow.get("spatial_tag"), "spatial|nospatial")

    def test_every_rule_block_evaluates(self):
        unevaluated = {key: [name for name, rx in block.items() if rx is None]
                       for key, block in self.per_rule.items()}
        self.assertEqual({key: names for key, names in unevaluated.items() if names}, {})

    def test_rule_block_beats_workflow_block(self):
        # _assoc_downstream.smk constrains `method` to the association methods;
        # maladaptation.smk's workflow-wide `method` must not reach its rules.
        block = self.per_rule[("_assoc_downstream.smk", "assoc_find_sig_snps")]
        self.assertIn("EMMAX", block["method"].split("|"))
        self.assertNotIn("gradient_forest", block["method"].split("|"))

    def test_view_constraint_rejects_a_suffix_twin(self):
        base = (f"{self.ns['OUTDIR']}Maladaptation/plots/rda_offset/gea.top_nospatial/"
                "year2061-2080_ssp585/genetic_offset_reverse_piemap_")
        self.assertEqual(self.made_by(base + "pies.png"), ["plot_offset_reverse_piemap"])
        self.assertEqual(self.made_by(base + "pies_q99.png"), [])


if __name__ == "__main__":
    unittest.main()
