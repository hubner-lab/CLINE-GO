"""Maladaptation.random_sets: the random-SNP null of every genetic offset.

Pinned:
  * opt-in: unset or `n: 0` asks for no new file, so a finished tree schedules nothing new;
  * n >= 2: one draws table per stored set (rule random_snp_draws) and, per set x method x
    spatial tag x scenario, the three null tables (rule offset_random_null alone), with plots on
    or off (they are tables);
  * the draws live outside the SNP-set store: `snp_sets: all` never takes one for a set;
  * n and seed parse as whole numbers; n = 1 (no leave-one-out), a negative n or seed, a seed
    that overflows R's integers, an unknown key or a non-mapping are refused at parse time;
  * the method-specific inputs (_null_inputs, inside unpack() where the static rule parser cannot
    see them): every method reads the draws, the FILTERED matrix's vcfsnp, the removed list and
    the set; GF its model, the imputed matrix, the all-cell climate tables and, spatial, the dbMEM
    vectors; the geometric offset its LFMM2 effects; the RDA offset the matrix, its diagnostics
    and, only when it conditions on PCs, the PCA files; GO and RDA the future site tables.
"""
import os
import types
import unittest

import _smk_harness as H
from test_emmax_imputed_input import rule_graph

SMK = os.path.join(H.REPO_ROOT, "workflow", "rules", "maladaptation.smk")
TABLES = ("genetic_offset_null_sites.tsv", "genetic_offset_null.tsv",
          "genetic_offset_null_summary.tsv")


def load(rs=None, **extra):
    overrides = dict(extra)
    if rs is not None:
        overrides["Maladaptation__random_sets"] = rs
    ns = H.load(H.make_config(**overrides))
    H.save_snp_set(ns["PROJECT"], "curated")
    return ns


def null_inputs(ns):
    """_null_inputs of maladaptation.smk, defined in the common.smk namespace."""
    with open(SMK) as handle:
        text = handle.read()
    start = text.index("def _null_inputs(wc):")
    end = text.index("\ndef _inputs_joined_or_null", start)
    env = dict(ns)
    exec(compile(text[start:end], SMK, "exec"), env)
    return env["_null_inputs"]


def wc(method, run_label="curated", spatial_tag="nospatial"):
    return types.SimpleNamespace(method=method, run_label=run_label, spatial_tag=spatial_tag)


class TestConfig(unittest.TestCase):

    def test_off_unless_asked(self):
        for rs in (None, {}, {"n": 0}, {"n": 0, "seed": 7}):
            with self.subTest(rs=rs):
                self.assertEqual(load(rs)["RS_N"], 0)

    def test_values(self):
        ns = load({"n": 20})
        self.assertEqual((ns["RS_N"], ns["RS_SEED"]), (20, 1))
        ns = load({"n": 5.0, "seed": 1000})
        self.assertEqual((ns["RS_N"], ns["RS_SEED"]), (5, 1000))

    def test_bad_values_are_refused(self):
        for rs, msg in (({"n": 1}, "at least 2"),
                        ({"n": -3}, "at least 2"),
                        ({"n": "20"}, "whole number"),
                        ({"n": 2.5}, "whole number"),
                        ({"n": True}, "whole number"),
                        ({"n": 5, "seed": -1}, "seed must be"),
                        ({"n": 5, "seed": 2**31 - 2}, "seed must be"),
                        ({"n": 5, "draws": 3}, "unknown key"),
                        ([5, 1], "mapping")):
            with self.subTest(rs=rs):
                with self.assertRaisesRegex(ValueError, msg):
                    H.load(H.make_config(Maladaptation__random_sets=rs))


class TestTargets(unittest.TestCase):

    @staticmethod
    def null_files(targets):
        return [t for t in targets if os.path.basename(t) in TABLES]

    @staticmethod
    def draws_files(targets):
        return [t for t in targets if t.endswith("/draws.tsv")]

    def test_nothing_new_when_off(self):
        targets = H.targets(load(), "maladaptation")
        self.assertEqual(self.null_files(targets) + self.draws_files(targets), [])

    def test_every_run_asks_for_its_null_made_by_one_rule(self):
        ns = load({"n": 5})
        targets = H.targets(ns, "maladaptation")
        null, draws = self.null_files(targets), self.draws_files(targets)
        # the harness config: GF 'both' (2 tags), geometric and RDA (nospatial), one set, one
        # scenario; one draws table for the one set
        self.assertEqual(len(null), 3 * 4)
        self.assertEqual(draws, [ns["random_snp_draws_file"]("curated")])
        # n and seed name the draws: under mtime triggers a changed key must be a missing file
        self.assertTrue(draws[0].endswith("/random_sets/curated/n5_seed1/draws.tsv"), draws[0])
        self.assertTrue(load({"n": 6, "seed": 3})["random_snp_draws_file"]("curated")
                        .endswith("/random_sets/curated/n6_seed3/draws.tsv"))
        patterns = H.producible_patterns(ns)

        def made_by(path):
            return sorted({r for regex, _smk, r in patterns if regex.match(path)})

        for t in null:
            with self.subTest(target=t):
                self.assertEqual(made_by(t), ["offset_random_null"])
        self.assertEqual(made_by(draws[0]), ["random_snp_draws"])
        # the rest of the target list is untouched by the switch
        off = H.targets(load(), "maladaptation")
        self.assertEqual(sorted(set(targets) - set(null) - set(draws)), sorted(off))

    def test_tables_even_without_plots(self):
        ns = load({"n": 5}, Maladaptation__emit_plots=False)
        self.assertEqual(len(self.null_files(H.targets(ns, "maladaptation"))), 3 * 4)

    def test_draws_are_not_sets(self):
        ns = load({"n": 5})
        draws = ns["random_snp_draws_file"]("curated")
        store = ns["snp_set_dir"]("curated").rsplit("/", 2)[0] + "/"
        self.assertFalse(draws.startswith(store))
        # a draws table on disk (in the harness sandbox) leaves the store's set list alone
        directory = os.path.join(H._SANDBOX, f"{ns['PROJECT']}_results", "_intermediate",
                                 "random_sets", "curated", "n5_seed1")
        os.makedirs(directory, exist_ok=True)
        with open(os.path.join(directory, "draws.tsv"), "w") as handle:
            handle.write("draw\tseed\tcolumn\tSNPID\n1\t1\t1\t1:100\n")
        with H.patched():
            self.assertEqual(ns["stored_snp_sets"](), ["curated"])


class TestInputs(unittest.TestCase):

    @classmethod
    def setUpClass(cls):
        cls.ns = load({"n": 5})
        cls.f = staticmethod(null_inputs(cls.ns))
        cls.W, cls.O = cls.ns["W"], cls.ns["O"]

    def common(self, d):
        self.assertEqual(d["draws"], self.ns["random_snp_draws_file"]("curated"))
        self.assertEqual(d["vcfsnp"], self.W["vcfsnp_imp_full"])   # the FILTERED matrix's labels
        self.assertEqual(d["removed"], self.W["removed_full"])
        self.assertEqual(d["sigsnps"], self.ns["snp_set_file"]("curated"))

    def test_gradient_forest(self):
        gf = self.f(wc("gradient_forest"))
        self.common(gf)
        self.assertEqual(gf["model"], self.ns["mala_model"]("gradient_forest", "curated", "nospatial", "adaptive"))
        self.assertEqual(gf["lfmm"], self.W["lfmm_imp_full_climate"])
        self.assertEqual(gf["present_all"], self.O["climate_all"])
        self.assertEqual(gf["present_raster"], self.W["climate_raster"])
        self.assertEqual(len(gf["future_all"]), len(self.ns["SCENARIO_NAMES"]))
        self.assertNotIn("future_site", gf)
        self.assertNotIn("dbmem", gf)
        sp = self.f(wc("gradient_forest", spatial_tag="spatial"))
        self.assertEqual(sp["dbmem"], self.O["climate_dbmem_vectors"])
        self.assertEqual(sp["dbmem_selected"], self.O["climate_vp_selected"])

    def test_geometric_offset(self):
        go = self.f(wc("geometric_offset"))
        self.common(go)
        self.assertEqual(go["model"], self.ns["go_lfmm_effects_file"]())
        self.assertNotIn("lfmm", go)
        self.assertNotIn("present_all", go)
        self.assertEqual(len(go["future_site"]), len(self.ns["SCENARIO_NAMES"]))

    def test_rda_offset(self):
        rda = self.f(wc("rda_offset"))
        self.common(rda)
        self.assertEqual(rda["lfmm"], self.W["lfmm_imp_full_climate"])
        self.assertTrue(rda["rda_diag"].endswith("/rda_offset/curated_nospatial/rda_offset_diagnostics.tsv"))
        self.assertNotIn("model", rda)
        self.assertNotIn("pca", rda)
        ns = load({"n": 5}, Maladaptation__methods__rda_offset__condition_pcs=2)
        rda_pc = null_inputs(ns)(wc("rda_offset"))
        self.assertEqual(rda_pc["pca"], ns["W"]["pca_projections"])
        self.assertEqual(rda_pc["climate_valid"], ns["W"]["climate_valid_samples"])

    def test_the_draws_read_the_filtered_labels(self):
        rule = next(r for r in rule_graph(self.ns) if r["name"] == "random_snp_draws")
        values = set()
        for v in rule["input"].values():
            values.update(v if isinstance(v, (list, tuple)) else [v])
        self.assertIn(self.W["vcfsnp_imp_full"], values)
        self.assertIn(self.W["removed_full"], values)


if __name__ == "__main__":
    unittest.main()
