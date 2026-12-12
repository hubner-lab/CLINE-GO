"""GEA.snp_sets / GWAS.snp_sets — SNP sets declared in config.

A declared set is the config-side twin of the Shiny GEA tab's "Save SNP set for
maladaptation". common.smk resolves each entry at parse time into exactly the
inputs the app's selection takes (trait::method pairs + one rule per cell);
scripts/build_snp_set.R then runs the app's own selection code on them. So the
correctness of a declared set is decided HERE, in the resolution, and pinned by:

  * TestBaseRule / TestOverrides — which rule each cell ends up with: the three
    base-rule cases, the RDA registry pin (only when a threshold is declared),
    and override precedence cell > trait > method;
  * TestPairs — traits x methods vs an explicit pair list, and RDA's single
    climate_multivariate column;
  * TestRejects — every configuration the parser must refuse at parse time,
    rather than let mode=gea burn compute and fail at the set build;
  * TestGwasOnlyIgnoresGeaSets — GEA sets are resolved where GEA runs, so a
    gwas_only config that keeps them parses (e572e4);
  * TestTargets — sets are built by mode=gea / mode=gwas only, by rules that can
    produce them, under a wildcard that can never match a Shiny-saved name;
  * TestMaladaptationResolution — `snp_sets: all` = store contents + declared
    names, an unbuilt declared set is an error, a set under MIN_OFFSET_SNPS (3)
    SNPs is skipped, and refused when named.
"""
import contextlib
import io
import json
import os
import re
import shutil
import subprocess
import unittest

import _smk_harness as H

GEA_PAIRS = ["bio_1::EMMAX", "bio_2::EMMAX", "bio_3::EMMAX",
             "bio_1::LFMM", "bio_2::LFMM", "bio_3::LFMM", "climate_multivariate::RDA"]


def gea_cfg(sets, **overrides):
    """BASE_CONFIG with GEA.snp_sets, and RDA's own rule moved off its registry
    pin (bonf 0.01) so the two are distinguishable."""
    cfg = H.make_config(**overrides)
    for c in cfg["GEA"]["configs"]:
        if c["method"] == "RDA":
            c["threshold"] = "0.05"
    cfg["GEA"]["snp_sets"] = sets
    return cfg


def decl(sets, name, **overrides):
    return H.load(gea_cfg(sets, **overrides))["SNP_SET_DECL"][name]


def rules(d):
    return {k: (v["type"], v["value"]) for k, v in d["cells"].items()}


class TestBaseRule(unittest.TestCase):

    def test_no_threshold_uses_each_methods_own_config_rule_rda_included(self):
        d = decl([{"name": "default"}], "gea.default")
        self.assertEqual(d["pairs"], GEA_PAIRS)
        r = rules(d)
        self.assertEqual(r["bio_1::EMMAX"], ("bonf", 0.05))
        # RDA's own GEA.configs entry (0.05 here), NOT the registry pin (0.01):
        # gea.default must match the static selected_snps.tsv rule set.
        self.assertEqual(r["climate_multivariate::RDA"], ("bonf", 0.05))

    def test_defaults_carry_strategy_regime_and_fixed_clumping(self):
        d = decl([{"name": "default"}], "gea.default")
        self.assertEqual((d["strategy"], d["regime"], d["origin"], d["source_module"]),
                         ("Union", "snp", "config", "GEA"))
        self.assertEqual(d["clumping_distance"], 1000000)   # GEA.snp_clumping_distance

    def test_auto_clumping_is_kept_for_build_snp_set_to_resolve(self):
        # It used to fall back silently to the app's 100 kb.
        d = decl([{"name": "default"}], "gea.default", GEA__snp_clumping_distance="auto_genome_wide",
                 GEA__clumping_ld_rule="half_decay")
        self.assertEqual(d["clumping_distance"], "auto_genome_wide")
        self.assertEqual(d["clumping_ld_rule"], "half_decay")
        self.assertEqual(d["ld_decay_group"], "All")
        self.assertTrue(d["ld_decay_table"].endswith("ld_decay_half_distances.tsv"))

    def test_a_fixed_clumping_carries_no_ld_fields(self):
        d = decl([{"name": "default"}], "gea.default")
        self.assertNotIn("clumping_ld_rule", d)
        self.assertNotIn("ld_decay_table", d)

    def test_a_declaration_may_ask_for_an_auto_gap_itself(self):
        d = decl([{"name": "x", "clumping_distance": "auto_genome_wide"}], "gea.x")
        self.assertEqual(d["clumping_distance"], "auto_genome_wide")
        self.assertEqual(d["clumping_ld_rule"], "critical")

    def test_an_auto_gap_needs_genome_wide_ld_rows(self):
        # it would stop at snp_set_build, after every association job had run
        with self.assertRaisesRegex(ValueError, "SNP sets gea.x"):
            decl([{"name": "x", "clumping_distance": "auto_genome_wide"}], "gea.x",
                 LDdecay__scope="per_chromosome")

    def test_type_only_takes_the_types_default_value(self):
        r = rules(decl([{"name": "s", "threshold_type": "top"}], "gea.s"))
        self.assertEqual(r["bio_1::LFMM"], ("top", 100.0))

    def test_value_only_takes_the_first_configs_type(self):
        cfg_sets = [{"name": "s", "threshold_value": 0.2}]
        r = rules(decl(cfg_sets, "gea.s"))
        self.assertEqual(r["bio_2::EMMAX"], ("bonf", 0.2))
        cfg = gea_cfg(cfg_sets)
        cfg["GEA"]["configs"][0]["adjust"] = "qval"
        cfg["GEA"]["configs"][0]["threshold"] = "0.1"
        r = rules(H.load(cfg)["SNP_SET_DECL"]["gea.s"])
        self.assertEqual(r["bio_2::EMMAX"], ("qval", 0.2))

    def test_a_declared_threshold_pins_rda_to_its_registry_rule(self):
        r = rules(decl([{"name": "s", "threshold_type": "custom",
                         "threshold_value": 1e-6}], "gea.s"))
        self.assertEqual(r["bio_1::EMMAX"], ("custom", 1e-6))
        self.assertEqual(r["climate_multivariate::RDA"], ("bonf", 0.01))

    def test_toppct_with_an_rda_override_is_the_benchmark_rule(self):
        # The MVP benchmark's operating point: 0.25 % per predictor, RDA 0.5 %.
        # Declaring a type pins RDA to its registry rule, so RDA needs the override.
        r = rules(decl([{"name": "s", "threshold_type": "toppct", "threshold_value": 0.25,
                         "overrides": {"RDA": {"type": "toppct", "value": 0.5}}}], "gea.s"))
        self.assertEqual(r["bio_1::LFMM"], ("toppct", 0.25))
        self.assertEqual(r["bio_3::EMMAX"], ("toppct", 0.25))
        self.assertEqual(r["climate_multivariate::RDA"], ("toppct", 0.5))
        r = rules(decl([{"name": "s", "threshold_type": "toppct"}], "gea.s"))
        self.assertEqual(r["bio_2::EMMAX"], ("toppct", 1.0))

    def test_yaml_string_numbers_are_accepted(self):
        # PyYAML reads 1e-05 (no dot) as a STRING; the parse must still take it.
        r = rules(decl([{"name": "s", "threshold_type": "custom",
                         "threshold_value": "1e-05"}], "gea.s"))
        self.assertEqual(r["bio_3::LFMM"], ("custom", 1e-5))


class TestOverrides(unittest.TestCase):

    def test_precedence_is_cell_over_trait_over_method(self):
        d = decl([{"name": "t", "threshold_type": "bonf", "threshold_value": 0.05,
                   "overrides": {"LFMM": {"value": 0.01},
                                 "bio_2": {"type": "custom", "value": 1e-5},
                                 "bio_2::EMMAX": {"type": "qval", "value": 0.1}}}],
                 "gea.t")
        r = rules(d)
        self.assertEqual(r["bio_1::LFMM"], ("bonf", 0.01))      # method
        self.assertEqual(r["bio_2::LFMM"], ("custom", 1e-5))    # trait beats method
        self.assertEqual(r["bio_2::EMMAX"], ("qval", 0.1))      # cell beats trait
        self.assertEqual(r["bio_1::EMMAX"], ("bonf", 0.05))     # master

    def test_value_only_override_keeps_the_type_it_overrides(self):
        r = rules(decl([{"name": "t", "overrides": {"EMMAX": {"value": 0.01}}}], "gea.t"))
        self.assertEqual(r["bio_1::EMMAX"], ("bonf", 0.01))

    def test_type_only_override_takes_the_types_default(self):
        r = rules(decl([{"name": "t", "overrides": {"bio_3": {"type": "qval"}}}], "gea.t"))
        self.assertEqual(r["bio_3::EMMAX"], ("qval", 0.05))

    def test_an_override_beats_the_rda_pin(self):
        r = rules(decl([{"name": "t", "threshold_value": 0.05,
                         "overrides": {"RDA": {"value": 0.001}}}], "gea.t"))
        self.assertEqual(r["climate_multivariate::RDA"], ("bonf", 0.001))


class TestPairs(unittest.TestCase):

    def test_traits_and_methods_select_their_rectangle(self):
        d = decl([{"name": "p", "methods": ["LFMM", "EMMAX"], "traits": ["bio_2"]}], "gea.p")
        self.assertEqual(d["pairs"], ["bio_2::LFMM", "bio_2::EMMAX"])

    def test_rda_is_selected_through_its_pseudo_trait(self):
        d = decl([{"name": "p", "traits": ["bio_1", "climate_multivariate"],
                   "methods": ["EMMAX", "RDA"]}], "gea.p")
        self.assertEqual(d["pairs"], ["bio_1::EMMAX", "climate_multivariate::RDA"])

    def test_explicit_pairs_pass_through_in_order(self):
        d = decl([{"name": "p", "pairs": ["bio_3::LFMM", "bio_1::EMMAX"]}], "gea.p")
        self.assertEqual(d["pairs"], ["bio_3::LFMM", "bio_1::EMMAX"])
        self.assertEqual(set(d["cells"]), {"bio_3::LFMM", "bio_1::EMMAX"})

    def test_gwas_sets_use_the_phenotype_columns(self):
        cfg = H.make_config()
        cfg["GWAS"]["snp_sets"] = [{"name": "all_traits"}]
        ns = H.load(cfg)
        d = ns["SNP_SET_DECL"]["gwas.all_traits"]
        self.assertEqual(d["source_module"], "GWAS")
        expected = [f"{t}::{m}" for m in ns["GWAS_CONFIGS"] for t in ns["PHENO_TRAITS"]]
        self.assertTrue(ns["PHENO_TRAITS"])
        self.assertEqual(d["pairs"], expected)

    def test_single_method_and_per_trait_strategies_are_accepted(self):
        sets = [{"name": "a", "strategy": "LFMM"},
                {"name": "b", "strategy": "Cross-method per-trait"},
                {"name": "c", "strategy": "Overlap"}]
        ns = H.load(gea_cfg(sets))
        self.assertEqual(ns["SNP_SET_DECL"]["gea.b"]["strategy"], "Cross-method per-trait")

    def test_k_of_n_strategies_are_accepted_up_to_the_sets_method_count(self):
        sets = [{"name": "a", "strategy": "Cross-method >=3"},
                {"name": "b", "strategy": "Cross-method >=2", "methods": ["EMMAX", "LFMM"]}]
        ns = H.load(gea_cfg(sets))
        self.assertEqual(ns["SNP_SET_DECL"]["gea.a"]["strategy"], "Cross-method >=3")
        self.assertEqual(ns["SNP_SET_DECL"]["gea.b"]["strategy"], "Cross-method >=2")


class TestRejects(unittest.TestCase):

    def assertRefused(self, sets, fragment, **overrides):
        with self.assertRaises(ValueError) as cm:
            H.load(gea_cfg(sets, **overrides))
        self.assertIn(fragment, str(cm.exception))

    def test_names(self):
        self.assertRefused([{"name": "gea.x"}], "name must match")
        self.assertRefused([{"name": "a b"}], "name must match")
        self.assertRefused([{"name": "x"}, {"name": "x"}], "duplicate set name")
        self.assertRefused([{"threshold_value": 0.1}], "needs a 'name'")

    def test_shape(self):
        self.assertRefused({"name": "x"}, "must be a list")
        self.assertRefused([{"name": "x", "threshold": 0.1}], "unknown key(s) ['threshold']")

    def test_unknown_method_trait_or_override_key(self):
        self.assertRefused([{"name": "x", "methods": ["BLINK"]}], "not in GEA.configs")
        self.assertRefused([{"name": "x", "traits": ["bio_9"]}], "not emitted by")
        self.assertRefused([{"name": "x", "overrides": {"bio_9": {"value": 0.1}}}],
                           "override key 'bio_9'")
        self.assertRefused([{"name": "x", "traits": ["bio_1"], "methods": ["EMMAX"],
                             "overrides": {"bio_2::EMMAX": {"value": 0.1}}}],
                           "override key 'bio_2::EMMAX'")
        self.assertRefused([{"name": "x", "overrides": {"EMMAX": 0.1}}],
                           "an override is a map")
        self.assertRefused([{"name": "x", "overrides": {"EMMAX": {"vale": 0.1}}}],
                           "an override is a map")

    def test_pairs_are_exclusive_with_traits_and_methods(self):
        self.assertRefused([{"name": "x", "pairs": ["bio_1::EMMAX"], "traits": ["bio_1"]}],
                           "either 'pairs' or 'traits'/'methods'")
        self.assertRefused([{"name": "x", "pairs": ["bio_1::EMMAX"], "methods": ["EMMAX"]}],
                           "either 'pairs' or 'traits'/'methods'")

    def test_malformed_or_unknown_pairs(self):
        self.assertRefused([{"name": "x", "pairs": ["bio_1"]}], "is not trait::method")
        self.assertRefused([{"name": "x", "pairs": ["bio_1::RDA"]}], "emits no column")
        self.assertRefused([{"name": "x", "pairs": ["bio_1::LFMM", "bio_1::LFMM"]}],
                           "duplicate pairs")
        self.assertRefused([{"name": "x", "pairs": []}], "no trait::method pairs")

    def test_a_method_left_without_columns(self):
        self.assertRefused([{"name": "x", "methods": ["EMMAX", "RDA"], "traits": ["bio_1"]}],
                           "method RDA has no column")

    def test_thresholds(self):
        self.assertRefused([{"name": "x", "threshold_type": "fdr"}], "threshold_type must be")
        self.assertRefused([{"name": "x", "threshold_type": "bonf", "threshold_value": 2}],
                           "takes a probability")
        self.assertRefused([{"name": "x", "overrides": {"LFMM": {"type": "top", "value": 0.5}}}],
                           "takes a SNP count")
        self.assertRefused([{"name": "x", "threshold_type": "toppct", "threshold_value": 150}],
                           "takes a percentage")
        self.assertRefused([{"name": "x", "overrides": {"RDA": {"type": "toppct", "value": 0}}}],
                           "takes a percentage")

    def test_strategy(self):
        self.assertRefused([{"name": "x", "strategy": "Intersection"}], "strategy must be")
        # A method name is a strategy only if the set contains that method.
        self.assertRefused([{"name": "x", "methods": ["EMMAX"], "strategy": "LFMM"}],
                           "strategy must be")
        # k-of-n: 2 <= K <= the set's own methods, written exactly
        self.assertRefused([{"name": "x", "strategy": "Cross-method >=4"}],
                           "needs 2 <= K <= the set's 3 method(s)")
        self.assertRefused([{"name": "x", "strategy": "Cross-method >=1"}], "K = 1 is Union")
        self.assertRefused([{"name": "x", "methods": ["EMMAX", "LFMM"],
                             "strategy": "Cross-method >=3"}],
                           "needs 2 <= K <= the set's 2 method(s)")
        self.assertRefused([{"name": "x", "strategy": "Cross-method >= 3"}], "strategy must be")

    def test_clumping_distance(self):
        self.assertRefused([{"name": "x", "clumping_distance": "wide"}],
                           "clumping_distance must be a positive integer")
        self.assertRefused([{"name": "x", "clumping_distance": 0}],
                           "clumping_distance must be a positive integer")
        self.assertRefused([{"name": "x", "clumping_distance": 1.5}],
                           "clumping_distance must be a positive integer")

    def test_regime(self):
        self.assertRefused([{"name": "x", "regime": "wza"}], "not declarable yet")
        self.assertRefused([{"name": "x", "regime": "window"}], "regime must be 'snp'")

    def test_sets_without_configs(self):
        cfg = H.make_config()
        cfg["GWAS"]["configs"] = []
        cfg["GWAS"]["snp_sets"] = [{"name": "x"}]
        with self.assertRaises(ValueError) as cm:
            H.load(cfg)
        self.assertIn("GWAS.snp_sets is declared but GWAS.configs is empty", str(cm.exception))


class TestGwasOnlyIgnoresGeaSets(unittest.TestCase):    # e572e4
    """GEA.snp_sets are resolved where GEA runs. In gwas_only the predictor list is empty,
    so every GEA set used to be refused for want of a trait, in every mode."""

    NO_RDA = [{"method": "EMMAX", "adjust": "bonf", "threshold": "0.05"},
              {"method": "LFMM", "adjust": "bonf", "threshold": "0.05"}]

    def cfg(self, regime, gea_configs):
        cfg = H.make_config(Regime__mode=regime)
        cfg["GEA"]["configs"] = gea_configs
        cfg["GEA"]["snp_sets"] = [{"name": "ovl", "strategy": "Cross-method"}]
        cfg["GWAS"]["snp_sets"] = [{"name": "g"}]
        return cfg

    def test_gwas_only_ignores_gea_sets_and_keeps_gwas_sets(self):
        ns = H.load(self.cfg("gwas_only", self.NO_RDA))
        self.assertFalse(ns["GEA_RUNS"])
        self.assertEqual(sorted(ns["SNP_SET_DECL"]), ["gwas.g"])

    def test_standard_still_resolves_gea_sets(self):
        ns = H.load(self.cfg("standard", self.NO_RDA))
        self.assertEqual(sorted(ns["SNP_SET_DECL"]), ["gea.ovl", "gwas.g"])

    def test_sets_without_gea_configs_are_still_refused(self):
        for regime in ("standard", "gwas_only"):
            with self.subTest(regime=regime):
                with self.assertRaisesRegex(ValueError,
                                            "GEA.snp_sets is declared but GEA.configs is empty"):
                    H.load(self.cfg(regime, []))


class TestTargets(unittest.TestCase):

    @classmethod
    def setUpClass(cls):
        cfg = gea_cfg([{"name": "default"}, {"name": "strict", "threshold_value": 0.01}])
        cfg["GWAS"]["snp_sets"] = [{"name": "pheno"}]
        cls.ns = H.load(cfg)
        cls.patterns = H.producible_patterns(cls.ns)

    def set_targets(self, mode):
        return [t for t in H.targets(self.ns, mode) if "/snp_sets/" in t]

    def test_gea_builds_the_gea_sets_and_their_records(self):
        got = self.set_targets("gea")
        self.assertEqual(sorted(os.path.relpath(t, self.ns["INTER"]) for t in got), [
            "snp_sets/gea.default/selected_snps.tsv", "snp_sets/gea.default/snp_set.yaml",
            "snp_sets/gea.strict/selected_snps.tsv", "snp_sets/gea.strict/snp_set.yaml"])

    def test_gwas_builds_only_the_gwas_sets(self):
        got = self.set_targets("gwas")
        self.assertEqual(len(got), 2)
        self.assertTrue(all("/gwas.pheno/" in t for t in got))

    def test_no_other_mode_builds_a_set(self):
        for mode in ("processing", "prestructure", "structure", "pregea", "gea_x_gwas"):
            self.assertEqual(self.set_targets(mode), [], mode)

    def test_every_set_target_is_producible_by_the_set_rules(self):
        for t in self.set_targets("gea") + self.set_targets("gwas"):
            rules_ = {rule for regex, _smk, rule in self.patterns if regex.match(t)}
            self.assertEqual(rules_, {"snp_set_build"}, t)
        decl_path = self.ns["snp_set_declaration"]("gea.strict")
        self.assertIn("snp_set_declare",
                      {rule for regex, _smk, rule in self.patterns if regex.match(decl_path)})

    def test_build_inputs_are_the_sets_method_tables(self):
        self.assertEqual(self.ns["snp_set_pvalue_inputs"]("gwas.pheno"),
                         [self.ns["pheno_pvalues"](m) for m in sorted(self.ns["GWAS_CONFIGS"])])

    def test_the_wildcard_never_matches_an_unprefixed_or_foreign_name(self):
        rx = self.ns["SNP_SET_REGEX"]
        for name in ("gea.strict", "gwas.pheno_1"):
            self.assertTrue(re.fullmatch(rx, name), name)
        for name in ("mysel", "GEA.strict", "gea.", "gea.a.b", "gea.a-b", "wza.x", "xgea.a"):
            self.assertIsNone(re.fullmatch(rx, name), name)


class TestMaladaptationResolution(unittest.TestCase):
    """resolve_active_snp_sets() against a per-test store in the harness sandbox."""

    _n = 0

    def ns_with(self, sets, snp_sets="all"):
        TestMaladaptationResolution._n += 1
        cfg = gea_cfg(sets, project_name=f"ssres{TestMaladaptationResolution._n}")
        cfg["Maladaptation"]["snp_sets"] = snp_sets
        return H.load(cfg)

    def store(self, ns, name, rows=3):
        d = H.save_snp_set(ns["PROJECT"], name)
        with open(os.path.join(d, "selected_snps.tsv"), "w") as fh:
            fh.write("SNPID\tchr\tpos\tmin_pvalue\n")
            for i in range(rows):
                fh.write(f"1:{i}\t1\t{i}\t1e-8\n")

    def resolve(self, ns):
        # The resolver reports skipped empty sets on stderr; keep the run quiet.
        with H.patched(), contextlib.redirect_stderr(io.StringIO()):
            return ns["resolve_active_snp_sets"]()

    def test_skipping_an_empty_set_is_reported(self):
        ns = self.ns_with([{"name": "strict"}, {"name": "empty"}])
        self.store(ns, "gea.strict")
        self.store(ns, "gea.empty", rows=0)
        err = io.StringIO()
        with H.patched(), contextlib.redirect_stderr(err):
            ns["resolve_active_snp_sets"]()
        self.assertIn("skips SNP set(s) with fewer than 3 SNPs (the RDA offset's floor), "
                      "SNP counts: {'gea.empty': 0}", err.getvalue())

    def test_all_is_the_store_plus_the_declared_sets(self):
        ns = self.ns_with([{"name": "strict"}])
        self.store(ns, "mysel")
        self.store(ns, "gea.strict")
        self.assertEqual(self.resolve(ns), ["gea.strict", "mysel"])

    def test_an_unbuilt_declared_set_is_an_error(self):
        ns = self.ns_with([{"name": "strict"}])
        self.store(ns, "mysel")
        with self.assertRaises(ValueError) as cm:
            self.resolve(ns)
        self.assertIn("not built yet", str(cm.exception))
        self.assertIn("gea.strict", str(cm.exception))

    def test_an_empty_set_is_skipped_by_all(self):
        ns = self.ns_with([{"name": "strict"}, {"name": "empty"}])
        self.store(ns, "gea.strict")
        self.store(ns, "gea.empty", rows=0)
        self.assertEqual(self.resolve(ns), ["gea.strict"])

    def test_a_set_under_three_snps_is_skipped_by_all(self):
        # rda_offset.R stops below 3 SNPs and takes the whole run down with it.
        ns = self.ns_with([{"name": "one"}, {"name": "two"}, {"name": "three"}])
        self.store(ns, "gea.one", rows=1)
        self.store(ns, "gea.two", rows=2)
        self.store(ns, "gea.three", rows=3)
        err = io.StringIO()
        with H.patched(), contextlib.redirect_stderr(err):
            self.assertEqual(ns["resolve_active_snp_sets"](), ["gea.three"])
        self.assertIn("SNP counts: {'gea.one': 1, 'gea.two': 2}", err.getvalue())
        self.assertEqual(ns["MIN_OFFSET_SNPS"], 3)

    def test_the_apps_picker_uses_the_same_floor(self):
        # pickable_snp_sets() must not offer a set the explicit list would refuse.
        ns = self.ns_with([])
        with open(os.path.join(H.REPO_ROOT, "scripts", "clinego.app", "R",
                               "fct_snp_sets.R")) as fh:
            app = re.search(r"^MIN_OFFSET_SNPS <- ([0-9]+)L$", fh.read(), re.M)
        self.assertIsNotNone(app, "MIN_OFFSET_SNPS not found in fct_snp_sets.R")
        self.assertEqual(int(app.group(1)), ns["MIN_OFFSET_SNPS"])

    def test_only_small_sets_is_the_no_sets_error(self):
        ns = self.ns_with([{"name": "empty"}, {"name": "two"}])
        self.store(ns, "gea.empty", rows=0)
        self.store(ns, "gea.two", rows=2)
        with self.assertRaises(ValueError) as cm:
            self.resolve(ns)
        self.assertIn("No curated SNP sets with at least 3 SNPs", str(cm.exception))

    def test_an_explicit_list_may_name_declared_sets(self):
        ns = self.ns_with([{"name": "strict"}], snp_sets=["gea.strict"])
        self.store(ns, "gea.strict")
        self.store(ns, "mysel")
        self.assertEqual(self.resolve(ns), ["gea.strict"])

    def test_an_explicit_list_refuses_unbuilt_missing_and_empty(self):
        ns = self.ns_with([{"name": "strict"}], snp_sets=["gea.strict"])
        with self.assertRaises(ValueError) as cm:
            self.resolve(ns)
        self.assertIn("not built yet", str(cm.exception))

        ns = self.ns_with([], snp_sets=["nosuch"])
        with self.assertRaises(ValueError) as cm:
            self.resolve(ns)
        self.assertIn("not found", str(cm.exception))

        ns = self.ns_with([{"name": "empty"}], snp_sets=["gea.empty"])
        self.store(ns, "gea.empty", rows=0)
        with self.assertRaises(ValueError) as cm:
            self.resolve(ns)
        self.assertIn("fewer than 3 SNPs", str(cm.exception))

        ns = self.ns_with([{"name": "two"}, {"name": "big"}], snp_sets=["gea.big", "gea.two"])
        self.store(ns, "gea.two", rows=2)
        self.store(ns, "gea.big", rows=5)
        with self.assertRaises(ValueError) as cm:
            self.resolve(ns)
        self.assertIn("(SNP counts: {'gea.two': 2})", str(cm.exception))

    def test_a_stale_directory_stays_in_all(self):
        # Declaration removed from config, directory still on disk: documented.
        ns = self.ns_with([])
        self.store(ns, "gea.removed")
        self.assertEqual(self.resolve(ns), ["gea.removed"])


class TestScalarLists(unittest.TestCase):
    """R's yaml writer turns a one-item sequence into a scalar, so a config the
    Shiny app re-saves carries `traits: bio_1`. That must mean ['bio_1'], not the
    characters of the string."""

    def test_a_bare_string_is_a_one_item_list(self):
        d = decl([{"name": "s", "traits": "bio_2", "methods": "LFMM"}], "gea.s")
        self.assertEqual(d["pairs"], ["bio_2::LFMM"])
        d = decl([{"name": "p", "pairs": "bio_3::EMMAX"}], "gea.p")
        self.assertEqual(d["pairs"], ["bio_3::EMMAX"])


def _snakemake_yaml(path):
    """Parse a YAML file with the PyYAML Snakemake reads configs with.

    The image's system python3 (which runs this suite) has no PyYAML; Snakemake
    lives in its own pipx venv, found through the `snakemake` launcher's shebang.
    A missing launcher fails the test: inside the image it is always there.
    """
    exe = shutil.which("snakemake")
    if exe is None:
        raise AssertionError("snakemake is not on PATH — run this suite inside the image")
    with open(exe) as fh:
        shebang = fh.readline()[2:].split()
    python = shebang[1] if shebang and shebang[0].endswith("/env") else shebang[0]
    out = subprocess.run(
        [python, "-I", "-c",
         "import json, sys, yaml; json.dump(yaml.safe_load(open(sys.argv[1])), sys.stdout)",
         path], check=True, capture_output=True, text=True)
    return json.loads(out.stdout)


class TestRoundTrip(unittest.TestCase):
    """The config block the Shiny app shows for a saved set resolves to that set.

    tests/fixtures/snp_set_roundtrip/ holds the golden pair: snippet.yaml (the
    block the app shows) and record.json (the pairs and cells the app's record
    holds). The R half — that the app produces exactly these two files, and that
    build_snp_set.R rebuilds the app's TSV from the record — is Block 7b of
    tests/testthat/test-equivalence-app-pipeline.R; the fixture is described in
    tests/lib/snp_set_roundtrip.R. Same universe as BASE_CONFIG (bio_1..bio_3,
    EMMAX / LFMM / RDA), so RDA's registry pin is the real one here too.
    """

    FIXTURE = os.path.join(H.REPO_ROOT, "tests", "fixtures", "snp_set_roundtrip")

    def setUp(self):
        self.snippet = _snakemake_yaml(os.path.join(self.FIXTURE, "snippet.yaml"))
        with open(os.path.join(self.FIXTURE, "record.json")) as fh:
            self.record = json.load(fh)

    def test_the_snippet_resolves_to_the_recorded_pairs_and_cells(self):
        sets = self.snippet["GEA"]["snp_sets"]
        self.assertEqual(len(sets), 1)
        cfg = H.make_config()
        cfg["GEA"]["snp_sets"] = sets
        d = H.load(cfg)["SNP_SET_DECL"]["gea." + sets[0]["name"]]
        self.assertEqual(d["pairs"], self.record["pairs"])
        self.assertEqual({k: (v["type"], float(v["value"])) for k, v in d["cells"].items()},
                         {k: (v["type"], float(v["value"]))
                          for k, v in self.record["cells"].items()})
        for field in ("source_module", "regime", "strategy", "clumping_distance"):
            self.assertEqual(d[field], self.record[field], field)

    def test_the_fixture_exercises_what_it_claims(self):
        # Guards the goldens against a regeneration that quietly loses a case.
        entry = self.snippet["GEA"]["snp_sets"][0]
        self.assertIn("pairs", entry)                       # non-rectangular
        self.assertNotIn("bio_3::LFMM", entry["overrides"])  # unselected override left out
        self.assertNotIn("climate_multivariate::RDA", entry["overrides"])  # pinned, not overridden
        self.assertEqual(self.record["cells"]["climate_multivariate::RDA"],
                         {"type": "bonf", "value": 0.01})
        self.assertEqual(self.record["cells"]["bio_1::LFMM"]["value"], 1.23456789e-3)


if __name__ == "__main__":
    unittest.main()
