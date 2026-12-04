"""Maladaptation.forward_reverse: forward and reverse genetic offset (Gougherty et al. 2021).

Pinned:
  * opt-in: unset or `enabled: false` asks for no new file, so a finished tree schedules
    nothing new;
  * enabled, every set x method x spatial tag x scenario asks for its forward, reverse and
    reverse-map tables, each made by offset_forward_reverse alone, and (unless
    Maladaptation.emit_plots is false) its reverse map, pies and points, and its forward
    arrows map, each PNG and its SVG from one plot rule; the geometric offset's LFMM2 effects
    come from one set-independent rule;
  * the migration radii parse from a YAML list or a comma string, sorted; anything else (an
    unknown key, a non-boolean switch, a radius that is not a positive number, a repeat) is
    refused at parse time;
  * the method-specific inputs (_offset_space_inputs, inside unpack() where the static rule
    parser cannot see them): GF reads its adaptive model, the geometric offset the effects and
    the set, the RDA offset the imputed matrix labelled by its filtered vcfsnp, its diagnostics
    and, only when it conditions on PCs, the PCA files.
"""
import os
import types
import unittest

import _smk_harness as H

SMK = os.path.join(H.REPO_ROOT, "workflow", "rules", "maladaptation.smk")


def load(fr=None, **extra):
    overrides = dict(extra)
    if fr is not None:
        overrides["Maladaptation__forward_reverse"] = fr
    ns = H.load(H.make_config(**overrides))
    H.save_snp_set(ns["PROJECT"], "curated")
    return ns


def offset_space_inputs(ns):
    """_offset_space_inputs of maladaptation.smk, defined in the common.smk namespace."""
    with open(SMK) as handle:
        text = handle.read()
    start = text.index("def _offset_space_inputs(wc):")
    end = text.index("\ndef _input_or_null", start)
    env = dict(ns)
    exec(compile(text[start:end], SMK, "exec"), env)
    return env["_offset_space_inputs"]


def wc(method, run_label="curated", spatial_tag="nospatial"):
    return types.SimpleNamespace(method=method, run_label=run_label, spatial_tag=spatial_tag)


class TestConfig(unittest.TestCase):

    def test_off_unless_enabled(self):
        for fr in (None, {}, {"enabled": False}):
            with self.subTest(fr=fr):
                ns = load(fr)
                self.assertFalse(ns["FR_ENABLED"])
                self.assertEqual(ns["FR_MAX_DISTANCE_ARG"], "NULL")

    def test_radii_from_a_list_or_a_comma_string(self):
        for km in ([100, 50, 250], "100, 50,250", ["50", 100.0, 250]):
            with self.subTest(km=km):
                ns = load({"enabled": True, "max_distance_km": km})
                self.assertEqual(ns["FR_MAX_DISTANCE_KM"], [50.0, 100.0, 250.0])
                self.assertEqual(ns["FR_MAX_DISTANCE_ARG"], "50,100,250")
        self.assertEqual(load({"enabled": True, "max_distance_km": [2.5]})["FR_MAX_DISTANCE_ARG"], "2.5")

    def test_bad_values_are_refused(self):
        for fr, msg in (({"enabled": "yes"}, "true or false"),
                        ({"enabled": True, "radius": 5}, "unknown key"),
                        ({"enabled": True, "max_distance_km": [0]}, "positive"),
                        ({"enabled": True, "max_distance_km": [-5]}, "positive"),
                        ({"enabled": True, "max_distance_km": ["far"]}, "positive"),
                        ({"enabled": True, "max_distance_km": [".inf"]}, "positive"),
                        ({"enabled": True, "max_distance_km": [50, 50]}, "twice"),
                        ("on", "mapping")):
            with self.subTest(fr=fr):
                with self.assertRaisesRegex(ValueError, msg):
                    H.load(H.make_config(Maladaptation__forward_reverse=fr))


class TestTargets(unittest.TestCase):

    TABLES = ("genetic_offset_forward.tsv", "genetic_offset_reverse.tsv",
              "genetic_offset_reverse_map.tsv")
    # each map (PNG, its SVG beside it) and the one rule that draws it
    MAPS = {"genetic_offset_reverse_piemap_pies.png": "plot_offset_reverse_piemap",
            "genetic_offset_reverse_piemap_points.png": "plot_offset_reverse_piemap",
            "genetic_offset_forward_map.png": "plot_offset_forward_map"}

    @classmethod
    def new_files(cls, targets):
        return [t for t in targets if os.path.basename(t) in cls.TABLES + tuple(cls.MAPS)]

    def test_nothing_new_when_off(self):
        ns = load()
        self.assertEqual(self.new_files(H.targets(ns, "maladaptation")), [])

    def test_every_run_asks_for_its_tables_and_maps_each_made_by_one_rule(self):
        ns = load({"enabled": True})
        targets = H.targets(ns, "maladaptation")
        new = self.new_files(targets)
        # the harness config: GF with spatial_correction 'both' (2 tags), geometric and RDA
        # (nospatial), one set, one scenario; three tables and three maps each
        self.assertEqual(len(new), 6 * 4)
        patterns = H.producible_patterns(ns)

        def made_by(path):
            return sorted({r for regex, _smk, r in patterns if regex.match(path)})

        for t in new:
            with self.subTest(target=t):
                want = self.MAPS.get(os.path.basename(t), "offset_forward_reverse")
                self.assertEqual(made_by(t), [want])
                if t.endswith(".png"):
                    self.assertEqual(made_by(t[:-len(".png")] + ".svg"), [want])
        effects = ns["go_lfmm_effects_file"]()
        self.assertEqual(sorted({r for regex, _smk, r in patterns if regex.match(effects)}),
                         ["geometric_lfmm_effects"])
        # the local offset targets are untouched by the switch
        off = H.targets(load(), "maladaptation")
        self.assertEqual(sorted(set(targets) - set(new)), sorted(off))

    def test_tables_without_maps_when_plots_are_off(self):
        ns = load({"enabled": True}, Maladaptation__emit_plots=False)
        new = self.new_files(H.targets(ns, "maladaptation"))
        self.assertEqual(len(new), 3 * 4)
        self.assertEqual(sorted({os.path.basename(t) for t in new}), sorted(self.TABLES))


class TestMethodInputs(unittest.TestCase):

    def test_each_method_reads_what_rebuilds_its_offset_space(self):
        ns = load({"enabled": True})
        f = offset_space_inputs(ns)
        W = ns["W"]
        gf = f(wc("gradient_forest", spatial_tag="spatial"))
        self.assertEqual(gf, {"model": ns["mala_model"]("gradient_forest", "curated", "spatial", "adaptive")})
        go = f(wc("geometric_offset"))
        self.assertEqual(go["model"], ns["go_lfmm_effects_file"]())
        self.assertEqual(go["vcfsnp"], W["vcfsnp_imp_full"])
        self.assertEqual(go["sigsnps"], ns["snp_set_file"]("curated"))
        self.assertNotIn("lfmm", go)
        rda = f(wc("rda_offset"))
        self.assertEqual(rda["lfmm"], W["lfmm_imp_full_climate"])
        self.assertEqual(rda["vcfsnp"], W["vcfsnp_imp_full"])   # the FILTERED matrix's labels
        self.assertEqual(rda["removed"], W["removed_full"])
        self.assertTrue(rda["rda_diag"].endswith("/rda_offset/curated_nospatial/rda_offset_diagnostics.tsv"))
        self.assertNotIn("pca", rda)

    def test_pcs_only_when_the_rda_conditions_on_them(self):
        ns = load({"enabled": True}, Maladaptation__methods__rda_offset__condition_pcs=2)
        rda = offset_space_inputs(ns)(wc("rda_offset"))
        self.assertEqual(rda["pca"], ns["W"]["pca_projections"])
        self.assertEqual(rda["climate_valid"], ns["W"]["climate_valid_samples"])


if __name__ == "__main__":
    unittest.main()
