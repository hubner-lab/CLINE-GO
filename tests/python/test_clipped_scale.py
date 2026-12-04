"""Maladaptation.clipped_scale: the 99th-percentile twin of every min-max offset map.

Pinned:
  * opt-in: unset, null or false asks for no new file, so a finished tree schedules nothing new;
    anything but a boolean is refused at parse time;
  * on, every local map the run draws (pies, points, ranks; the Tajima's D and pi variants under
    Population.calc_stats) and, with forward_reverse, the reverse map's pies and points get a twin
    `q99_{map}.png` beside the map, its PNG and SVG made by plot_offset_map_q99 alone; the min-max
    maps stay with their own rules and nothing else moves. The prefix is what keeps the two apart
    for any matcher, this file's constraint-blind one included: a `{map}_q99` suffix matched the
    min-max rules' `genetic_offset_*_{view}` patterns, and globs such as genetic_offset_piemap_*;
  * the forward arrows map gets no twin; with emit_plots false there are none;
  * each twin reads the raster its map is drawn from: the reverse raster for a reverse twin, plus
    the trait file of a trait variant and the site table of the ranks map (_q99_inputs, inside
    unpack(), where the static rule parser cannot see them).
"""
import os
import types
import unittest

import _smk_harness as H

SMK = os.path.join(H.REPO_ROOT, "workflow", "rules", "maladaptation.smk")
TWIN = "q99_"
LOCAL = ("genetic_offset_piemap_notrait", "genetic_offset_piemap_points",
         "genetic_offset_piemap_ranks")
TRAITS = ("genetic_offset_piemap_tajima_d", "genetic_offset_piemap_pi_diversity")
REVERSE = ("genetic_offset_reverse_piemap_pies", "genetic_offset_reverse_piemap_points")


def load(cs=None, fr=None, **extra):
    overrides = dict(extra)
    if cs is not None:
        overrides["Maladaptation__clipped_scale"] = cs
    if fr is not None:
        overrides["Maladaptation__forward_reverse"] = fr
    ns = H.load(H.make_config(**overrides))
    H.save_snp_set(ns["PROJECT"], "curated")
    return ns


def q99_inputs(ns):
    """_q99_inputs of maladaptation.smk, defined in the common.smk namespace."""
    with open(SMK) as handle:
        text = handle.read()
    start = text.index("def _q99_is_reverse(wc):")
    end = text.index("\nrule plot_offset_map_q99", start)
    env = dict(ns)
    exec(compile(text[start:end], SMK, "exec"), env)
    return env["_q99_inputs"]


def twins(targets):
    return [t for t in targets if os.path.basename(t).startswith(TWIN) and t.endswith(".png")]


def stem(twin):
    """The min-max map's file stem of a twin."""
    return os.path.basename(twin)[len(TWIN):-len(".png")]


def min_max(twin):
    """The min-max map beside a twin."""
    return os.path.join(os.path.dirname(twin), stem(twin) + ".png")


def made_by(ns):
    patterns = H.producible_patterns(ns)
    return lambda path: sorted({r for regex, _smk, r in patterns if regex.match(path)})


class TestConfig(unittest.TestCase):

    def test_off_unless_asked(self):
        for cs in (None, False):
            with self.subTest(cs=cs):
                ns = load(cs)
                self.assertFalse(ns["MALA_CLIPPED_SCALE"])
                self.assertEqual(twins(H.targets(ns, "maladaptation")), [])
        ns = load(True)
        self.assertTrue(ns["MALA_CLIPPED_SCALE"])
        self.assertEqual(ns["CLIP_QUANTILE"], 0.99)

    def test_a_non_boolean_is_refused(self):
        for cs in ("yes", 1, 0.99):
            with self.subTest(cs=cs):
                with self.assertRaisesRegex(ValueError, "clipped_scale must be true or false"):
                    H.load(H.make_config(Maladaptation__clipped_scale=cs))


class TestTargets(unittest.TestCase):

    def test_every_local_map_gets_one_twin_made_by_one_rule(self):
        ns = load(True)
        targets = H.targets(ns, "maladaptation")
        tw = twins(targets)
        # the harness config: GF with spatial_correction 'both' (2 tags), geometric and RDA
        # (nospatial), one set, one scenario; three local maps each
        self.assertEqual(len(tw), 4 * len(LOCAL))
        by = made_by(ns)
        for t in tw:
            with self.subTest(twin=t):
                self.assertIn(stem(t), LOCAL)
                self.assertIn(min_max(t), targets)                     # its min-max map is listed
                self.assertEqual(by(t), ["plot_offset_map_q99"])
                self.assertEqual(by(t[:-len(".png")] + ".svg"), ["plot_offset_map_q99"])
        # the min-max maps stay with their own rules
        for t in targets:
            base = os.path.basename(t)
            if base.startswith("genetic_offset_") and base.endswith(".png"):
                with self.subTest(min_max=t):
                    self.assertNotIn("plot_offset_map_q99", by(t))
        # nothing else moves
        self.assertEqual(sorted(set(targets) - set(tw)), sorted(H.targets(load(), "maladaptation")))

    def test_reverse_maps_and_trait_variants_get_twins_the_forward_map_none(self):
        ns = load(True, {"enabled": True}, Population__calc_stats=True)
        tw = twins(H.targets(ns, "maladaptation"))
        self.assertEqual(sorted({stem(t) for t in tw}), sorted(LOCAL + TRAITS + REVERSE))
        self.assertEqual(len(tw), 4 * len(LOCAL + TRAITS + REVERSE))
        self.assertFalse(any("forward_map" in t for t in tw))
        by = made_by(ns)
        for t in tw:
            with self.subTest(twin=t):
                self.assertEqual(by(t), ["plot_offset_map_q99"])

    def test_no_twins_without_plots(self):
        ns = load(True, {"enabled": True}, Maladaptation__emit_plots=False)
        self.assertEqual(twins(H.targets(ns, "maladaptation")), [])


class TestInputs(unittest.TestCase):

    def test_each_twin_reads_what_its_map_is_drawn_from(self):
        ns = load(True, {"enabled": True}, Population__calc_stats=True)
        f = q99_inputs(ns)
        sc = ns["SCENARIO_NAMES"][0]
        run = ("geometric_offset", "curated", "nospatial", sc)

        def wc(offset_map):
            return types.SimpleNamespace(method=run[0], run_label=run[1], spatial_tag=run[2],
                                         scenario=sc, offset_map=offset_map)

        for name in LOCAL + TRAITS:
            with self.subTest(map=name):
                d = f(wc(name))
                self.assertEqual(d["offset_raster"], ns["mala_offset_raster"](*run))
                self.assertEqual(d["samples"], ns["W"]["metadata_climate_valid"])
        for name in REVERSE:
            with self.subTest(map=name):
                d = f(wc(name))
                self.assertEqual(d["offset_raster"], ns["mala_offset_reverse_raster"](*run))
                self.assertNotIn("site_values", d)
                self.assertNotIn("trait_file", d)
        self.assertEqual(f(wc("genetic_offset_piemap_ranks"))["site_values"],
                         ns["mala_offset_site_values"](*run))
        self.assertEqual(f(wc("genetic_offset_piemap_tajima_d"))["trait_file"], ns["O"]["tajima"])
        self.assertEqual(f(wc("genetic_offset_piemap_pi_diversity"))["trait_file"], ns["O"]["pi_div"])
        for name in ("genetic_offset_piemap_notrait", "genetic_offset_piemap_points"):
            d = f(wc(name))
            self.assertNotIn("site_values", d)
            self.assertNotIn("trait_file", d)


if __name__ == "__main__":
    unittest.main()
