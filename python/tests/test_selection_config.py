"""Tests of the python selection-config parser. No ROOT files or pyevtana needed.

    python3 -m unittest discover -s Mu2eEvtAna/python/tests
"""
import copy
import json
import os
import re
import sys
import unittest

HERE = os.path.dirname(os.path.abspath(__file__))
PYDIR = os.path.dirname(HERE)
REPO = os.path.dirname(PYDIR)
sys.path.insert(0, PYDIR)

import selection_config as sc

EXAMPLE = os.path.join(REPO, "data", "selections", "run1a_mumem_example.json")


def _read(path):
    with open(path) as handle:
        return handle.read()


def good():
    return {
        "schema": sc.SCHEMA,
        "cuts": {
            "electron": {"var": "trk.charge", "max": 0},
            "p_win": {"var": "trk.p", "gt": 90, "max": 110},
            "crv": {"var": "crv.dt", "quant": "none", "gt": 0, "max": 150},
            "early": {"var": "trk.t0", "le": 540},
        },
        "sets": [{"id": 100, "name": "s", "cuts": ["electron", "p_win", "crv"],
                  "regions": [{"id": 101, "name": "r", "invert": ["crv"]}]}],
    }


def loads(d):
    return sc.loads(json.dumps(d), source="t.json")


class Fails(unittest.TestCase):
    def check(self, d, fragment):
        with self.assertRaises(sc.SelectionConfigError) as ctx:
            loads(d)
        self.assertIn(fragment, str(ctx.exception))


class TestValid(unittest.TestCase):
    def test_minimal(self):
        cfg = loads(good())
        self.assertEqual([s.id for s in cfg], [100, 101])
        self.assertEqual(cfg.sets[0].hists, ["evt", "trk"])

    def test_example_file(self):
        cfg = sc.load(EXAMPLE)
        self.assertEqual(len(cfg.sets), 16)
        self.assertEqual([s.id for s in cfg if s.parent is None], [9075, 9079])

    def test_comments_are_accepted(self):
        text = '{"schema": "%s", // a comment\n "sets": [ /* block */ {"id": 1, "name": "a // not a comment",' \
               ' "cuts": [{"var": "trk.p", "min": 1}]}]}' % sc.SCHEMA
        cfg = sc.loads(text)
        self.assertEqual(cfg.sets[0].name, "a // not a comment")


class TestMalformed(Fails):
    def test_syntax(self):
        with self.assertRaises(sc.SelectionConfigError) as ctx:
            sc.loads('{"schema": ', source="x.json")
        self.assertIn("line 1", str(ctx.exception))

    def test_duplicate_json_key(self):
        with self.assertRaises(sc.SelectionConfigError) as ctx:
            sc.loads('{"schema": "a", "schema": "b"}')
        self.assertIn("duplicate key", str(ctx.exception))

    def test_top_level_not_object(self):
        with self.assertRaises(sc.SelectionConfigError):
            sc.loads("[1]")

    def test_unknown_top_key(self):
        d = good(); d["bogus"] = 1
        self.check(d, 'unknown key "bogus"')

    def test_schema(self):
        d = good(); del d["schema"]
        self.check(d, "missing \"schema\"")
        d = good(); d["schema"] = "mu2eevtana.selections/2"
        self.check(d, "unsupported schema")

    def test_sets_empty(self):
        d = good(); d["sets"] = []
        self.check(d, '"sets" must be a non-empty array')

    def test_unknown_variable(self):
        d = good(); d["cuts"]["electron"]["var"] = "trk.nope"
        self.check(d, 'unknown variable "trk.nope"')

    def test_unknown_cut_name(self):
        d = good(); d["sets"][0]["cuts"].append("missing")
        self.check(d, 'unknown cut "missing"')

    def test_unknown_cut_key(self):
        d = good(); d["cuts"]["electron"]["lt"] = 3
        self.check(d, 'unknown key "lt"')

    def test_leaf_without_operator(self):
        d = good(); d["cuts"]["electron"] = {"var": "trk.p"}
        self.check(d, "needs at least one of")

    def test_min_not_below_max(self):
        d = good(); d["cuts"]["p_win"] = {"var": "trk.p", "min": 5, "max": 5}
        self.check(d, "min must be below max")

    def test_outside_needs_pair(self):
        d = good(); d["cuts"]["p_win"] = {"var": "trk.p", "outside": [3, 1]}
        self.check(d, "low < high")

    def test_non_numeric_bound(self):
        d = good(); d["cuts"]["p_win"]["max"] = "110"
        self.check(d, "must be a number")

    def test_vector_variable_needs_quant(self):
        d = good(); del d["cuts"]["crv"]["quant"]
        self.check(d, "give \"quant\"")

    def test_quant_on_scalar(self):
        d = good(); d["cuts"]["electron"]["quant"] = "any"
        self.check(d, "only applies to multi-valued")

    def test_bad_quant(self):
        d = good(); d["cuts"]["crv"]["quant"] = "some"
        self.check(d, '"quant" must be')

    def test_combinator_mixed(self):
        d = good(); d["cuts"]["bad"] = {"all": [{"var": "trk.p", "min": 1}], "any": []}
        self.check(d, "exactly one of")

    def test_cut_cycle(self):
        d = good(); d["cuts"]["a"] = {"not": "b"}; d["cuts"]["b"] = {"not": "a"}
        self.check(d, "in a cycle")

    def test_duplicate_id(self):
        d = good(); d["sets"][0]["regions"][0]["id"] = 100
        self.check(d, "duplicate id 100")

    def test_duplicate_name(self):
        d = good(); d["sets"][0]["regions"][0]["name"] = "s"
        self.check(d, 'duplicate name "s"')

    def test_id_range(self):
        d = good(); d["sets"][0]["id"] = sc.MAX_ID
        self.check(d, "outside the allowed range")
        d = good(); d["sets"][0]["id"] = -1
        self.check(d, "outside the allowed range")

    def test_id_not_integer(self):
        d = good(); d["sets"][0]["id"] = 1.5
        self.check(d, '"id" must be an integer')
        d = good(); d["sets"][0]["id"] = True
        self.check(d, '"id" must be an integer')

    def test_cut_listed_twice(self):
        d = good(); d["sets"][0]["cuts"].append("electron")
        self.check(d, "is listed twice")

    def test_bad_hist_type(self):
        d = good(); d["sets"][0]["hists"] = ["evt", "foo"]
        self.check(d, 'unknown histogram type "foo"')


class TestRegions(Fails):
    def regions(self, **region):
        d = good()
        d["sets"][0]["regions"] = [dict(id=101, name="r", **region)]
        return d

    def test_invert(self):
        cfg = loads(self.regions(invert=["electron"]))
        reg = cfg.by_id()[101]
        self.assertEqual(reg.parent, 100)
        self.assertEqual(reg.derivation, "invert electron")
        self.assertEqual(reg.cuts[0].expr.kind, "not")
        self.assertEqual(cfg.sets[0].cuts[0].expr.kind, "leaf")      # the parent is untouched
        self.assertEqual(reg.hists, cfg.sets[0].hists)

    def test_replace_with_name_and_inline(self):
        cfg = loads(self.regions(replace={"p_win": "early", "crv": {"var": "trk.p", "min": 1}}))
        reg = cfg.by_id()[101]
        self.assertEqual(reg.cuts[1].expr.le, 540)
        self.assertEqual(reg.cuts[2].expr.min, 1)
        self.assertEqual(reg.derivation, "replace p_win; replace crv")

    def test_drop_and_add(self):
        cfg = loads(self.regions(drop=["crv"], add=["early", {"var": "trk.p", "min": 3}]))
        self.assertEqual([c.name for c in cfg.by_id()[101].cuts],
                         ["electron", "p_win", "early", "added0"])

    def test_region_hists_override(self):
        cfg = loads(self.regions(hists=["trk"]))
        self.assertEqual(cfg.by_id()[101].hists, ["trk"])

    def test_operations_name_cuts_of_the_parent(self):
        self.check(self.regions(invert=["early"]), 'which is not in the cut list of set "s"')
        self.check(self.regions(replace={"early": "p_win"}), "not in the cut list")
        self.check(self.regions(drop=["early"]), "not in the cut list")

    def test_add_existing_cut(self):
        self.check(self.regions(add=["electron"]), "already in the region's cut list")

    def test_bad_region_shapes(self):
        self.check(self.regions(invert="crv"), '"invert" must be an array')
        self.check(self.regions(replace=["crv"]), '"replace" must be an object')
        self.check(self.regions(bogus=1), 'unknown key "bogus"')
        d = good(); d["sets"][0]["regions"] = ["x"]
        self.check(d, "a region must be an object")

    def test_regions_not_an_array(self):
        d = good(); d["sets"][0]["regions"] = {}
        self.check(d, '"regions" must be an array')


class TestEvaluate(unittest.TestCase):
    """Cut semantics on supplied values: min inclusive, max exclusive, gt/le strict/inclusive."""

    def evaluate(self, cut, **values):
        d = good(); d["cuts"]["x"] = cut; d["sets"][0]["cuts"] = ["x"]; del d["sets"][0]["regions"]
        expr = loads(d).sets[0].cuts[0].expr
        return expr.evaluate(lambda var: values[var.name.replace(".", "_")])

    def test_range(self):
        cut = {"var": "trk.p", "min": 90, "max": 110}
        self.assertTrue(self.evaluate(cut, trk_p=90.0))
        self.assertFalse(self.evaluate(cut, trk_p=110.0))
        self.assertFalse(self.evaluate(cut, trk_p=float("nan")))

    def test_gt_le_abs_eq_in_outside(self):
        self.assertFalse(self.evaluate({"var": "trk.p", "gt": 5}, trk_p=5.0))
        self.assertTrue(self.evaluate({"var": "trk.p", "le": 5}, trk_p=5.0))
        self.assertTrue(self.evaluate({"var": "trk.pz", "abs": True, "max": 3}, trk_pz=-2.0))
        self.assertTrue(self.evaluate({"var": "trk.nactive", "in": [3, 4]}, trk_nactive=4))
        self.assertFalse(self.evaluate({"var": "trk.p", "outside": [1, 2]}, trk_p=1.5))
        self.assertTrue(self.evaluate({"var": "trk.p", "outside": [1, 2]}, trk_p=2.0))
        self.assertTrue(self.evaluate({"var": "trk.p", "ne": 1}, trk_p=2.0))

    def test_quantifiers(self):
        for quant, values, expect in (("any", [1, 9], True), ("all", [1, 9], False),
                                      ("none", [1, 9], False), ("none", [9, 9], True),
                                      ("any", [], False), ("all", [], True), ("none", [], True)):
            cut = {"var": "crv.dt", "quant": quant, "max": 5}
            self.assertEqual(self.evaluate(cut, crv_dt=values), expect, (quant, values))

    def test_combinators(self):
        cut = {"any": [{"all": [{"var": "trk.p", "gt": 1}, {"var": "trk.pz", "gt": 1}]},
                       {"not": {"var": "trk.p", "gt": 0}}]}
        self.assertTrue(self.evaluate(cut, trk_p=2.0, trk_pz=2.0))
        self.assertFalse(self.evaluate(cut, trk_p=2.0, trk_pz=0.0))
        self.assertTrue(self.evaluate(cut, trk_p=-1.0, trk_pz=0.0))


class TestVariableTable(unittest.TestCase):
    def test_matches_cpp_registry(self):
        """The table lists exactly the variables of src/SelectionVariables.cc, in order."""
        path = os.path.join(REPO, "src", "SelectionVariables.cc")
        if not os.path.exists(path):
            self.skipTest("C++ sources not present")
        cpp = re.findall(r'(?:Scalar|Multi)\s*\(\s*"([^"]+)"', _read(path))
        self.assertEqual([v.name for v in sc.VARIABLES], cpp)

    def test_multi_flags_match_cpp(self):
        path = os.path.join(REPO, "src", "SelectionVariables.cc")
        if not os.path.exists(path):
            self.skipTest("C++ sources not present")
        multi = re.findall(r'Multi\s*\(\s*"([^"]+)"', _read(path))
        self.assertEqual([v.name for v in sc.VARIABLES if v.multi], multi)

    def test_python_accessors_cover_the_flagged_variables(self):
        try:
            import selections
        except ImportError:
            self.skipTest("pyevtana not available")
        self.assertEqual({v.name for v in sc.VARIABLES if v.python}, set(selections.PY_VARIABLES))

    def test_unsupported_variable_is_reported_when_building(self):
        try:
            import selections
        except ImportError:
            self.skipTest("pyevtana not available")
        d = good(); d["cuts"]["electron"] = {"var": "mc.p", "gt": 1}
        cfg = loads(d)                          # valid: the C++ side reads it
        with self.assertRaises(sc.UnsupportedVariableError) as ctx:
            selections.build_selection_sets(cfg)
        self.assertIn("not supported in python", str(ctx.exception))
        self.assertIn("mc.p", str(ctx.exception))

    def test_reserved_id_collision(self):
        try:
            import selections
        except ImportError:
            self.skipTest("pyevtana not available")
        with self.assertRaises(sc.SelectionConfigError):
            selections.build_selection_sets(loads(good()), reserved={100})


class TestCppFixtures(unittest.TestCase):
    """The malformed examples the C++ parser was tested with fail here too."""

    def test_fixtures(self):
        fixtures = os.path.join(os.environ.get("SELECTION_BAD_DIR", ""))
        if not fixtures or not os.path.isdir(fixtures):
            self.skipTest("set SELECTION_BAD_DIR to a directory of malformed configs")
        for name in sorted(os.listdir(fixtures)):
            if name.endswith(".json") and name != "collision.json":   # collides only at booking
                with self.assertRaises(sc.SelectionConfigError, msg=name):
                    sc.load(os.path.join(fixtures, name))


if __name__ == "__main__":
    unittest.main()
