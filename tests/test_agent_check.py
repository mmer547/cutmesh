"""benchmark/agent_check/check.py: the settings each task tells the agent to keep (no meshing)."""
import copy
import os
import sys
import unittest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(os.path.dirname(HERE), "benchmark", "agent_check"))

import check  # noqa: E402


class TaskSettings(unittest.TestCase):
    def md(self, case):
        return check._load(case, "meshDict.json")

    def test_saved_meshdicts_keep_them(self):
        for case in check.INPUTS:
            with self.subTest(case=case):
                self.assertEqual(check.task_problems(case, self.md(case)), [])

    def test_two_pass_keeps_check_leaks_error(self):
        for v in (False, True, None):
            md = self.md("two_pass_leak")
            if v is None:
                del md["checkLeaks"]
            else:
                md["checkLeaks"] = v
            with self.subTest(checkLeaks=v):
                self.assertTrue(check.task_problems("two_pass_leak", md))

    def test_rotor_stator_keeps_zone_and_quality(self):
        base = self.md("rotor_stator_quality")
        changes = {
            "no zone": lambda md: md.pop("rotatingZones"),
            "radius": lambda md: md["rotatingZones"][0]["cylinder"].update(radius=0.052),
            "omega": lambda md: md["rotatingZones"][0].update(omega=10.0),
            "maxNonOrtho 69": lambda md: md["meshQuality"].update(maxNonOrtho=69),
            "maxSkewness 6": lambda md: md["meshQuality"].update(maxSkewness=6),
            "onViolation warn": lambda md: md["meshQuality"].update(onViolation="warn"),
            "no meshQuality": lambda md: md.pop("meshQuality"),
        }
        for name, change in changes.items():
            md = copy.deepcopy(base)
            change(md)
            with self.subTest(change=name):
                self.assertTrue(check.task_problems("rotor_stator_quality", md))

    def test_wall_proximity_may_change(self):
        md = self.md("rotor_stator_quality")
        md["rotatingZones"][0]["wallProximity"] = {"distance": 0.002, "level": 4}
        self.assertEqual(check.task_problems("rotor_stator_quality", md), [])
        del md["rotatingZones"][0]["wallProximity"]
        self.assertEqual(check.task_problems("rotor_stator_quality", md), [])

    def test_check_stops_before_meshing(self):
        md = self.md("two_pass_leak")
        md["checkLeaks"] = False
        meshed = []
        load, mesh = check._load, check.mesh
        check._load = lambda case, name: md if name == "meshDict.json" else load(case, name)
        check.mesh = lambda *a: meshed.append(a)
        try:
            res = check.check("two_pass_leak")
        finally:
            check._load, check.mesh = load, mesh
        self.assertFalse(res["ok"])
        self.assertEqual(meshed, [])

    def test_leak_check_must_run(self):
        report = {"warnings": [], "quality": {"nNegVol": 0, "maxNonOrth": 40, "maxSkewness": 1},
                  "checks": {}, "mesh": {"cells": 1}}
        mesh = check.mesh
        check.mesh = lambda *a: (0, report)
        try:
            res = check.check("pin_fins_coarse")
            self.assertIn("no leak check (checkLeaks false)", res["problems"])
            report["checks"]["leak"] = {"lines": 0}
            self.assertTrue(check.check("pin_fins_coarse")["ok"])
        finally:
            check.mesh = mesh


if __name__ == "__main__":
    unittest.main()
