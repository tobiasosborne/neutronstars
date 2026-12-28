"""Tests for tools/pace.py. Run: python3 -I tools/test_pace.py

Fixture: the shape of `quota --json` as observed on 2026-12-28T22:14:45Z
(Claude weekly used 0.80, precise 79.6; window 2026-12-22T16:00Z to
2026-12-29T16:00Z). The `quota` CLI printed "9.4% behind" for the same poll.
"""
import copy
import importlib.util
import unittest
from datetime import datetime, timezone
from pathlib import Path

spec = importlib.util.spec_from_file_location("pace", Path(__file__).with_name("pace.py"))
pace = importlib.util.module_from_spec(spec)
spec.loader.exec_module(pace)

NOW = datetime(2026, 12, 28, 22, 14, 45, tzinfo=timezone.utc)


def window(kind, used, scope=None, locked=None):
    k = {"kind": kind}
    if scope:
        k["scope"] = scope
    return {"vendor": "claude", "kind": k, "used": used, "length": "PT168H",
            "started_at": "2026-12-22T16:00:00Z", "resets_at": "2026-12-29T16:00:00Z",
            "locked_reason": locked}


SNAP = [{"vendor": "claude",
         "windows": [window("weekly", 0.8), window("weekly_model", 0.27, scope="fable")],
         "fetched_at": "2026-12-28T22:14:45Z",
         "raw": {"limits": [{"kind": "weekly_all", "percent": 80, "percent_precise": 79.6}]}},
        {"vendor": "codex", "windows": [], "fetched_at": "2026-12-28T22:14:45Z"}]


class Headroom(unittest.TestCase):
    def check(self, name, got, want, tol):
        print(f"{name}: expected {want:.4f}, computed {got:.4f}, "
              f"error {abs(got - want):.2e}, tolerance {tol:.0e}")
        self.assertLessEqual(abs(got - want), tol)

    def test_recorded_poll(self):
        h = pace.headroom(SNAP, NOW)
        # elapsed = 6 d 6 h 14 min 45 s = 540885 s of 604800 s
        self.check("pace %", h["pace"], 100 * 540885 / 604800, 1e-9)
        self.check("used %", h["used"], 80.0, 1e-9)
        self.check("headroom pts (CLI printed 9.4)", h["headroom"], 9.4320, 1e-3)

    def test_precise_wins_when_higher(self):
        s = copy.deepcopy(SNAP)
        s[0]["raw"]["limits"][0]["percent_precise"] = 80.4
        self.check("used % pessimistic", pace.headroom(s, NOW)["used"], 80.4, 1e-9)

    def test_fable_scope(self):
        h = pace.headroom(SNAP, NOW, kind="weekly_model", scope="fable")
        self.check("fable used %", h["used"], 27.0, 1e-9)

    def test_fail_loud(self):
        after = datetime(2026, 12, 29, 16, 0, 1, tzinfo=timezone.utc)
        fresh = copy.deepcopy(SNAP)
        fresh[0]["fetched_at"] = "2026-12-29T16:00:01Z"
        with self.assertRaisesRegex(ValueError, "outside window"):
            pace.headroom(fresh, after)
        with self.assertRaisesRegex(ValueError, "stale"):
            pace.headroom(SNAP, datetime(2026, 12, 28, 22, 40, 0, tzinfo=timezone.utc))
        with self.assertRaisesRegex(ValueError, "claude"):
            pace.headroom(SNAP[1:], NOW)
        locked = copy.deepcopy(SNAP)
        locked[0]["windows"][0]["locked_reason"] = "limit"
        with self.assertRaisesRegex(ValueError, "locked"):
            pace.headroom(locked, NOW)
        bad = copy.deepcopy(SNAP)
        bad[0]["windows"][0]["used"] = float("nan")
        with self.assertRaisesRegex(ValueError, "used"):
            pace.headroom(bad, NOW)

    def test_decide(self):
        self.assertEqual(pace.decide(9.43, 3.0), "GO")
        self.assertEqual(pace.decide(3.0, 3.0), "GO")
        self.assertEqual(pace.decide(2.99, 3.0), "HOLD")
        self.assertEqual(pace.decide(-0.1, 0.0), "HOLD")


if __name__ == "__main__":
    unittest.main(verbosity=1)
