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
            pace.headroom(SNAP, datetime(2026, 12, 29, 0, 14, 46, tzinfo=timezone.utc))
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

    def test_old_snapshot_is_penalised(self):
        # A snapshot 30 min old is still evidence, but the unseen burn is assumed
        # to be the worst case, DRIFT_PTS_PER_H, so the gate errs towards HOLD.
        later = datetime(2026, 12, 28, 22, 44, 45, tzinfo=timezone.utc)
        h = pace.headroom(SNAP, later)
        self.check("drift pts/h", pace.DRIFT_PTS_PER_H, 4.0, 0.0)
        self.check("used % with 30 min drift", h["used"], 80.0 + 4.0 * 0.5, 1e-9)
        self.check("pace % at later time", h["pace"], 100 * 542685 / 604800, 1e-9)
        self.check("age s", h["age_s"], 1800.0, 1e-9)

    def test_decide(self):
        self.assertEqual(pace.decide(9.43, 3.0), "GO")
        self.assertEqual(pace.decide(3.0, 3.0), "GO")
        self.assertEqual(pace.decide(2.99, 3.0), "HOLD")
        self.assertEqual(pace.decide(-0.1, 0.0), "HOLD")


class Snapshot(unittest.TestCase):
    """read_snapshot: one live poll per TTL, back off after a failure, and fall
    back to the last good answer (the vendor endpoint returned HTTP 429 on
    2026-12-28T23:45Z after polls every 150 s)."""

    def setUp(self):
        import tempfile
        self.dir = tempfile.TemporaryDirectory()
        self.cache = Path(self.dir.name) / "pace-v2.json"
        self.calls = 0

    def tearDown(self):
        self.dir.cleanup()

    def good(self):
        self.calls += 1
        return copy.deepcopy(SNAP)

    def bad(self):
        self.calls += 1
        raise ValueError("quota CLI returned no claude block")

    def at(self, seconds):
        from datetime import timedelta
        return NOW + timedelta(seconds=seconds)

    def test_poll_then_cache(self):
        a = pace.read_snapshot(self.at(0), poll=self.good, cache=self.cache)
        b = pace.read_snapshot(self.at(pace.TTL_S - 1), poll=self.good, cache=self.cache)
        print(f"polls within one TTL: expected 1, computed {self.calls}")
        self.assertEqual(self.calls, 1)
        self.assertEqual(a[0]["fetched_at"], b[0]["fetched_at"])
        pace.read_snapshot(self.at(pace.TTL_S + 1), poll=self.good, cache=self.cache)
        self.assertEqual(self.calls, 2)

    def test_failure_falls_back_and_backs_off(self):
        pace.read_snapshot(self.at(0), poll=self.good, cache=self.cache)
        got = pace.read_snapshot(self.at(pace.TTL_S + 1), poll=self.bad, cache=self.cache)
        self.assertEqual(got[0]["fetched_at"], SNAP[0]["fetched_at"])
        self.assertEqual(self.calls, 2)
        # inside the failure backoff nobody polls again
        pace.read_snapshot(self.at(pace.TTL_S + pace.FAIL_BACKOFF_S - 1), poll=self.bad, cache=self.cache)
        print(f"polls during backoff: expected 2, computed {self.calls}")
        self.assertEqual(self.calls, 2)
        pace.read_snapshot(self.at(pace.TTL_S + pace.FAIL_BACKOFF_S + 2), poll=self.good, cache=self.cache)
        self.assertEqual(self.calls, 3)

    def test_no_evidence_raises(self):
        with self.assertRaisesRegex(ValueError, "no claude block"):
            pace.read_snapshot(self.at(0), poll=self.bad, cache=self.cache)
        with self.assertRaisesRegex(ValueError, "no good snapshot"):
            pace.read_snapshot(self.at(5), poll=self.bad, cache=self.cache)
        self.assertEqual(self.calls, 1)

    def test_sanitise_rejects_missing_vendor(self):
        with self.assertRaisesRegex(ValueError, "no claude block"):
            pace._sanitise(SNAP[1:])


if __name__ == "__main__":
    unittest.main(verbosity=1)
