#!/usr/bin/env python3
"""Claude weekly pace gate for every agent working in this repo.

headroom (percentage points) = elapsed share of the weekly window - used share.
The owner's rule: never go over pace. Positive headroom is "behind pace" (good).

  pace.py status                      one line, exit 0
  pace.py gate --floor F              block until headroom >= F; exit 0 GO, 3 HOLD
  pace.py watch --floor F --log FILE  log every interval; exit 4 when headroom < F

Polls of the `quota` CLI are shared through a cache file so that many agents
cost one poll per TTL, with a longer backoff after a failed poll: the vendor
endpoint answers HTTP 429 when polled every 150 s (seen 2026-12-28T23:45Z).
Between polls the last good answer stands, with the unseen burn assumed to be
DRIFT_PTS_PER_H, so an old answer errs towards HOLD. Only sanitised window data
is cached. Any unreadable, stale, locked or out-of-window answer is an error,
and an error is a HOLD.
"""
import argparse
import json
import math
import os
import subprocess
import sys
import time
from datetime import datetime, timezone
from pathlib import Path

CACHE = Path.home() / ".cache" / "neutronstars" / "pace-v2.json"
TTL_S = 300            # at most one live poll per five minutes across all agents
FAIL_BACKOFF_S = 900   # after a failed poll nobody polls for fifteen minutes
STALE_S = 7200         # a snapshot older than this is not evidence
DRIFT_PTS_PER_H = 4.0  # assumed burn since the snapshot; measured 1.3 to 2.5 on 2026-12-28


def _ts(value):
    return datetime.fromisoformat(value.replace("Z", "+00:00")).astimezone(timezone.utc)


def headroom(snapshot, now, kind="weekly", scope=None):
    """Used, pace and headroom in percentage points for one Claude window."""
    claude = [v for v in snapshot if v.get("vendor") == "claude"]
    if len(claude) != 1:
        raise ValueError(f"expected one claude vendor block, found {len(claude)}")
    block = claude[0]
    wins = [w for w in block.get("windows", [])
            if w["kind"].get("kind") == kind and w["kind"].get("scope") == scope]
    if len(wins) != 1:
        raise ValueError(f"expected one claude window kind={kind} scope={scope}, found {len(wins)}")
    w = wins[0]
    if w.get("locked_reason"):
        raise ValueError(f"window locked: {w['locked_reason']}")
    age = (now - _ts(block["fetched_at"])).total_seconds()
    if not -60 <= age <= STALE_S:
        raise ValueError(f"stale snapshot: fetched_at {block['fetched_at']} is {age:.0f} s from now")
    drift = DRIFT_PTS_PER_H * max(age, 0.0) / 3600.0
    start, end = _ts(w["started_at"]), _ts(w["resets_at"])
    if not start < end or not start <= now <= end:
        raise ValueError(f"now {now.isoformat()} outside window {start.isoformat()} .. {end.isoformat()}")
    used = 100.0 * float(w["used"])
    if kind == "weekly":  # the unrounded figure, when the vendor reports one, if it is worse
        for lim in (block.get("raw") or {}).get("limits") or []:
            if lim.get("kind") == "weekly_all" and lim.get("percent_precise") is not None:
                used = max(used, float(lim["percent_precise"]))
    if not (math.isfinite(used) and 0.0 <= used <= 200.0):
        raise ValueError(f"used share not a sane percentage: {used!r}")
    used += drift
    pace = 100.0 * (now - start).total_seconds() / (end - start).total_seconds()
    return {"used": used, "pace": pace, "headroom": pace - used, "resets_at": w["resets_at"],
            "age_s": age}


def decide(headroom_pts, floor):
    return "GO" if headroom_pts >= floor else "HOLD"


def _sanitise(snapshot):
    out = []
    for v in snapshot:
        if v.get("vendor") != "claude":
            continue
        limits = [{"kind": l.get("kind"), "percent_precise": l.get("percent_precise")}
                  for l in (v.get("raw") or {}).get("limits") or []]
        out.append({"vendor": "claude", "fetched_at": v["fetched_at"], "raw": {"limits": limits},
                    "windows": [{k: w.get(k) for k in
                                 ("vendor", "kind", "used", "started_at", "resets_at", "locked_reason")}
                                for w in v.get("windows", [])]})
    if not out or not out[0]["windows"]:
        raise ValueError("quota CLI returned no claude block (rate limited?)")
    return out


def _poll_cli():
    proc = subprocess.run(["quota", "--json"], capture_output=True, text=True, timeout=30)
    if proc.returncode != 0:
        raise ValueError(f"quota CLI exit {proc.returncode}")
    return json.loads(proc.stdout)


def read_snapshot(now, poll=_poll_cli, cache=CACHE):
    """The last good sanitised snapshot, polling live at most once per TTL_S
    (FAIL_BACKOFF_S after a failure). State: attempted_at, failed, snapshot."""
    try:
        state = json.loads(Path(cache).read_text())
        since = (now - _ts(state["attempted_at"])).total_seconds()
        good = state.get("snapshot")
        wait = FAIL_BACKOFF_S if state.get("failed") else TTL_S
    except (OSError, ValueError, KeyError, TypeError):
        since, good, wait = math.inf, None, 0.0
    if 0 <= since < wait:
        if good is None:
            raise ValueError(f"no good snapshot, and the last poll failed {since:.0f} s ago")
        return good

    def store(snapshot, failed):
        Path(cache).parent.mkdir(parents=True, exist_ok=True)
        tmp = Path(cache).with_suffix(f".{os.getpid()}.tmp")
        tmp.write_text(json.dumps({"attempted_at": now.isoformat(), "failed": failed,
                                   "snapshot": snapshot}))
        os.replace(tmp, cache)

    store(good, True)  # claim the attempt before polling so concurrent callers wait
    try:
        snap = _sanitise(poll())
    except (ValueError, OSError, subprocess.SubprocessError, KeyError):
        if good is None:
            raise
        return good
    store(snap, False)
    return snap


def _line(now):
    snap = read_snapshot(now)
    w = headroom(snap, now)
    f = headroom(snap, now, kind="weekly_model", scope="fable")
    text = (f"{now.strftime('%Y-%m-%dT%H:%M:%SZ')} claude-weekly used {w['used']:.1f}% "
            f"pace {w['pace']:.2f}% headroom {w['headroom']:+.2f} pts | "
            f"fable used {f['used']:.1f}% headroom {f['headroom']:+.2f} pts | "
            f"snapshot age {w['age_s']:.0f} s | resets {w['resets_at']}")
    return w["headroom"], text


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    sub.add_parser("status")
    g = sub.add_parser("gate")
    g.add_argument("--floor", type=float, required=True)
    g.add_argument("--max-wait", type=float, default=540.0)
    w = sub.add_parser("watch")
    w.add_argument("--floor", type=float, required=True)
    w.add_argument("--log", required=True)
    w.add_argument("--interval", type=float, default=150.0)
    w.add_argument("--checkpoint", type=float, default=0.0, help="exit 0 after this many seconds")
    a = ap.parse_args(argv)
    t0 = time.monotonic()
    while True:
        now = datetime.now(timezone.utc)
        try:
            pts, text = _line(now)
            verdict = decide(pts, getattr(a, "floor", -math.inf))
        except (ValueError, OSError, subprocess.SubprocessError, KeyError) as exc:
            pts, text, verdict = None, f"{now.isoformat()} PACE READ FAILED: {exc}", "HOLD"
        if a.cmd == "status":
            print(text)
            return 0 if pts is not None else 2
        elapsed = time.monotonic() - t0
        if a.cmd == "gate":
            if verdict == "GO":
                print(f"GO   floor {a.floor:+.2f} | {text}")
                return 0
            if elapsed + 60 > a.max_wait:
                print(f"HOLD floor {a.floor:+.2f} | {text}\nDo not start new work. Run the gate again.")
                return 3
            time.sleep(60)
            continue
        with open(a.log, "a") as fh:
            fh.write(f"{verdict} {text}\n")
        if verdict == "HOLD":
            print(f"TRIP floor {a.floor:+.2f} | {text}")
            return 4
        if a.checkpoint and elapsed >= a.checkpoint:
            print(f"CHECKPOINT | {text}")
            return 0
        time.sleep(a.interval)


if __name__ == "__main__":
    sys.exit(main())
