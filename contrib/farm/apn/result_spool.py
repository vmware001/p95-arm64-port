#!/usr/bin/env python3
"""Stage append-only mprime results for restart-safe AutoPrimeNet submission."""
import json
import os
from collections import Counter

FARM = "/data/adb/mprime/farm1"
APN = "/data/adb/mprime/apn"
SOURCE = os.path.join(FARM, "results.json.txt")
CURSOR = os.path.join(APN, "results.cursor")
JOURNAL = os.path.join(APN, "results.pending.json")
SNAPSHOT = os.path.join(APN, "results.json.txt")
SENT = os.path.join(APN, "results_sent.txt")
ARCHIVE = os.path.join(FARM, "results.submitted.json.txt")
# AutoPrimeNet reads a Prime95-style worktodo file in its own workdir to decide
# whether a multi-curve ECM assignment still has curves queued (upstream PR #51).
WORKTODO_SOURCE = os.path.join(FARM, "worktodo.txt")
WORKTODO_VIEW = os.path.join(APN, "worktodo.txt")


def read_lines(path):
    try:
        with open(path, encoding="utf-8", errors="replace") as f:
            return [line.rstrip("\r\n") for line in f if line.strip()]
    except FileNotFoundError:
        return []


def sync_worktodo_view(source=None, view=None):
    """Publish mprime's queue for AutoPrimeNet's remaining-curve (d=) probe.

    mprime owns the farm queue, so AutoPrimeNet cannot read it directly: its
    parser logs the "[Worker #N]" section headers and blank lines as bad lines.
    Publish a filtered copy before each report run; mprime's file is only read.
    """
    source = WORKTODO_SOURCE if source is None else source
    view = WORKTODO_VIEW if view is None else view
    try:
        with open(source, encoding="utf-8", errors="replace") as f:
            lines = [line.rstrip("\r\n") for line in f]
    except FileNotFoundError:
        lines = []
    tmp = view + ".tmp"
    with open(tmp, "w", encoding="utf-8", newline="\n") as f:
        for line in lines:
            if line.strip() and not line.lstrip().startswith("["):
                f.write(line + "\n")
    os.replace(tmp, view)


def atomic_json(path, value):
    tmp = path + ".tmp"
    with open(tmp, "w", encoding="utf-8") as f:
        json.dump(value, f, ensure_ascii=True)
        f.write("\n")
        f.flush()
        os.fsync(f.fileno())
    os.replace(tmp, path)


def load_journal():
    try:
        with open(JOURNAL, encoding="utf-8") as f:
            return json.load(f)
    except FileNotFoundError:
        return None


def write_snapshot(lines):
    tmp = SNAPSHOT + ".tmp"
    with open(tmp, "w", encoding="utf-8", newline="\n") as f:
        for line in lines:
            f.write(line + "\n")
    os.replace(tmp, SNAPSHOT)


def stage():
    """Persist one complete-line byte range before advancing its cursor."""
    cursor = 0
    try:
        with open(CURSOR, encoding="ascii") as f:
            cursor = int(f.read().strip() or "0")
    except FileNotFoundError:
        pass
    if not os.path.exists(SOURCE):
        return None
    source_size = os.path.getsize(SOURCE)
    if source_size < cursor:
        raise RuntimeError("append-only results source shrank below its saved cursor")
    with open(SOURCE, "rb") as f:
        f.seek(cursor)
        payload = f.read()
    end = cursor + len(payload)
    if payload and not payload.endswith(b"\n"):
        cut = payload.rfind(b"\n") + 1
        payload = payload[:cut]
        end = cursor + cut
    lines = [line.decode("utf-8", "replace").rstrip("\r") for line in payload.splitlines() if line.strip()]
    if not lines:
        return None
    atomic_json(JOURNAL, {"offset": end, "lines": lines, "baseline": read_lines(SENT)})
    return load_journal()


def prepare():
    """Fold ledger-confirmed lines into the journal, then publish a retry snapshot."""
    sync_worktodo_view()
    journal = load_journal()
    if journal is None:
        journal = stage()
        if journal is None:
            write_snapshot([])
            return 0

    current_sent = Counter(read_lines(SENT))
    baseline = Counter(journal["baseline"])
    newly_sent = current_sent - baseline
    handled, remaining = [], []
    for line in journal["lines"]:
        # APN's own deduplication is line-identity based: a historical exact
        # duplicate is already terminal and will never be appended again.
        if line in baseline:
            handled.append(line)
        elif newly_sent[line]:
            handled.append(line)
            newly_sent[line] -= 1
        else:
            remaining.append(line)

    if handled:
        with open(ARCHIVE, "a", encoding="utf-8") as f:
            f.write("\n".join(handled) + "\n")

    journal["lines"] = remaining
    journal["baseline"] = read_lines(SENT)
    atomic_json(JOURNAL, journal)

    if not remaining:
        cursor_tmp = CURSOR + ".tmp"
        with open(cursor_tmp, "w", encoding="ascii") as f:
            f.write(str(journal["offset"]) + "\n")
            f.flush()
            os.fsync(f.fileno())
        os.replace(cursor_tmp, CURSOR)
        os.unlink(JOURNAL)
        write_snapshot([])
        return 0

    write_snapshot(remaining)
    return len(remaining)


if __name__ == "__main__":
    print("pending=%d" % prepare())
