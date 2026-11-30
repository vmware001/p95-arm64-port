#!/usr/bin/env python3
"""Compatibility entry point for append-only APN result reconciliation."""
from result_spool import prepare


if __name__ == "__main__":
    print("pending=%d" % prepare())
