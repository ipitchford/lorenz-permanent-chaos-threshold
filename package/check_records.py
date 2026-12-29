#!/usr/bin/env python3
"""Check the stored records in records/ against the bounds used in the paper. Nothing is recomputed."""
import sys

sys.dont_write_bytecode = True
import checks

if __name__ == "__main__":
    try:
        checks.check_plan()
        print(f"{checks.check_files()} files agree with SHA256SUMS")
        for k, v in checks.check_all(checks.ROOT / "records", list(checks.plan())).items():
            print(f"{v:8} boxes: {k}")
        print(f"ALL {len(checks.plan())} STORED RECORDS ACCEPTED. Nothing was recomputed.")
    except (checks.Rejected, OSError) as e:
        sys.exit(f"FAILED: {e}")
