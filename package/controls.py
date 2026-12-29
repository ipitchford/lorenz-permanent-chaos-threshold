"""Damaged records that must be rejected, each for the reason named.

A value printed in a record is moved just past the bound that the paper uses, or a line is removed,
repeated or exchanged. The digest of the output is then recomputed, so that the tests of the
contents are reached and not only the test of the digest.
"""
import re

import checks as C

# record, bound that must fail, pattern whose first group is replaced, new text
VALUES = [
    ("crisis18", "expansion", r"^y \[-6\.05.* expansion \[([^,]+),", "1.0102"),
    ("crisis18", "expansion", r"^y \[3,.* expansion \[([^,]+),", "1.0101999"),
    # The table for r = 24.0578: the expansion stored for a middle band lowered below the bound used there.
    ("crisis18", "expansion", r"^y \[-0\.9,.* expansion \[([^,]+),", "1.02"),
    ("crisis18", "expansion", r"^y \[-2,.* expansion \[([^,]+),", "1.587"),
    ("crisis18", "tree of the exit face", r"^exit calls (\d+)", "1"),
    ("crisis18", "offset", r"^y \[-2,.* offset \[[^,]+,([^\]]+)\]", "0.00147"),
    ("crisis18", "slope margin", r"^y \[-6\.05.* lower_margin (\S+)", "0.0019"),
    ("crisis18", "gap at the end", r"gap \(coarse\) \[([^,]+),", "-0.0001"),
    ("crisis18", "refined gap", r"^refined gap \[([^,]+),", "-1e-12"),
    ("crisis18", "derivative of the gap", r"^displacement derivative \[[^,]+,([^\]]+)\]", "-1.3"),
    ("crisis18", "side of the stable curve", r"^side 1 y \[4\.791,4\.791\] s,u \[[^\]]+\] \[[^,]+,([^\]]+)\]", "-0.0003"),
    ("crisis18", "A at entry", r"^A \[([^,]+),[^\]]+\] B/A", "77.9"),
    ("crisis18", "exit derivative", r"^exit calls .* derivative \[([^,]+),", "0.303"),
    ("crisis18", "relative error", r"relative error \[[^,]+,([^\]]+)\]", "1.0001"),
    ("crisis18", "band", r"^y \[(-0\.7714)", "-0.77"),
    ("ends_000_001", "gap of the tip", r"^cap 0 1 tip \[[^,]+,([^\]]+)\]", "-9e-6"),
    ("ends_682_683", "short jump", r" jump \[([^,]+),", "1.79"),
    ("ends_682_683", "position of the cut", r" cut \[([^,]+),", "-0.001"),
    ("sharp", "gap", r"^D \[([^,]+),", "0.00016"),
    ("sharp", "derivative at the tip", r" derivative \[([^,]+),", "0.34"),
    ("growth12", "growth in a band", r"^regular \[-0\.9.* bound (\S+)", "73609"),
    ("growth12", "curvature", r"^curvature (\S+)", "1.0"),
    ("second_cycle", "L total", r"^L total \[([^,]+),", "1.02"),
    ("second_cycle", "L total", r"^L total \[[^,]+,([^\]]+)\]", "1.0310"),
    ("second_cycle", "gs", r"^gs \[([^,]+),", "-0.5"),
    ("second_cycle", "upper g_r", r"^upper g_r \[[^,]+,([^\]]+)\]", "2.61"),
    ("second_cycle", "tangent", r"^tangent \[[^,]+,([^\]]+)\]", "0.0014"),
    ("second_cycle", "U positive face", r"^U positive face \[([^,]+),", "0.0004"),
    ("second_cycle", "S", r"^S \[([^,]+),", "-0.0000112"),
    ("second_cycle", "residual at the centre", r"^ S0\[([^,]+),", "-3.2e-8"),
    ("second_cycle", "tree of a cover", r"^accepted (\d+)", "7"),
    ("second_gap", "tip offset", r"^tip offset \[([^,]+),", "-0.0016"),
    ("second_gap", "q_x", r"^q_x \[([^,]+),", "2.7436"),
    ("second_gap", "tree of a cover", r"^accepted (\d+)", "63"),
    ("second_caps", "H at low edge", r"^H at low edge \[[^,]+,([^\]]+)\]", "0.0001"),
    ("second_caps", "tree of a cover", r"^accepted (\d+)", "0"),
    ("second_local", "du", r"^du \[([^,]+),", "2.9"),
    ("second_local", "high u", r"^high u \[([^,]+),", "0.034"),
    ("second_local", "z", r"^z \[([^,]+),", "8.39"),
    ("second_sink", "E-slack", r"^E-slack \[([^,]+),", "-1e-9"),
    ("second_sink", "tree of a cover", r"^accepted (\d+)", "9204"),
    ("second_exit", "tree of a cover", r"^outside (\d+)", "99999"),
    ("second_inequalities", "C ratio damping", r"^C ratio damping (\S+)", "-5.0"),
    ("second_range_inequalities", "A growth", r"^A growth +(\S+)", "-3"),
    ("second_gap", "sign of the gap", r"^ r\[24\.0578.* D\[([^,]+),", "-0.0001"),
    ("second_exit", "D_y", r"^D_y \[([^,]+),", "0.305"),
    ("second_range_ends", "entry A", r"^A (\S+)", "57.05"),
    ("second_range_ends", "entry du", r"^du \S+ (\S+)", "3.6"),
    ("second_range_ends", "tips A1_F_minus_U", r"^A1_F_minus_U \S+ (\S+)", "-1e-5"),
    ("second_range_ends", "tree of a block", r"^cells (\d+)", "7"),
    ("second_range_controls", "overshoot", r"untrimmed overshoot\[([^,]+),", "0.009"),
    ("second_tight", "sign", r"signed lower \[([^ ]+) ", "-1e-15"),
    ("second_tight", "gap at 24.057900388010", r"\A(?:.*\n){5}k \[[^\]]+\] D endpoints \[([^ ]+) ", "1.0e-12"),
]

FULL_ONLY = [
    ("cover_000_020", "A at entry", r"A B C \[([^,]+),", "55.9"),
    ("cover_000_020", "exit derivative", r"^band 2 .* d \[([^,]+),", "0.24"),
    ("cover_000_020", "gap between bands", r"^band 0 \[(-4),", "-3.99"),
    ("cover_020_060", "expansion", r"^band 0 .* d \[([^,]+),", "1.0009"),
    ("cover_663_683", "parameter block", r"^SLAB 663 683 \[([^,]+),", "24.7220"),
    ("second_range_regular", "regular expansion", r"^expansion (\S+)", "1.0"),
    ("second_range_regular", "regular offset", r"^offset (\S+)", "-0.004"),
    ("second_range_regular", "parameter block", r"^block regular 0 -1 (\S+)", "24.0580000001"),
    ("second_range_face", "face expansion", r"^expansion (\S+)", "0.27"),
    ("second_regular", "tree of a cover", r"^accepted (\d+)", "454"),
    ("second_regular", "start_m", r"^start_m \[([^,]+),", "0.55"),
    ("second_regular", "x-y", r"^x-y \[([^,]+),", "-0.1"),
    ("cover_260_300", "tree of a band", r"^band 2 .*calls (\d+)", "1"),
    ("second_regular", "D_y", r"^D_y \[([^,]+),", "1.0149"),
]


def rejected(why, f, *a):
    try:
        f(*a)
    except C.Rejected as e:
        C.need(why in str(e), f"control '{why}' failed for another reason: {e}")
        return 1
    raise C.Rejected("accepted a damaged record: " + why)


def reseal(text, body):
    head = text[:text.index("# output ")]
    return f"{head}# output {C.digest(body.encode())}\n{body}"


def run(folder, names):
    def text(name):
        return (folder / (name + ".txt")).read_text(encoding="utf-8")

    def full(name, t):
        C.checker(name)(C.read_record(t, name))

    n = 0
    for name, why, pattern, new in VALUES + [c for c in FULL_ONLY if c[0] in names]:
        t = text(name)
        body = t.split("\n", 6)[6]
        m = re.search(pattern, body, re.M)
        C.need(m, "control pattern not found: " + pattern)
        n += rejected(why, full, name, reseal(t, body[:m.start(1)] + new + body[m.end(1):]))

    # Lines removed, repeated, exchanged or added.
    t = text("crisis18")
    body = t.split("\n", 6)[6]
    lines = body.split("\n")
    k = next(i for i, x in enumerate(lines) if x.startswith("y [-4"))
    for change in (lines[:k] + lines[k + 1:], lines[:k] + [lines[k]] + lines[k:],
                   lines[:k] + [lines[k + 1], lines[k]] + lines[k + 2:]):
        n += rejected("", full, "crisis18", reseal(t, "\n".join(change)))
    n += rejected("additional line", full, "crisis18", reseal(t, body + "completed CPU 1\n"))
    n += rejected("ends early", full, "crisis18", reseal(t, "\n".join(lines[:-2]) + "\n"))

    # The same for records of other forms: a line of the middle removed, repeated or exchanged with the next.
    for name in ("second_cycle", "second_gap", "second_caps", "second_local", "second_exit", "second_sink",
                 "second_inequalities", "second_range_inequalities", "second_range_ends", "second_tight", "sharp", "growth12"):
        t = text(name)
        lines = t.split("\n", 6)[6].split("\n")
        k = len(lines) // 2
        for change in (lines[:k] + lines[k + 1:], lines[:k + 1] + lines[k:],
                       lines[:k] + [lines[k + 1], lines[k]] + lines[k + 2:]):
            n += rejected("", full, name, reseal(t, "\n".join(change)))
    for name, body in (("scalars", "FAILED\n" + text("scalars").split("\n", 6)[6]), ("second_inequalities", "PASS\n")):
        n += rejected("", full, name, reseal(text(name), body))

    # The header.
    t = text("crisis18")
    n += rejected("output digest", full, "crisis18", t.replace("expansion [1", "expansion [2", 1))
    n += rejected("exit status", full, "crisis18", t.replace("# status 0", "# status 1", 1))
    n += rejected("other job", full, "crosscheck", t)
    n += rejected("other sources", full, "crisis18", re.sub(r"# sources [0-9a-f]{4}", "# sources 0000", t, count=1))
    n += rejected("program digest", full, "crisis18", re.sub(r"# program [0-9a-f]{64}", "# program " + "0" * 64, t, count=1))
    n += rejected("records missing", C.check_all, folder, list(names)[1:])
    return n
