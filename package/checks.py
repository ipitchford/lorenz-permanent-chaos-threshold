"""List of computations, exact forms of their records, and the bounds used in the paper.

Printed numbers have at least 15 significant digits (13 in a few lines of the second program).
A bound is accepted only if it still holds after the printed number has been moved by one unit
in the 13th digit in the unfavourable direction. All comparisons are made in exact fractions.
"""
import hashlib
import re
from fractions import Fraction as F
from pathlib import Path

ROOT = Path(__file__).resolve().parent
SRC = ROOT / "src"


class Rejected(ValueError):
    pass


def need(ok, why):
    if not ok:
        raise Rejected(why)


def digest(blob):
    return hashlib.sha256(blob).hexdigest()


# ---------------------------------------------------------------- computations

# program: (source, flags)
PROGRAMS = {
    "crisis18": ("crisis/run.cpp", []),
    "crisis20": ("crisis/run.cpp", ["-DRECHECK"]),
    "crosscheck": ("crisis/crosscheck.cpp", []),
    "cover": ("range/main.cpp", []),
    "ends": ("range/ends.cpp", ["-DRECHECK"]),
    "compare": ("range/compare.cpp", []),
    "beyond": ("range/beyond.cpp", ["-DRECHECK"]),
    "sharp": ("finite/sharp.cpp", ["-DRECHECK"]),
    "growth12": ("finite/tight.cpp", []),
    "growth20": ("finite/tight.cpp", ["-DRECHECK"]),
}
SECOND = ["cycle", "gap", "caps", "local", "join", "controls", "exit", "sink", "regular"]
for _s in SECOND:
    PROGRAMS["second_" + _s] = (f"second/{_s}.cpp", [])
for _s in ("sweep", "ends", "controls"):
    PROGRAMS["second_range_" + _s] = (f"second/range/{_s}.cpp", [])

BLOCKS = [(0, 20)] + [(i, min(i + 40, 663)) for i in range(20, 663, 40)] + [(663, 683)]


def plan():
    """name of the record: (program or python file, arguments)"""
    jobs = {"scalars": ("scalars.py", []), "second_inputs": ("second/inputs.py", []),
            "second_inequalities": ("second/inequalities.py", []), "second_tight": ("second/tight.py", []),
            "second_range_inequalities": ("second/range/inequalities.py", []),
            "second_range_ends": ("second_range_ends", []), "second_range_controls": ("second_range_controls", [])}
    for part in ("face", "regular"):
        jobs["second_range_" + part] = ("second_range_sweep", [part])
    for p in ("crisis18", "crisis20", "crosscheck", "compare", "beyond", "sharp", "growth12", "growth20"):
        jobs[p] = (p, [])
    for i, j in BLOCKS:
        jobs[f"cover_{i:03}_{j:03}"] = ("cover", [i, j, j - i])
    for i, j in [(0, 1), (1, 682), (682, 683)]:
        jobs[f"ends_{i:03}_{j:03}"] = ("ends", [i, j])
    for s in SECOND:
        jobs["second_" + s] = ("second_" + s, [])
    return jobs


QUICK = ["scalars", "second_inputs", "second_inequalities", "second_tight", "crisis18", "crosscheck", "compare",
         "beyond", "sharp", "growth12", "ends_000_001", "ends_682_683", "second_range_inequalities", "second_range_ends", "second_range_controls"] + \
        ["second_" + s for s in SECOND if s != "regular"]


def sources_digest():
    """One digest for all source files together, with their names."""
    text = "".join(f"{digest(f.read_bytes())}  {f.relative_to(SRC).as_posix()}\n"
                   for f in sorted(SRC.rglob("*")) if f.is_file() and "__pycache__" not in f.parts)
    return digest(text.encode())


def check_files():
    """Every file agrees with SHA256SUMS and no file is missing from it."""
    listed = {}
    for line in (ROOT / "SHA256SUMS").read_text(encoding="utf-8").splitlines():
        m = re.fullmatch(r"([0-9a-f]{64})  (\S+)", line)
        need(m and m[2] not in listed, "SHA256SUMS: bad line")
        listed[m[2]] = m[1]
    skip = {"work", ".git", "__pycache__"}
    present = {f.relative_to(ROOT).as_posix() for f in ROOT.rglob("*")
               if f.is_file() and not skip & set(f.relative_to(ROOT).parts) and f.name not in ("SHA256SUMS", ".DS_Store")}
    need(present == set(listed), f"files differ from SHA256SUMS: {sorted(present ^ set(listed))[:5]}")
    for name, d in listed.items():
        need(digest((ROOT / name).read_bytes()) == d, "digest differs: " + name)
    return len(listed)


# ---------------------------------------------------------------- records

def write_record(path, name, program, args, exe, status, body):
    head = [("job", name), ("command", " ".join([program, *map(str, args)])), ("sources", sources_digest()),
            ("program", exe), ("status", status), ("output", digest(body.encode()))]
    with open(path, "x", encoding="utf-8", newline="\n") as f:
        f.write("".join(f"# {k} {v}\n" for k, v in head) + body)


def read_record(text, name, exe=None):
    program, args = plan()[name]
    lines = text.split("\n", 6)
    need(len(lines) == 7, name + ": header incomplete")
    head = {}
    for key, line in zip(("job", "command", "sources", "program", "status", "output"), lines):
        need(line.startswith(f"# {key} "), f"{name}: header line {key}")
        head[key] = line[len(key) + 3:]
    body = lines[6]
    need(head["job"] == name, name + ": other job")
    need(head["command"] == " ".join([program, *map(str, args)]), name + ": other command")
    need(head["sources"] == sources_digest(), name + ": other sources")
    need(re.fullmatch("[0-9a-f]{64}", head["program"]) and set(head["program"]) != {"0"}, name + ": program digest")
    need(exe is None or head["program"] == exe, name + ": other program")
    need(head["status"] == "0", name + ": exit status")
    need(head["output"] == digest(body.encode()), name + ": output digest")
    need(body.endswith("\n"), name + ": last line incomplete")
    return body[:-1].split("\n")


# ---------------------------------------------------------------- reading lines

NUM = r"[-+]?\d+(?:\.\d*)?(?:e[-+]?\d{1,3})?"
IV = rf"\[({NUM}),\s?({NUM})\]"


def read(line, form):
    """Match a whole line. {i} interval, {v} four intervals each followed by a blank, {n} number, {k} integer."""
    out = re.escape(form)
    marks = re.findall(r"\\\{([ivnk])\\\}", out)
    out = out.replace(r"\{v\}", (IV + " ") * 4).replace(r"\{i\}", IV)
    out = out.replace(r"\{n\}", f"({NUM})").replace(r"\{k\}", r"(\d+)")
    m = re.fullmatch(out, line)
    need(m, f"line has another form: {line[:90]!r}, expected {form[:60]!r}")
    g = [F(x) for x in m.groups()]
    values = []
    for k in marks:
        if k in "nk":
            values.append(g.pop(0))
        else:
            for _ in range(4 if k == "v" else 1):
                a, b = g.pop(0), g.pop(0)
                need(a <= b, "interval reversed: " + line[:90])
                values.append((a, b))
    return values


def lo(x):
    return x[0] - abs(x[0]) / 10**12


def hi(x):
    return x[1] + abs(x[1]) / 10**12


def inside(x, a, b, what):
    need(F(a) < lo(x) and hi(x) < F(b), f"{what}: outside ({a}, {b})")


def below(x, b, what):
    need(max(-lo(x), hi(x)) < F(b), f"{what}: magnitude not below {b}")


def above(x, a, what):
    need(lo(x) > F(a), f"{what}: not above {a}")


def under(x, b, what):
    need(hi(x) < F(b), f"{what}: not below {b}")


def near(x, y):
    return abs(x - F(y)) <= F(1, 10**12)


def spans(x, a, b, what):
    need(near(x[0], a) and near(x[1], b), f"{what}: covers another range")


# ---------------------------------------------------------------- the first program

BANDS = ["-6.05", "-4", "-2", "-1", "-0.9", "-0.8313", "-0.7714", "-0.7", "0", "3", "4.795"]
BANDS = [(a, b) for a, b in zip(BANDS, BANDS[1:]) if a != "-0.8313"]


# The table of the paper for r = 24.0578: lower bound of the expansion, and G. The expansion is read from the
# records of crisis/run.cpp, G from those of finite/tight.cpp. Both programs enforce the same numbers.
ROWS = [("1.038", 265), ("1.071", 1140), ("1.588", 11752), ("4.097", 24619), ("6.116", 73609),
        ("6.025", 73723), ("1.958", 23146), ("1.074", 1845), ("1.010", 179)]


def crisis(degree):
    def check(lines):
        it = iter(lines)

        def nxt(form):
            line = next(it, None)
            need(line is not None, "record ends early")
            return read(line, form)

        need(nxt("Taylor degree {k}") == [degree], "degree")
        (R,) = nxt("R {i}")
        need(R[0] <= F("24.0578") and R[1] >= F("24.0580"), "parameter range")
        t, *_ = nxt("p-period {i} box {v}")
        inside(t, "0.67714", "0.67720", "period")
        S, U, _, _ = nxt("DS {v}")
        inside(S, "-0.00118", "0.00137", "S_s")
        below(U, "0.000848", "U_s")
        S, U, _, _ = nxt("DU {v}")
        inside(S, "-0.00261", "0.00214", "S_u")
        inside(U, "1.02774", "1.03093", "U_u")
        S, U, _, _ = nxt("DR {v}")
        inside(S, "0.07728", "0.08800", "S_r")
        inside(U, "-0.07047", "-0.06261", "U_r")
        S, U, _, _ = nxt("center {v}")
        below(S, "3.1e-8", "S at the centre")
        below(U, "3.1e-8", "U at the centre")
        S, U, L = nxt("S range {i} U other terms {i} expansion {i}")
        below(S, "0.0000111", "S")
        below(U, "0.0000124", "other terms of U")
        inside(L, "1.02774", "1.03093", "normal factor")
        m, g = nxt("transform slopes {i} speed {i}")
        below(m, "0.001", "new slope")
        inside(g, "1.9", "2.6", "new parameter slope")
        x, y, _, _, m, L = nxt("p enclosure {v} eigenvalues {i} {i}")
        inside(x, "6.10821", "6.10857", "x of the cycle")
        inside(y, "4.79236", "4.79293", "y of the cycle")
        below(m, "0.00137", "tangent multiplier")
        x, y, _, _ = nxt("q {v}")
        inside(x, "2.7437", "2.7443", "x of q")
        inside(y, "6.04797", "6.04816", "y of q")
        nxt("q_r {v}")
        S, U, _, _ = nxt("A {v}")
        below(S, "0.000497", "s of A")
        below(U, "0.000056", "u of A")
        nxt("A_r {v}")
        (D,) = nxt("displacement derivative {i}")
        inside(D, "-2.053", "-1.348", "derivative of the gap")
        for r, sign, fine in (("24.0578", 1, 0), ("24.0580", -1, 0), ("24.0579003875", 1, 1), ("24.0579003885", -1, 1)):
            v = nxt("r {i} q {v}")
            need(near(v[0][0], r) and near(v[0][1], r), "other parameter")
            v = nxt("Pq {v} gap (coarse) {i}")
            if not fine:
                inside(v[4], *(("0.0001334", "0.0002064") if sign > 0 else ("-0.0002068", "-0.0001338")), "gap at the end")
            else:
                (G,) = nxt("refined gap {i}")
                inside(G, *(("2.9e-10", "1.6e-9") if sign > 0 else ("-1.6e-9", "-2.9e-10")), "refined gap")
        (g,) = nxt("gamma {i}")
        inside(g, "3.9938255089", "3.9938255091", "gamma")
        S, U, L, m, T = nxt("wide S {i} U other {i} normal {i} m {i} radial dS {i}")
        below(S, "0.000099", "S in the wide chart")
        below(U, "0.000094", "other terms of U in the wide chart")
        inside(L, "1.019", "1.039", "normal factor in the wide chart")
        below(m, "0.01", "slope in the wide chart")
        below(T, "0.01", "tangent factor in the wide chart")
        G = F("0.00031")
        for side, a, b, sign in ((1, "4.791", "4.795", 0), (1, "4.791", "4.791", -1), (1, "4.795", "4.795", 1),
                                 (-1, "-6.05", "-6.046", 0), (-1, "-6.05", "-6.05", 1), (-1, "-6.046", "-6.046", -1)):
            n, y, S, U, q = nxt("side {n} y {i} s,u {i} {i} grad {i}")
            need(n == side, "other side")
            spans(y, a, b, "cap band")
            below(S, "0.00127" if side > 0 else "0.00053", "s in a cap band")
            below(U, "0.0048", "u in a cap band")
            above(q, "0.93", "gradient of a cap")
            need(sign == 0 or (lo(U) > G if sign > 0 else hi(U) < -G), "side of the stable curve")
        t, e, a, n, d = nxt("overlap {i} e {i} allowed {i} next {i} boundary {i}")
        inside(t, "0.00155", "0.00189", "overlap")
        below(e, "0.000051", "overlap error")
        above(a, "0.000087", "allowed error")
        under(n, "0.0057", "next u")
        c, l, d, e, t, _ = nxt("sink calls {k} leaves {k} relative drift {i} relative error {i} time {i} CPU {n}")
        need(c == 2 * l - 1, "tree of the corridor")
        inside(d, "0.002", "0.08", "relative drift")
        below(e, "1", "relative error")
        inside(t, "0.5", "0.9", "time in the corridor")
        nxt("entry 320 boxes")
        u, v, z = nxt("u {i} v {i} z {i}")
        below(u, "0.131", "u at entry")
        below(v, "0.028", "v at entry")
        inside(z, "8.4", "8.46", "z at entry")
        a, b = nxt("left {i} right {i}")
        under(a, "-0.035", "left edge")
        above(b, "0.035", "right edge")
        A, b, c = nxt("A {i} B/A {i} C/A {i}")
        inside(A, "78", "104", "A at entry")
        below(b, "0.16", "B/A")
        below(c, "0.04", "C/A")
        d, v, z = nxt("du {i} dv/du {i} dz/du {i}")
        inside(d, "3.55", "4.61", "du at entry")
        below(v, "0.2", "dv/du")
        below(z, "0.65", "dz/du")
        c, leaves, _, m, d, t, _ = nxt("exit calls {k} leaves {k} depth {k} slope {i} derivative {i} T {i} CPU {n}")
        need(leaves > 1000 and c % 2 == 1 and c >= 2 * leaves - 13, "tree of the exit face")
        inside(m, "0.56", "1.6", "exit slope")
        inside(d, "0.304", "0.462", "exit derivative")
        above(t, "0.57", "exit time")
        c, _, l, o, _ = nxt("exit boundary {k} + {k} leaves {k} offset {i} CPU {n}")
        need(c == 2 * l - 3, "tree of the exit boundary")
        below(o, "0.00145", "exit offset")
        n = 0
        for (a, b), (least, _) in zip(BANDS, ROWS):
            y, c, _, l, _, m, s, d, t, o, _ = nxt("y {i} calls {k} + {k} leaves {k} depth {k} slope {i} lower_margin {n} "
                                                  "expansion {i} T {i} offset {i} CPU {n}")
            spans(y, a, b, "band")
            need(c == 2 * l - 1, "tree of a band")
            need(s > F("0.002"), "slope margin")
            inside(m, "0.562", "1.598", "slope")
            above(d, max(F(least), F("1.0102")), "expansion")
            under(d, "36", "expansion")
            above(t, "0.5", "time")
            below(o, "0.00147", "offset")
            n += l
        nxt("peak RSS (system units) {k}")
        nxt("completed CPU {n}")
        need(next(it, None) is None, "additional line")
        return {"leaves": n + 320 + leaves}
    return check


def crosscheck(lines):
    need(lines == ["ordinary vs compound 72 points; ordinary vs normalized 54 points",
                   "negative controls: 1.021 fails at the upper end extension, omitting graph motion reverses the coarse "
                   "endpoint signs"], "crosscheck")
    return {}


# ---------------------------------------------------------------- the continuation

def cover(i0, j0):
    def check(lines):
        need(len(lines) == 14, "number of lines")
        i, j, r = read(lines[0], "SLAB {k} {k} {i}")
        need((i, j) == (i0, j0) and near(r[0], F(24058 + i0, 1000)) and near(r[1], F(24058 + j0, 1000)), "parameter block")
        d1 = F(j0, 1000) + F(1, 10000)
        k, prev, n = 1, None, 0
        for h in [1, 0, 0, 0, 0, 0, 0, 2, 3, 4, 5]:
            y, c, l, _, m, d, o, t, _ = read(lines[k], f"band {h} {{i}} calls {{k}} leaves {{k}} centers {{k}} m {{i}} "
                                             "d {i} off {i} T {i} CPU {n}")
            k += 1
            need(c >= 2 * l - 1 and l > 1000 if h == 2 else l > 0 and c == 2 * l - 1, "tree of a band")
            n += l
            if h == 1:
                spans(y, "-1.165", "-0.475", "entry band")
                u, v, z, A, b, c, x, p, q = read(lines[k], "u v z {i} {i} {i} A B C {i} {i} {i} du dv dz {i} {i} {i}")
                k += 1
                below(u, "1", "u at entry")
                below(v, "0.2289", "v at entry")
                inside(z, "8", "10.9", "z at entry")
                above(A, "56", "A at entry")
                below(b, "0.24", "B/A")
                below(c, "0.075", "C/A")
                inside(x, "1.5", "3.6", "du at entry")
                below(p, "0.25", "dv/du")
                below(q, "0.9", "dz/du")
            elif h == 0:
                if prev is None:
                    need(y[0] <= F("-6.07") - F("0.61") * d1 + F(1, 10**11), "lower end")
                else:
                    need(near(y[0], prev) or (near(prev, "-1.165") and near(y[0], "-0.475")), "gap between bands")
                prev = y[1]
                above(d, "1.001", "expansion")
                above(t, "0.5", "time")
                inside(m, "0.545", "2.4", "slope")
            else:
                spans(y, "10.9" if h == 5 else "0", "10.9", "exit face")
            if h == 2:
                above(d, "0.25", "exit derivative")
                inside(m, "0.545", "2.4", "exit slope")
                above(t, "0.5", "exit time")
            if h in (0, 3, 4, 5):
                below(o, "0.004", "offset")
        need(prev >= F("4.81") + F("0.75") * d1 - F(1, 10**11), "upper end")
        a, b, _, _ = read(lines[k], "COVER {k} {k} CPU {n} peakRSS {k}")
        need((a, b) == (i0, j0), "closing line")
        return {"leaves": n}
    return check


def ends(i0, j0):
    def check(lines):
        i, n = i0, 0
        need(len(lines) % 2 == 0, "number of lines")
        for a, b in zip(lines[::2], lines[1::2]):
            j = min(i + 40, j0)
            i1, j1, g, h, t, y, l1, l2, _ = read(a, "cap {k} {k} tip {i} upper {i} T {i} A {i} leaves {k} {k} CPU {n}")
            need((i1, j1) == (i, j), "parameter group")
            under(g, "-1e-5", "gap of the tip")
            under(h, "-1e-6", "return of the top line")
            under(t, "-6", "ordinate of the tip")
            above(y, "4", "ordinate of the image of the tip")
            i1, j1, e, c, s, w, l, _ = read(b, "TEST {k} {k} edge {i} cut {i} jump {i} away {i} leaves {k} CPU {n}")
            need((i1, j1) == (i, j), "parameter group")
            above(e, "0", "exit sense at the edges")
            above(c, "0", "position of the cut")
            above(s, "1.8", "short jump")
            above(w, "-0.75", "long jump")
            n += l + l2
            i = j
        need(i == j0, "parameter groups missing")
        return {"leaves": n}
    return check


def compare(lines):
    need(lines == ["intersections 144 wrong signs rejected 144"], "compare")
    return {}


def beyond(lines):
    need(len(lines) == 5, "number of lines")
    form = "r {i} Ty {i} Ay {i} return at A slope {i} d {i} exit vertex slope {i} out y {i}"
    want = [("24.741", "-6.4588", "5.15555", "0.5804", "1.0250", "1.6540", "-6.4893"),
            ("25", "-6.6140", "5.2960", "0.5764", "1.0283", "1.7098", "-6.6441"),
            ("26", "-7.2085", "5.8532", "0.5616", "1.0416", "1.9912", "-7.2367"),
            ("27", "-7.7898", "6.4337", "0.5475", "1.0557", "2.4572", "-7.8154"),
            ("28", "-8.3466", "7.0366", "0.5341", "1.0707", "3.4023", "-8.3680")]
    for row, line in zip(want, lines):
        v = read(line, form)
        need(near(v[0][0], row[0]) and near(v[0][1], row[0]), "parameter")
        for x, y in zip(v[1:], row[1:]):
            inside(x, F(y) - F("0.0001"), F(y) + F("0.0001"), "value beyond the range")
    need(hi(v[3]) < F("0.545") or lo(v[5]) > F("2.4"), "the cone does not fail at 28")
    return {}


# ---------------------------------------------------------------- the finite bound at r = 24.0578

def sharp(lines):
    need(len(lines) == 8, "number of lines")
    for i in range(4):
        n, s, u = read(lines[i], "p {k} {i} {i}")
        need(n == i, "order")
        below(s, "0.00075", "s")
        below(u, "0.00045", "u")
    inside(read(lines[4], "D {i}")[0], "0.0001629", "0.0001834", "gap")
    u, v, z = read(lines[5], "launch {i} {i} {i}")
    inside(u, "0.99874", "0.99876", "u of the launch")
    inside(v, "0", "0.0022", "v of the launch")
    inside(z, "0.08605", "0.08606", "z of the launch")
    m, d = read(lines[6], "tip area slope {i} derivative {i}")
    inside(m, "1.37", "1.67", "slope at the tip")
    inside(d, "0.344", "0.385", "derivative at the tip")
    inside(read(lines[7], "cap gradient {i}")[0], "1.214", "1.316", "cap gradient")
    return {}


def growth(lines):
    need(len(lines) == 12, "number of lines")
    form = ("leaves {k} calls {k} sup L,B {n} {n} sensitivity {n} Dmax {n} bound {n} cpu {n}")
    v = read(lines[0], "entry " + form)
    need(v[0] == 320 and v[1] == 0 and v[6] < 5260, "entry")
    v = read(lines[1], "face " + form)
    need(v[4] < F("0.37") and v[5] < F("0.5") and v[6] < 11121, "face")
    for (a, b), (_, g), line in zip(BANDS, ROWS, lines[2:11]):
        y, *v = read(line, "regular {i} " + form)
        spans(y, a, b, "band")
        need(v[1] == 2 * v[0] - 1, "tree of a band")
        need(v[4] < F("0.42") and v[5] < 36 and v[6] < g, "growth in a band")
    need(read(lines[11], "curvature {n} done")[0] < 1, "curvature")
    return {}


# ---------------------------------------------------------------- the second program

def within(x, a, b, what):
    """None: no bound on that side."""
    need(x[0] <= x[1], what + ": interval reversed")
    need((a is None or lo(x) > F(a)) and (b is None or hi(x) < F(b)), f"{what}: outside ({a}, {b})")


class Lines:
    """The lines of a record, read in order. Nothing may be left over."""

    def __init__(self, lines):
        self.rest = iter(lines)

    def next(self):
        line = next(self.rest, None)
        need(line is not None, "record ends early")
        return line

    def exactly(self, text):
        line = self.next()
        need(line == text, f"line {line[:60]!r} instead of {text!r}")

    def read(self, form):
        return read(self.next(), form)

    def end(self):
        self.exactly("PASS")
        need(next(self.rest, None) is None, "additional line")

    def stats(self, want, roots=1, outside=0):
        """Counts of a cover, then the hull of each quantity in alphabetical order, with its bounds."""
        n, tried, _ = self.read("accepted {k}/{k}, total CPU {n} seconds")
        need(n > 0 and tried == 2 * (n + outside) - roots, "tree of a cover")
        for key in sorted(want):
            line = self.next()
            m = re.fullmatch(rf"{re.escape(key)} \[({NUM}), ({NUM})\]", line)
            need(m, f"line {key!r} missing, found {line[:60]!r}")
            within((F(m[1]), F(m[2])), *want[key], key)
        return n


def box(b):
    return "-" + str(b), str(b)


def s_cycle(lines):
    it = Lines(lines)
    both = ("1.02774", "1.03093")
    wide_chart = ("1.019", "1.039")
    for residual, table, want in (
        ("3.1e-8", ((("-0.00118", "0.00137"), box("0.000848")), (("-0.00261", "0.00214"), both),
                    (("0.07728", "0.08800"), ("-0.07047", "-0.06261"))),
         {"time": ("0.67715", "0.67720"), "normal": both, "L total": both, "S": box("0.0000111"),
          "U positive face": ("0.00045", None), "U negative face": (None, "-0.00045"), "gs": box("0.001"),
          "tangent": box("0.00138"), "lower g_r": ("1.9", "2.6"), "upper g_r": ("1.9", "2.6"),
          "g0 abs bound": box("0.00000094"), "fixed U": box("0.00045"), "fixed x": ("6.10821", "6.10857"),
          "fixed y": ("4.79236", "4.79293")}),
        ("3.1e-8", ((box("0.0021"), box("0.0021")), (box("0.0094"), wide_chart), (("0.072", "0.093"), ("-0.076", "-0.057"))),
         {"time": ("0.6770", "0.6773"), "normal": wide_chart, "L total": wide_chart, "S": box("0.000099"),
          "U positive face": ("0.005", None), "U negative face": (None, "-0.005"), "gs": box("0.01"),
          "tangent": box("0.01")})):
        for x in it.read(" S0{i} U0{i}"):
            below(x, residual, "residual at the centre")
        for S, U in table:
            x, y = it.read(" S_j{i} U_j{i}")
            within(x, *S, "derivative of S")
            within(y, *U, "derivative of U")
        it.stats(want)
    it.end()
    return {}


def s_gap(lines):
    it = Lines(lines)
    n = it.stats({"D'": ("-2.053", "-1.348"), "q'_x": ("0.514", "0.516"), "q'_y": ("0.602", "0.603"),
                  "q_x": ("2.7437", "2.7443"), "q_y": ("6.04797", "6.04816"), "s": box("0.000497"),
                  "s'": ("0.080", "0.085"), "tip offset": box("0.0015"), "u": box("0.000056"),
                  "u'": ("0.547", "0.551")}, 64)
    need(n == 64, "parameter cells")
    for r, u, gap in (("24.0578", "-0.0000551", ("0.0001334", "0.0002064")), ("24.0579", "-0.000000215", ("-0.000002", "0.000002")),
                      ("24.058", "0.0000547", ("-0.0002068", "-0.0001338"))):
        v = it.read(" r{i} s{i} u{i} D{i}")
        need(near(v[0][0], r) and near(v[0][1], r), "parameter")
        within(v[1], "-0.000497", "-0.000479", "s of A")
        within(v[2], F(u) - F("1e-7"), F(u) + F("1e-7"), "u of A")
        within(v[3], *gap, "sign of the gap")
    it.end()
    return {}


def s_caps(lines):
    it = Lines(lines)
    for name, s, low, high in (("upper", "0.002", (None, 0), (0, None)), ("lower", "0.00053", (0, None), (None, 0))):
        it.exactly(name)
        it.stats({"H at low edge": low, "H at high edge": high, "s": box(s), "u": box("0.0048"),
                  "signed gradient": ("0.93", None)})
    it.end()
    return {}


def s_local(lines):
    it = Lines(lines)
    for rect, u, v, z in ((1, "0.131", "0.028", ("8.4", "8.46")), (0, "0.91", "0.17", ("8", "8.5"))):
        it.exactly(f"entrance rect={rect}")
        it.stats({"A": (78, None), "B/A": box("0.16"), "C/A": box("0.04"), "b": box("0.20"), "c": box("0.65"),
                  "du": (3, None), "high u": ("0.035", None), "low u": (None, "-0.035"), "speed": (10, 100),
                  "u": box(u), "v": box(v), "z": z})
    it.end()
    return {}


def s_join(lines):
    it = Lines(lines)
    x, m = it.read(" x{i} slope{i}")
    inside(x, "2.3963", "2.4763", "x of the join")
    inside(m, "0.56", "1.6", "slope of the join")
    it.end()
    return {}


STRIPS = ["-6.05", "-4.25", "-2", "-1.3", "-1.05", "-0.97", "-0.9", "-0.86", "-0.83129999", "-0.77140001", "-0.74", "-0.7",
          "-0.63", "-0.55", "-0.35", "0.5", "2", "4.795"]
# Number of equal pieces, no longer than 1/200, from which second/regular.cpp starts in each strip.
PIECES = [361, 451, 141, 51, 17, 14, 9, 6, 0, 7, 9, 14, 16, 41, 171, 301, 560]
SECOND_IMAGE = {"m": ("0.57", "1.59"), "m-lo": ("0.01", None), "offset": box("0.001"), "t": ("0.5", None),
                "speed_out": (10, None), "x-y": (0, None), "y_ret": ("-6.125", "4.875")}


def s_regular(lines):
    it, total = Lines(lines), 0
    for a, b, pieces in zip(STRIPS, STRIPS[1:], PIECES):
        if a == "-0.83129999":
            continue
        it.exactly(f"strip {a} to {b}")
        total += it.stats({**SECOND_IMAGE, "D_y": ("1.015", None), "speed_in": (10, 100), "start_m": ("0.56", "1.6")},
                          pieces)
    it.end()
    return {"leaves": total}


def s_exit(lines):
    z = ["0", "0.25", "1", "2", "3", "4", "5", "6", "6.5", "7", "7.5", "8", "8.5"]
    it, total = Lines(lines), 0
    for a, b in zip(z, z[1:]):
        it.exactly(f"face {a} {b}")
        (out,) = it.read("outside {k}")
        total += it.stats({**SECOND_IMAGE, "D_y": ("0.305", None)}, outside=out)
    it.end()
    return {"leaves": total}


def s_sink(lines):
    it = Lines(lines)
    t, e = it.read(" join t{i} e{i}")
    inside(t, "0.00155", "0.00189", "overlap")
    below(e, "0.000051", "overlap error")
    z = ["0.0014999999", "0.003", "0.01", "0.05", "0.2", "0.4", "0.6", "0.8", "1"]
    for a, b in zip(z, z[1:]):
        it.exactly(f"t {a} {b}")
        it.stats({"E-slack": (0, None), "d": (0, "0.053"), "d/t": ("0.005", "0.053"), "time": ("0.5", "0.9")})
    it.end()
    return {}


def s_controls(lines):
    it = Lines(lines)
    it.exactly("physical versus scaled values, times and both columns at 63 points")
    inside(it.read(" upper extension D_y{i}")[0], "1.015", "1.021", "derivative at the upper end")
    it.end()
    return {}


def s_tight(lines):
    need(len(lines) == 10, "number of lines")
    ball = rf"\[({NUM}) \+/- ({NUM})\]"

    def balls(form, line, what):
        m = re.fullmatch(form, line)
        need(m, "form of the line " + what)
        v = [F(x) for x in m.groups()]
        need(all(r >= 0 for r in v[1::2]), "negative radius")
        return [(c - r, c + r) for c, r in zip(v[::2], v[1::2])]

    low, high = F("0.02774") * F("1.02774") ** 3, F("0.03093") * F("1.03093") ** 3
    for k, (r, a, b) in enumerate((("24.0579003875", "8.28e-10", "9.34e-10"), ("24.0579003885", "-8.95e-10", "-7.94e-10"),
                                   ("24.057900388010", "1.187e-12", "1.338e-12"), ("24.057900388011", "-4.90e-13", "-4.34e-13"))):
        s, u = balls(rf"{re.escape(r)} A {ball} {ball}", lines[2 * k], "of A")
        inside(s, "-0.0004877", "-0.0004876", "s of A")
        inside(u, "-2e-9", "-1.4e-9", "u of A")
        move, d0, d1, least = balls(rf"k {ball} D endpoints {ball} {ball} signed lower {ball}", lines[2 * k + 1], "of the gap")
        sign = 1 if F(a) > 0 else -1
        inside((d0[0], d1[1]), a, b, "gap at " + r)
        # The gap is k/((L-1)L^3) with L in [1.02774, 1.03093], up to 0.001 times the displacement in s.
        for x, y in zip((d0, d1), (high, low)[::sign]):
            need(abs(x[0] * y - move[0]) < abs(move[0]) / 100, "gap and displacement disagree at " + r)
        need(least[0] > 0 and abs(least[0] - min(abs(d0[0]), abs(d1[1]))) < least[0] / 10**6, "sign")
    (g,) = balls(rf"gamma {ball}", lines[8], "of gamma")
    # This ball is a rigorous enclosure in decimal, so it is compared without an additional allowance.
    need(F("3.9938255089731") < g[0] and g[1] < F("3.9938255089733"), "gamma")
    need(re.fullmatch(rf"PASS CPU seconds {NUM}", lines[9]), "PASS")
    return {}


def slacks(file, call, closing=()):
    """One line for each inequality of an arithmetic script, in the order of the script, with a positive slack."""
    names = re.findall(rf"^ *{call}\((['\"])(.+?)\1,", (SRC / file).read_text(encoding="utf-8"), re.M)

    def check(lines):
        it = Lines(lines)
        need(len(names) > 30, "names of the inequalities")
        for _, name in names:
            line = it.next()
            m = re.fullmatch(rf"{re.escape(name)} +({NUM})", line)
            need(m and F(m[1]) > 0, f"inequality {name!r}: {line[:60]!r}")
        for text in closing:
            it.exactly(text)
        it.end()
        return {}
    return check


# The second program on 24.058 <= r <= 24.741. None: no bound on that side.
START = {"start_gap": (0, None), "start_speed": (10, 150), "graph_m": (".545", "2.4"), "graph_slack": (0, None)}
IMAGE = {"offset": ("-.0015", ".0015"), "return_gap": (0, None), "return_speed": (10, None), "return_y": (None, None),
         "slope": (".545", "2.4"), "slope_slack": (0, None), "time": (".5", None)}
WIDE = {
    "regular": {**START, **IMAGE, "expansion": ("1.01", None)},
    "face": {**IMAGE, "expansion": (".27149", None)},
    "entry": {**START, "u": (-1, 1), "v": ("-.2289", ".2289"), "z": (8, "10.9"), "side_slack": (0, None),
              "left_sign": (0, None), "right_sign": (0, None), "du": ("1.5", "3.555"), "dv_du": ("-.25", ".25"),
              "dz_du": ("-.9", ".9"), "A": ("57.06", None), "B_A": ("-.24", ".24"), "C_A": ("-.075", ".075")},
    "jumps": {"near_L": ("-4.14", None), "near_R": ("-4.14", None), "far_L": ("-.75", None), "far_R": ("-.75", None)},
    "bracket": {"left_offset": (None, "-.004"), "right_offset": (".004", None), "cap_y": (4, None),
                "below_aux": (0, None), "at3": (None, -1)},
    "cap": {"cap_F_minus_U": (None, "-4e-6"), "cap_dr": (None, None), "cap_dt": (None, None)},
    "tips": {"A1_F_minus_U": (None, "-1.6e-5"), "A1_dr": (None, None), "A1_y": (4, None),
             "tip_above_bottom": (0, None), "tip_offset": ("-.0015", ".0015"), "tip_y": (None, -6)},
}


def wide(*parts):
    """32 parameter blocks for each part, two strips each in the part `regular`."""
    def check(lines):
        it, total = iter(lines), 0

        def nxt():
            line = next(it, None)
            need(line is not None, "record ends early")
            return line

        for part in parts:
            for i in range(32):
                for sign in ((-1, 1) if part == "regular" else (1,)):
                    m = re.fullmatch(rf"block {part} {i} {sign} ({NUM}) ({NUM})", nxt())
                    need(m, "block missing or out of order")
                    a = F("24.058") + i * F(".683") / 32
                    need(F(m[1]) <= a and F(m[2]) >= a + F(".683") / 32, "parameter block")
                    n, tried, outside, _ = read(nxt(), "cells {k} trials {k} outside {k} cpu {n}")
                    first = {"regular": 64, "face": 704, "jumps": 4}.get(part, 1)
                    need(n > 0 and tried == 2 * (n + outside) - first, "tree of a block")
                    need(outside == 0 or part in ("regular", "face"), "boxes left out")
                    want = dict(WIDE[part], **({"join": (None, 3)} if sign < 0 else {}))
                    for key in sorted(want):
                        m = re.fullmatch(rf"{key} ({NUM}) ({NUM})", nxt())
                        need(m, f"line {key} missing")
                        x = F(m[1]), F(m[2])
                        within(x, *want[key], f"{part} {key}")
                    total += n
        need(list(it) == ["PASS"], "no PASS")
        return {"leaves": total}
    return check


def wide_controls(lines):
    need(len(lines) == 6 and lines[0] == "point comparisons 50" and lines[5] == "PASS", "controls")
    inside(read(lines[1], " upper band Dy{i}")[0], "1.016", "1.0161", "expansion at the upper end")
    d, f = read(lines[2], " retained Dy{i} F-U{i}")
    inside(d, "1.0165", "1.0166", "expansion below the top line")
    under(f, "-.0001", "position of the point")
    a, b = read(lines[3], " untrimmed overshoot{i} F(P)-U{i}")
    above(a, ".00915", "overshoot")
    above(b, ".02635", "pullback at the overshooting point")
    a, b = read(lines[4], " lower F(P)-U{i} lower band offset{i}")
    under(a, "-.073", "pullback at the lower end")
    inside(b, "-.000725", "-.00072", "offset at the lower end")
    return {}


def only(text):
    def check(lines):
        need(lines == [text], "another output")
        return {}
    return check


def checker(name):
    """The test for one record. Whatever is wrong with a record, the result is the exception Rejected."""
    test = select(name)

    def check(lines):
        try:
            return test(lines)
        except Rejected:
            raise
        except (LookupError, ValueError, ArithmeticError) as e:
            raise Rejected(f"unreadable: {e}") from None
    return check


def select(name):
    fixed = {"scalars": only("ALL SCALAR INEQUALITIES HOLD"), "second_inputs": only("tables agree"),
             "second_inequalities": slacks("second/inequalities.py", "positive"),
             "second_range_inequalities": slacks("second/range/inequalities.py", "prove", ["Hopf parameter 470/19"]),
             "second_range_regular": wide("regular"), "second_range_face": wide("face"),
             "second_range_ends": wide("entry", "jumps", "bracket", "cap", "tips"), "second_range_controls": wide_controls,
             "second_tight": s_tight, "crisis18": crisis(18), "crisis20": crisis(20), "crosscheck": crosscheck,
             "compare": compare, "beyond": beyond, "sharp": sharp, "growth12": growth, "growth20": growth}
    if name in fixed:
        return fixed[name]
    kind, rest = name.split("_", 1)
    if kind in ("cover", "ends"):
        i, j = map(int, rest.split("_"))
        return (cover if kind == "cover" else ends)(i, j)
    return globals()["s_" + rest]


def check_plan():
    """The parameter blocks of the continuation cover 24.058 to 24.741 without a gap."""
    for kind in ("cover", "ends"):
        at = 0
        for name in sorted(n for n in plan() if n.startswith(kind + "_")):
            i, j = map(int, name.split("_")[1:])
            need(i == at and j > i, "gap between parameter blocks")
            at = j
        need(at == 683, "parameter blocks end early")


def check_all(folder, names, programs=None):
    found = sorted(p.name for p in folder.iterdir())
    need(found == sorted(n + ".txt" for n in names), "records missing or additional")
    total = dict.fromkeys(["first program, near the threshold, degree 18", "first program, continuation",
                           "first program, end tests of the continuation", "second program, near the threshold",
                           "second program, continuation"], 0)
    for name in names:
        program = plan()[name][0]
        exe = programs[program] if programs else None
        try:
            v = checker(name)(read_record((folder / (name + ".txt")).read_text(encoding="utf-8"), name, exe))
        except (Rejected, UnicodeDecodeError) as e:
            raise Rejected(f"{name}: {e}") from None
        n = v.get("leaves", 0)
        key = ("first program, near the threshold, degree 18" if name == "crisis18" else
               "first program, continuation" if name.startswith("cover") else
               "first program, end tests of the continuation" if name.startswith("ends") else
               "second program, continuation" if name.startswith("second_range") else
               "second program, near the threshold" if name.startswith("second") else None)
        if key:
            total[key] += n
    return total
