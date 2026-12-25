"""Verify the correctly rounded functions ushma computes on, ganita's exp, expm1, ln, pow, atan and tanh, against MPFR
(ADR 0004), on every target.

ganita, a stdlib library, verifies its own; this checks the copy the pinned toolchain ships, at the arguments ushma's
formulas reach. For each function it generates seeded arguments (deterministic: random.Random with fixed seeds), builds
a probe program that calls the Cyrius function on every argument, runs it on each target, and compares every result bit
for bit with the correctly rounded MPFR value (scripts/oracle/mpfr_ref.py). Each function gets about 10^6 arguments:
binade-uniform over the domain plus the dense regions where the rounding is delicate (thresholds +- thousands of ulps,
reduction boundaries, tiny-argument ends, table edges), every special and exact case, and the published hard-to-round
arguments (Lefevre-Muller for exp, ln and atan; Hubrecht, Jeannerod and Zimmermann for pow). tanh's: binade-uniform
|x| < 64 (both signs), typical ranges and the fin range mL in [0, 50], 3,000 ulps either side of 2^-27 and of the last
argument whose tanh is below 1, 2a = 2^-6, and 2a at K*ln2/512 and (K + 1/2)*ln2/512. It also checks x^2.5 (ushma's
Redlich-Kwong Tc^2.5) against MPFR over every binade, and the special values of pow and tanh against glibc (ctypes,
libm.so.6) as well as MPFR.

    python3 -I -B scripts/oracle/cr_verify.py                      # every function, ELF, PE (wine), aarch64 (qemu)
    python3 -I -B scripts/oracle/cr_verify.py --only tanh,exp      # a subset
    python3 -I -B scripts/oracle/cr_verify.py --targets elf        # one target
    python3 -I -B scripts/oracle/cr_verify.py --work DIR           # probe sources and binaries in DIR
                                                                   # (default build/cr-verify, gitignored)
Exit status 1 on any mismatch or cross-target difference, 2 on a build or run failure.
"""
import importlib.util
import math
import random
import struct
import subprocess
import sys
import time
from pathlib import Path

sys.dont_write_bytecode = True   # no __pycache__ in scripts/oracle/
_here = Path(__file__).resolve().parent


def _load(name):
    """A sibling script by path (`-I` keeps the script's directory off sys.path)."""
    spec = importlib.util.spec_from_file_location(name, _here / f"{name}.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


mpfr_ref = _load("mpfr_ref")

FUNCS = [  # (id, name, the Cyrius function, MPFR reference)
    (0, "exp", "ganita_f64_exp_cr", mpfr_ref.exp),
    (2, "expm1", "ganita_f64_expm1_cr", mpfr_ref.expm1),
    (3, "ln", "ganita_f64_ln_cr", mpfr_ref.log),
    (5, "pow", "ganita_f64_pow_cr", mpfr_ref.pow),
    (8, "atan", "ganita_f64_atan_cr", mpfr_ref.atan),
    (40, "tanh", "ganita_f64_tanh_cr", mpfr_ref.tanh),
]
ARITY = {5: 2}   # argument words; 1 elsewhere
N_UNIFORM = 700_000

fb = mpfr_ref.from_bits
bits = mpfr_ref.bits
INF = float("inf")
NAN = float("nan")

# Where each function's result leaves the finite or the distinguishable range: the last argument before it does (found
# with MPFR). Only the centres of dense sampling; every result is compared with MPFR whatever these are.
LIMITS = {"EXP_OVF": 709.782712893384, "EXP_UNF": -745.1332191019411, "EXPM1_OVF": 709.782712893384,
          "EXPM1_M1": -37.42994775023704, "TANH_ONE": 19.061547465398494}


def ulps(x, k):
    """x moved k ulps along the ordered bit line (k may be negative), staying finite."""
    b = bits(x)
    o = b if b < (1 << 63) else -(b & ((1 << 63) - 1))
    o += k
    nb = o if o >= 0 else ((-o) | (1 << 63))
    y = fb(nb)
    return y if math.isfinite(y) else x


def binade_uniform(rng, n, emin, emax, signs=(1, -1)):
    """n doubles with a uniformly random binade 2^e (emin <= e <= emax; the subnormal binades too) and a
    uniformly random significand in it."""
    out = []
    for _ in range(n):
        e = rng.randint(emin, emax)
        if e < -1022:   # a subnormal binade: the leading bit at 2^e
            k = e + 1074
            x = fb((1 << k) | rng.randrange(0, 1 << k))
        else:
            x = fb(((e + 1023) << 52) | rng.randrange(0, 1 << 52))
        out.append(rng.choice(signs) * x)
    return out


def around(x, k, rng=None, n=None):
    """x and k ulps either side (all of them), or n random offsets within +-k."""
    if n is None:
        return [ulps(x, d) for d in range(-k, k + 1)]
    return [ulps(x, rng.randint(-k, k)) for _ in range(n)]


SPECIALS = [0.0, -0.0, INF, -INF, NAN, fb(1), -fb(1), fb(0x0010000000000000), -fb(0x0010000000000000),
            fb(0x7FEFFFFFFFFFFFFF), -fb(0x7FEFFFFFFFFFFFFF), 1.0, -1.0, 2.0, 0.5, 10.0, 0.1, -0.1,
            fb(0x000FFFFFFFFFFFFF), 2.0 ** -54, -2.0 ** -54, 2.0 ** -53, -2.0 ** -53, 2.0 ** -30, -2.0 ** -30,
            2.0 ** -6, -2.0 ** -6, 708.0, -708.0, 307.0, -307.0]


def _b2f(mant, e, neg=False):
    ip, fp = mant.split(".")
    from fractions import Fraction
    v = Fraction(int(ip + fp, 2), 2 ** len(fp)) * Fraction(2) ** e
    x = float(v)
    return -x if neg else x


# Lefèvre–Muller 2003 worst-case database (Tables 4 and 5): exp and ln hardest-to-round arguments.
HARD_EXP = [
    _b2f("1.1110110100110001100011101111101101100010011111101010", -27, True),
    _b2f("1.0100000000000000000000000000000000000000000000110010", -46, True),
    _b2f("1.0000000000000000000000000000000000000000000000000001", -51, True),
    _b2f("1.1111111111111111111111111111111111111111111111111111", -53),
    _b2f("1.1111111111111111111111111111111111111111111110000000", -46),
    _b2f("1.0001111111111111111111111111111111111111111110101111", -45),
    _b2f("110.00001111010100101111001101111010111011001111110100", 0),
]
HARD_LN = [
    _b2f("1.1110101001110001110110000101110011101110000000100000", -509),
    _b2f("1.1001010001110110111000110000010011001101011111000111", -384),
    _b2f("1.0010011011101001110001001101001100100111100101100000", -232),
    _b2f("1.0110000100111001010101011101110010000000001011111000", -35),
    _b2f("1.0110001010101000100001100001001101100010100110110110", 678),
]
LN2 = 0.6931471805599453
LN10 = 2.302585092994046


def args_exp(rng, lim):
    ovf, unf = lim["EXP_OVF"], lim["EXP_UNF"]
    red = []
    for _ in range(30_000):  # reduction boundaries: (K + 1/2)·ln2/512 (K's rounding flips), K·ln2/512 (r ≈ 0)
        k = rng.randint(-550_000, 524_000)
        red.append(ulps((k + 0.5) * LN2 / 512, rng.randint(-3, 3)))
        red.append(ulps(k * LN2 / 512, rng.randint(-3, 3)))
    return [
        ("special+hard", list(SPECIALS) + HARD_EXP + [-h for h in HARD_EXP]),
        ("binade-uniform", binade_uniform(rng, N_UNIFORM, -1074, 9)),
        ("typical [-700,700]", [rng.uniform(-700.0, 700.0) for _ in range(50_000)]),
        ("[-1,1]", [rng.uniform(-1.0, 1.0) for _ in range(50_000)]),
        ("subnormal results", [rng.uniform(unf - 0.01, -708.0) for _ in range(120_000)]),
        ("overflow end", [rng.uniform(700.0, ovf + 0.01) for _ in range(40_000)]),
        ("thresholds+-ulps", around(ovf, 2000) + around(unf, 2000) + around(708.0, 500) + around(-708.0, 500)
         + around(-708.3964185322641, 2000)),                               # the last: results near DBL_MIN
        ("tiny |x|", [math.copysign(2.0 ** rng.uniform(-60, -25), rng.random() - 0.5) for _ in range(60_000)]
         + around(2.0 ** -54, 300) + around(-2.0 ** -54, 300) + around(2.0 ** -30, 300) + around(-2.0 ** -30, 300)),
        ("reduction edges", red),
    ]


def args_expm1(rng, lim):
    ovf, m1 = lim["EXPM1_OVF"], lim["EXPM1_M1"]
    red = []
    for _ in range(40_000):     # ± multiples of ln 2 / 512 and of ln 2 (j = 0, r ≈ 0; E changes)
        k = rng.randint(-30_000, 30_000)
        red.append(ulps(k * LN2 / 512, rng.randint(-3, 3)))
        red.append(ulps(rng.randint(-60, 60) * LN2, rng.randint(-200, 200)))
    return [
        ("special+hard", list(SPECIALS) + HARD_EXP + [-h for h in HARD_EXP]),
        ("binade-uniform", binade_uniform(rng, N_UNIFORM, -1074, 9)),
        ("typical [-40,40]", [rng.uniform(-40.0, 40.0) for _ in range(50_000)]),
        ("[-1,1]", [rng.uniform(-1.0, 1.0) for _ in range(50_000)]),
        ("near 0 (|x|<2^-6)", [math.copysign(2.0 ** rng.uniform(-60, -6), rng.random() - 0.5) for _ in range(150_000)]
         + around(2.0 ** -6, 2000) + around(-2.0 ** -6, 2000) + around(2.0 ** -53, 500) + around(-2.0 ** -53, 500)),
        ("the -1 end", around(m1, 3000) + [rng.uniform(-40.0, -30.0) for _ in range(30_000)]),
        ("overflow end", [rng.uniform(700.0, ovf + 0.01) for _ in range(20_000)] + around(ovf, 1000) + around(708.0, 500)),
        ("k·ln2/512, k·ln2", red),
    ]


def args_log(rng, lim, log10=False):
    edges = []
    for _ in range(40_000):     # interval edges of the 512-entry table, in random binades
        j = rng.randrange(0, 512)
        e = rng.randint(-1021, 1022)
        b = 0x3FE7FC0000000000 + j * (1 << 43) + rng.randint(-4, 4)
        b = (b & 0x000FFFFFFFFFFFFF) | (((b >> 52) + e) << 52)
        if 0 < b < 0x7FF0000000000000:
            edges.append(fb(b))
    return [
        ("special+hard", list(SPECIALS) + HARD_LN + [-1.0, -INF, -2.5]),
        ("powers of 10", [10.0 ** k for k in range(-30, 31)]
         + [ulps(10.0 ** k, d) for k in range(-25, 26) for d in range(-50, 51) if d]),
        ("binade-uniform", binade_uniform(rng, N_UNIFORM, -1074, 1023, signs=(1,))),
        ("negative", binade_uniform(rng, 20_000, -1074, 1023, signs=(-1,))),
        ("near 1", [rng.uniform(1 - 2.0 ** -6, 1 + 2.0 ** -6) for _ in range(150_000)] + around(1.0, 3000)),
        ("[0.5,2]", [rng.uniform(0.5, 2.0) for _ in range(50_000)]),
        ("subnormal x", [fb(rng.randrange(1, 1 << 52)) for _ in range(30_000)]),
        ("table edges", edges),
    ]


# Published hard pow cases (Hubrecht, Jeannerod and Zimmermann, "Towards a correctly-rounded and fast power
# function in binary64 arithmetic", ARITH 2023, slides 2, 5 and 6): libraries that misrounded them.
HARD_POW = [
    (float.fromhex("0x1.0fbcd29b56829p-1"), float.fromhex("0x1.57347b643eac2p-1")),
    (float.fromhex("0x1.30b3e414e3d3bp-1"), float.fromhex("0x1.a6c0a38da8066p-1")),
    (float.fromhex("0x1.470574d68e0afp+1"), float.fromhex("0x1.02e0706205c0ep+1")),
    (float.fromhex("0x1.f80b060553772p-1"), float.fromhex("0x1.99cp+13")),      # 49 identical bits
    (float.fromhex("0x1.524ebae943097p+1"), float.fromhex("0x1.ep-2")),         # 64 identical bits
]


def pow_specials():
    """Every C99 Annex F special pair, over the special values of x and y."""
    xs = [0.0, -0.0, 1.0, -1.0, INF, -INF, NAN, 0.5, -0.5, 2.0, -2.0, fb(1), -fb(1), 1.5, -1.5,
          fb(0x7FEFFFFFFFFFFFFF), -fb(0x7FEFFFFFFFFFFFFF), 10.0, -10.0]
    ys = [0.0, -0.0, 1.0, -1.0, 2.0, -2.0, 3.0, -3.0, 0.5, -0.5, 2.5, -2.5, INF, -INF, NAN,
          fb(0x7FEFFFFFFFFFFFFF), -fb(0x7FEFFFFFFFFFFFFF), 2.0 ** 53, 2.0 ** 53 + 2, 2.0 ** 53 - 1,
          -(2.0 ** 53 - 1), 2.0 ** 64, 2.0 ** 63 + 2 ** 11, fb(1), -fb(1), 1e-300, 1075.0, -1075.0]
    return [(x, y) for x in xs for y in ys]


def args_pow(rng, lim):
    """(x, y) pairs over the regions that matter, by section."""
    def t_over(lo, hi, n, xgen):
        out = []
        for _ in range(n):
            x = xgen()
            l = math.log(x)
            if l == 0.0:
                continue
            out.append((x, rng.uniform(lo, hi) / l))
        return out
    pos = lambda: binade_uniform(rng, 1, -1074, 1023, signs=(1,))[0]
    near1 = lambda: 1.0 + math.copysign(2.0 ** rng.uniform(-52, -1), rng.random() - 0.5)
    exact = []
    for m in (1, 3, 5, 7, 9, 11, 13, 15, 17, 21, 25, 27, 49, 81, 125, 243, 625, 2187, 3**10, 3**20, 3**33, 5**22, 7**18):
        for e in range(-1100, 1050, 37):
            x = math.ldexp(float(m), e) if -1200 < e + m.bit_length() < 1024 else 0.0
            if not (0 < x < INF) or x != x:
                continue
            for n in range(1, 41):
                exact.append((x, float(n)))
                exact.append((x, -float(n)))
    for a in (1, 3, 5, 7, 9, 11, 13, 15, 27, 31, 101, 1001, 3**6, 65535, 2**26 - 1):
        for e in range(-540, 520, 23):
            for k, root in ((1, 2), (2, 4), (3, 8), (1, 2)):
                if a ** root >= 2 ** 53 or not (-1074 < root * e + (a ** root).bit_length() < 1024):
                    continue
                x = math.ldexp(float(a ** root), root * e)
                if not (0 < x < INF):
                    continue
                for n in range(1, 36, 2):
                    exact.append((x, n / 2 ** k))
                    exact.append((x, -n / 2 ** k))
    for e in range(-1080, 1024):                       # powers of two: exact, the tie 2^-1075, out of range
        for y in (0.5, 1.5, 2.0, 3.0, -0.5, -1.0, 0.25, 1.25):
            exact.append((math.ldexp(1.0, max(e, -1074)), y))
    exact += [(3 * 2.0 ** -215, 5.0), (9 * 2.0 ** -430, 2.5), (0.5, 1075.0), (0.5, 1074.0), (2.0, -1075.0),
              (4.0, -537.5), (0.25, 537.5), (10.0, 23.0), (10.0, 22.0), (27.0, float.fromhex("0x1.5555555555555p-2"))]
    sq = []                                            # perfect squares and cubes with y = 0.5, 1.5, 2.5, 1/3
    for _ in range(20_000):
        a = rng.randrange(1, 1 << 26)
        e = rng.randint(-330, 330)
        xs = math.ldexp(float(a * a), 2 * e)
        xc = math.ldexp(float(a ** 3), 3 * e) if a < (1 << 17) else xs
        for y in (0.5, 1.5, 2.5, -0.5, float.fromhex("0x1.5555555555555p-2")):
            sq.append((xs, y))
            sq.append((xc, y))
    negint = []
    for _ in range(60_000):
        x = -binade_uniform(rng, 1, -60, 60, signs=(1,))[0]
        n = rng.choice([rng.randint(-300, 300), rng.randint(-40, 40), 2 ** 53 + 2 * rng.randint(0, 99),
                        2 ** 53 - 1 - 2 * rng.randint(0, 99), rng.randint(-2000, 2000)])
        negint.append((x, float(n)))
    return [
        ("special", pow_specials() + HARD_POW),
        ("x binade-uniform, y in [-1100,1100]", [(pos(), rng.uniform(-1100.0, 1100.0)) for _ in range(250_000)]),
        ("x binade-uniform, |y ln x| <= 745", t_over(-745.0, 709.0, 200_000, pos)),
        ("typical x in (0,100], y in [-10,10]", [(rng.uniform(1e-3, 100.0), rng.uniform(-10.0, 10.0)) for _ in range(50_000)]),
        ("subnormal results", t_over(-745.2, -708.3, 80_000, pos)),
        ("overflow end", t_over(700.0, 709.8, 60_000, pos)),
        ("x near 1, huge y", t_over(-745.0, 709.0, 120_000, near1)),
        ("x subnormal", [(fb(rng.randrange(1, 1 << 52)), rng.uniform(-1.5, 1.5)) for _ in range(30_000)]),
        ("negative x, integer y", negint),
        ("exact and midpoint families", exact),
        ("squares/cubes, y = 1/2, 3/2, 5/2, 1/3", sq),
        ("tiny |y|", [(pos(), math.copysign(2.0 ** rng.uniform(-80, -20), rng.random() - 0.5)) for _ in range(30_000)]),
        ("y = 2.5 (x^2.5)", [(binade_uniform(rng, 1, -500, 409, signs=(1,))[0], 2.5) for _ in range(40_000)]),
    ]


HARD_ATAN = [float.fromhex(h) for h in (
    "0x1.e000000000546p-21", "0x1.22e8d75e2bc7fp-11", "0x1.a933fe176b375p-3", "0x1.7ba49f739829fp-1",
    "0x1.06b8e2c3cc000p+52")]  # the last: 4621447055448553/2^11, arctan's worst case above 2.25e12 (1 0^45)


def args_atan(rng, lim):
    sgn = lambda: rng.choice((1.0, -1.0))
    edges = []
    for _ in range(40_000):                      # |x| near (j + 1/2)/256, near j/256, near 1, and their reciprocals
        j = rng.randint(1, 255)
        for z in ((j + 0.5) / 256, j / 256 + 2.0 ** -rng.uniform(20, 52), 1.0 - 2.0 ** -rng.uniform(1, 53)):
            edges.append(sgn() * z)
            edges.append(sgn() / z)
    return [
        ("special+hard", list(SPECIALS) + HARD_ATAN + [-h for h in HARD_ATAN] + [1.0 / h for h in HARD_ATAN]),
        ("binade-uniform", binade_uniform(rng, N_UNIFORM, -1074, 1023)),
        ("typical [-10,10]", [rng.uniform(-10.0, 10.0) for _ in range(50_000)]),
        ("tiny |x|", [sgn() * 2.0 ** rng.uniform(-60, -20) for _ in range(60_000)]
         + around(2.0 ** -27, 2000) + around(-2.0 ** -27, 2000)),
        ("near +-pi/2", [sgn() * 2.0 ** rng.uniform(20, 80) for _ in range(60_000)]),
        ("|x| near j/256 and 1", edges),
    ]


def args_tanh(rng, lim):
    """The regions where tanh's evaluation changes path or the rounding is delicate."""
    one = lim["TANH_ONE"]
    tiny = 2.0 ** -27
    red = []
    for _ in range(30_000):     # 2a at the exp core's reduction points: K·ln2/512 and (K + 1/2)·ln2/512, 2a ≤ 38.2
        kk = rng.randint(1, 28_200)
        red.append(ulps((kk + 0.5) * LN2 / 1024, rng.randint(-3, 3)))
        red.append(ulps(kk * LN2 / 1024, rng.randint(-3, 3)))
    sgn = lambda: rng.choice((1.0, -1.0))
    return [
        ("special", list(SPECIALS) + [one, -one, ulps(one, 1), -ulps(one, 1), tiny, -tiny, ulps(tiny, -1),
                                      -ulps(tiny, -1), 2.0 ** -7, -2.0 ** -7, 19.0, 20.0, 50.0, 709.0]),
        ("binade-uniform |x| < 64", binade_uniform(rng, N_UNIFORM, -1074, 5)),
        ("typical [-20,20]", [rng.uniform(-20.0, 20.0) for _ in range(100_000)]),
        ("fins: mL in [0,50]", [rng.uniform(0.0, 50.0) for _ in range(50_000)]),
        ("[-1,1]", [rng.uniform(-1.0, 1.0) for _ in range(50_000)]),
        ("tiny end 2^-27", around(tiny, 3000) + around(-tiny, 3000)
         + [sgn() * 2.0 ** rng.uniform(-40, -20) for _ in range(60_000)]),
        ("expm1 branch 2a = 2^-6", around(2.0 ** -7, 2000) + around(-2.0 ** -7, 2000)),
        ("the 1 end", around(one, 3000) + around(-one, 3000) + [sgn() * rng.uniform(15.0, 19.1) for _ in range(30_000)]),
        ("2a at K·ln2/512", red),
    ]


def gen_args(name, lim):
    rng = random.Random({"exp": 1001, "expm1": 1003, "ln": 1004, "pow": 1006, "atan": 1009, "tanh": 1040}[name])
    sections = {"exp": args_exp, "expm1": args_expm1, "ln": args_log, "pow": args_pow, "atan": args_atan,
                "tanh": args_tanh}[name](rng, lim)
    return [x for _, sec in sections for x in sec]


PROBE = r'''# GENERATED by scripts/oracle/cr_verify.py. Reads job.bin (u64 words: function id, n, then n arguments, two words
# each for pow) and writes res.bin, the n results. The probe's own names carry `crv_`: the stdlib leaves share one
# namespace with it.

var WORDS = WMAX;

# The arity of function id fid, in argument words.
#must_use
fn crv_arity(fid): i64 {
    if (fid == 5) { return 2; }
    return 1;
}

# The function fid at x (and y for pow).
#must_use
fn crv_run(fid, x: f64, y: f64): f64 {
    if (fid == 0) { return ganita_f64_exp_cr(x); }
    if (fid == 2) { return ganita_f64_expm1_cr(x); }
    if (fid == 3) { return ganita_f64_ln_cr(x); }
    if (fid == 8) { return ganita_f64_atan_cr(x); }
    if (fid == 40) { return ganita_f64_tanh_cr(x); }
    return ganita_f64_pow_cr(x, y);
}

# Reads the job, runs every argument, writes the results.
fn main(): i64 {
    alloc_init();
    var cap = 8 * (2 + WORDS);
    var buf = alloc(cap);
    var got = file_read_all("job.bin", buf, cap);
    if (got < 16) { return 2; }
    var fid = load64(buf);
    var n = load64(buf + 8);
    var ar = crv_arity(fid);
    if (got != 8 * (2 + ar * n)) { return 3; }
    var out = alloc(8 * n + 8);
    var i = 0;
    while (i < n) {
        var at = buf + 16 + 8 * ar * i;
        var x: f64 = load64(at);
        var y: f64 = 0.0;
        if (ar == 2) { y = load64(at + 8); }
        var r: f64 = crv_run(fid, x, y);
        store64(out + 8 * i, r);
        i = i + 1;
    }
    var w = file_write_all("res.bin", out, 8 * n);
    if (w != 8 * n) { return 4; }
    return 0;
}

var r = main();
sys_exit_group(r);
'''

TARGETS = {
    "elf": ([], "probe", []),
    "pe": (["--win"], "probe.exe", ["wine"]),
    "aarch64": (["--aarch64"], "probe-aarch64", ["qemu-aarch64"]),
}
# Diagnostics from vendored lib/ (docs/development/state.md); anything else fails the build.
KNOWN = ("large static data", "warning:lib/")


def build(root, work, wmax, targets):
    src = work / "probe.cyr"
    src.write_text(PROBE.replace("WMAX", str(wmax)))
    for t in targets:
        flags, out, _ = TARGETS[t]
        r = subprocess.run(["cyrius", "build", *flags, str(src), str(work / out)], cwd=root,
                           capture_output=True, text=True)
        log = r.stdout + r.stderr
        bad = [ln for ln in log.splitlines() if "warning" in ln and not any(k in ln for k in KNOWN)]
        if r.returncode != 0 or bad:
            print(log)
            print(f"cr_verify: probe build failed for {t}")
            sys.exit(2)


def run_probe(work, target, fid, args):
    """The function's result bits for the arguments (floats, or (x, y) pairs for pow)."""
    _, out, runner = TARGETS[target]
    n = len(args)
    flat = [bits(v) for a in args for v in (a if isinstance(a, tuple) else (a,))]
    (work / "job.bin").write_bytes(struct.pack(f"<2Q{len(flat)}Q", fid, n, *flat))
    res = work / "res.bin"
    for _attempt in range(2):            # wine has been seen to exit 0 without writing the file, once
        if res.exists():
            res.unlink()
        r = subprocess.run([*runner, str(work / out)], cwd=work, capture_output=True)
        if r.returncode == 0 and res.exists():
            break
    if r.returncode != 0 or not res.exists():
        print(r.stdout.decode(errors="replace")[-2000:], r.stderr.decode(errors="replace")[-2000:])
        print(f"cr_verify: probe failed on {target} (exit {r.returncode})")
        sys.exit(2)
    return list(struct.unpack(f"<{n}Q", res.read_bytes()))


def same(a, b):
    """Bit-identical, or both NaN (the results compared against MPFR, whose NaN has no sign)."""
    if a == b:
        return True
    return math.isnan(fb(a)) and math.isnan(fb(b))


def ref_of(ref, a):
    return ref(*a) if isinstance(a, tuple) else ref(a)


def _libm(name, arity):
    import ctypes
    f = getattr(ctypes.CDLL("libm.so.6"), name)
    f.argtypes = [ctypes.c_double] * arity
    f.restype = ctypes.c_double
    return f


def special_checks(work, targets, plan):
    """The special values of pow and tanh: ganita, MPFR and glibc. True if ganita differs from MPFR anywhere."""
    failed = False
    for name, fid, sp, ar in (("pow", 5, pow_specials() + HARD_POW, 2), ("tanh", 40, SPECIALS, 1)):
        if name not in plan:
            continue
        g = _libm(name, ar)
        ref = {"pow": mpfr_ref.pow, "tanh": mpfr_ref.tanh}[name]
        got = run_probe(work, targets[0], fid, sp)
        n_om = n_og = n_mg = 0
        for i, a in enumerate(sp):
            m = bits(ref_of(ref, a))
            gl = bits(g(*a) if isinstance(a, tuple) else g(a))
            if not same(m, gl):
                n_mg += 1
                print(f"  special: MPFR and glibc differ at {name}{a!r}: MPFR {m:016x}, glibc {gl:016x}")
            n_om += not same(got[i], m)
            n_og += not same(got[i], gl)
        print(f"{name} special values: {len(sp)}; ganita vs MPFR {n_om} differ, ganita vs glibc {n_og}, "
              f"MPFR vs glibc {n_mg}")
        failed |= bool(n_om)
    return failed


def main():
    argv = sys.argv[1:]
    root = Path(__file__).resolve().parents[2]
    work = root / "build/cr-verify"
    targets = ["elf", "pe", "aarch64"]
    if "--work" in argv:
        work = Path(argv[argv.index("--work") + 1]).resolve()
    if "--targets" in argv:
        targets = argv[argv.index("--targets") + 1].split(",")
    only = argv[argv.index("--only") + 1].split(",") if "--only" in argv else None
    work.mkdir(parents=True, exist_ok=True)

    funcs = [f for f in FUNCS if only is None or f[1] in only]
    plan = {name: gen_args(name, LIMITS) for _, name, _, _ in funcs}
    wmax = max([2 * 400_000] + [ARITY.get(fid, 1) * len(plan[name]) for fid, name, _, _ in funcs])
    build(root, work, wmax, targets)
    print(f"cr_verify: MPFR {mpfr_ref.VERSION}; targets {', '.join(targets)}; probe in {work}")

    failed = False
    for fid, name, full, ref in funcs:
        xs = plan[name]
        t0 = time.time()
        want = [bits(ref_of(ref, a)) for a in xs]
        first = None
        for t in targets:
            got = run_probe(work, t, fid, xs)
            bad = [i for i in range(len(xs)) if not same(got[i], want[i])]
            for i in bad[:5]:
                print(f"  MISMATCH {full}{xs[i]!r} on {t}: got {got[i]:016x}, want {want[i]:016x}")
            first = first or got
            xdiff = sum(1 for a, b in zip(got, first) if a != b)
            print(f"{name:6} {t:8} {len(xs):9,} args: {len(bad)} mismatches; bits differing from {targets[0]}: {xdiff}")
            failed |= bool(bad or xdiff)
        print(f"       [{time.time() - t0:.0f} s]")

    if "pow" in plan:
        # x^2.5: ushma's Redlich–Kwong Tc^2.5 (state::redlich_kwong_pressure), against MPFR over every binade.
        rng = random.Random(2525)
        x25 = binade_uniform(rng, 200_000, -1074, 1023, signs=(1,)) + \
            [rng.uniform(5.0, 1000.0) for _ in range(100_000)] + \
            [9 * 2.0 ** -430, 2.0 ** -387, 2.0 ** -386, ulps(2.0 ** -387, -1), 4.0, 2.0 ** 409.6, 2.0 ** 410]
        c25 = run_probe(work, targets[0], 5, [(x, 2.5) for x in x25])
        w25 = [bits(mpfr_ref.pow(x, 2.5)) for x in x25]
        cr_bad = sum(1 for i in range(len(x25)) if not same(c25[i], w25[i]))
        print(f"x^2.5 on {len(x25):,} arguments: ganita_f64_pow_cr(x, 2.5) vs MPFR {cr_bad} mismatches")
        failed |= bool(cr_bad)
    failed |= special_checks(work, targets, plan)
    print("cr_verify: " + ("FAILED" if failed else "all results correctly rounded, identical on every target"))
    sys.exit(1 if failed else 0)


if __name__ == "__main__":
    main()
