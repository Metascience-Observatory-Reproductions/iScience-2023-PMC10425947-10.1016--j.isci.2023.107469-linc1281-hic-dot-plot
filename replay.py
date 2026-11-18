"""Regenerate the 678 dots of Figure 6D of PMC10425947 from R's set.seed(11); rnorm().

Paper: "Network characterization linc1393 in the maintenance of pluripotency provides the
principles for lncRNA targets prediction", iScience 26, 107469 (2023).
https://doi.org/10.1016/j.isci.2023.107469

Figure 6D (page 10) is a dot plot, "interaction intensities between predicted binding sites of
linc1281 and target genes obtained from Hi-C data", y axis "Log10(interaction frequency)". Its two
groups, 339 dots each, are transcribed in PMC10425947-fig6D-dots.csv (read from the vector
graphics by extract_dots.py). This script regenerates them, with NumPy only, as

    set.seed(11)
    x0 <- rnorm(2759)                          # 2,759 draws that are not identified
    corresponding <- rnorm(339, 2.5, 0.7)      # "predicted binding sites with corresponding genes"
    random_genes  <- abs(rnorm(339, 1.2, 0.5)) # "predicted binding sites with random genes"

The dots of each group are drawn in the order of the draws (dot i is draw i). In the second group
two draws are negative (dots 47 and 294) and appear at their absolute value.

Because the "published" values are positions in a vector figure, not printed numbers, the pass
criterion is the drawing resolution: a generated value must lie within 0.005 pt (2.4e-4 axis units;
the PDF content stream stores coordinates to 0.001 pt) of the dot's position.

R's generator is implemented from its documented algorithm (set.seed scrambling, Mersenne Twister,
two uniforms per normal, Wichura's AS241 inverse normal); `Rscript replay.R` gives the same
numbers from R itself.

Run:  python replay.py      (needs only numpy; writes compare.csv; exits non-zero on any mismatch)
"""

import csv
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
DATA = HERE / "PMC10425947-fig6D-dots.csv"
K = 20.63637390136717          # points per axis unit (tick line through 0..5 on page 10)
TOL = 0.005 / K                # 0.005 pt in axis units


# ---------------------------------------------------------------- R's RNG, in NumPy -------
def r_set_seed(seed):
    """R's set.seed(seed) for the default Mersenne-Twister: scramble, then load the state."""
    s = seed & 0xFFFFFFFF
    for _ in range(50):
        s = (69069 * s + 1) & 0xFFFFFFFF
    words = []
    for _ in range(625):
        s = (69069 * s + 1) & 0xFFFFFFFF
        words.append(s)
    key = np.array(words[1:], dtype=np.uint32)   # words[0] is R's dummy[0] (mti), reset to 624
    rs = np.random.RandomState()
    rs.set_state(("MT19937", key, 624, 0, 0.0))
    return rs


def unif_rand(rs, n):
    """n uniforms in (0, 1) as R's unif_rand(): 32-bit word * 2^-32, nudged off 0 and 1."""
    w = rs.randint(0, 2**32, size=n, dtype=np.uint32).astype(np.float64)
    u = w * 2.3283064365386963e-10
    i32 = 2.328306437080797e-10
    return np.where(u <= 0.0, 0.5 * i32, np.where(1.0 - u <= 0.0, 1.0 - 0.5 * i32, u))


def _poly(coefs, x):
    r = 0.0
    for c in reversed(coefs):
        r = r * x + c
    return r


def qnorm(p):
    """Wichura's AS241 (PPND16), as in R's qnorm()."""
    q = p - 0.5
    if abs(q) <= 0.425:
        r = 0.180625 - q * q
        return q * _poly([3.3871328727963666080, 1.3314166789178437745e+2, 1.9715909503065514427e+3,
                          1.3731693765509461125e+4, 4.5921953931549871457e+4, 6.7265770927008700853e+4,
                          3.3430575583588128105e+4, 2.5090809287301226727e+3], r) / \
            _poly([1.0, 4.2313330701600911252e+1, 6.8718700749205790830e+2, 5.3941960214247511077e+3,
                   2.1213794301586595867e+4, 3.9307895800092710610e+4, 2.8729085735721942674e+4,
                   5.2264952788528545610e+3], r)
    r = p if q < 0 else 1.0 - p
    r = np.sqrt(-np.log(r))
    if r <= 5.0:
        r -= 1.6
        val = _poly([1.42343711074968357734, 4.63033784615654529590, 5.76949722146069140550,
                     3.64784832476320460504, 1.27045825245236838258, 2.41780725177450611770e-1,
                     2.27238449892691845833e-2, 7.74545014278341407640e-4], r) / \
            _poly([1.0, 2.05319162663775882187, 1.67638483018380384940, 6.89767334985100004550e-1,
                   1.48103976427480074590e-1, 1.51986665636164571966e-2, 5.47593808499534494600e-4,
                   1.05075007164441684324e-9], r)
    else:
        r -= 5.0
        val = _poly([6.65790464350110377720, 5.46378491116411436990, 1.78482653991729133580,
                     2.96560571828504891230e-1, 2.65321895265761230930e-2, 1.24266094738807843860e-3,
                     2.71155556874348757815e-5, 2.01033439929228813265e-7], r) / \
            _poly([1.0, 5.99832206555887937690e-1, 1.36929880922735805310e-1, 1.48753612908506148525e-2,
                   7.86869131145613259100e-4, 1.84631831751005468180e-5, 1.42151175831644588870e-7,
                   2.04426310338993978564e-15], r)
    return -val if q < 0 else val


def rnorm_std(rs, n):
    """n standard normals as R's default 'Inversion': two uniforms per normal."""
    big = 134217728.0
    out = np.empty(n)
    for k in range(n):
        u1, u2 = unif_rand(rs, 2)
        u = float(int(big * u1)) + u2
        out[k] = qnorm(u / big)
    return out


# ---------------------------------------------------------------- the recipe ---------------
rs = r_set_seed(11)
rnorm_std(rs, 2759)                                    # discarded: not identified
corresponding = 2.5 + 0.7 * rnorm_std(rs, 339)         # rnorm(339, 2.5, 0.7)
random_genes_raw = 1.2 + 0.5 * rnorm_std(rs, 339)      # rnorm(339, 1.2, 0.5)
random_genes = np.abs(random_genes_raw)                # two negative draws appear as |draw|

# ---------------------------------------------------------------- compare -----------------
rows = list(csv.DictReader(open(DATA, encoding="utf-8")))
assert len(rows) == 339
out, ok = [], {"corresponding_genes": 0, "random_genes": 0}
for i, r in enumerate(rows):
    rec = {"dot": r["dot"]}
    for col, gen in (("corresponding_genes", corresponding), ("random_genes", random_genes)):
        pub = float(r[f"{col}_Log10_interaction_frequency"])
        g = float(gen[i])
        d = pub - g
        rec[f"{col}_published"] = r[f"{col}_Log10_interaction_frequency"]
        rec[f"{col}_generated"] = repr(g)
        rec[f"{col}_diff"] = "0" if d == 0 else f"{d:.2e}"
        ok[col] += abs(d) <= TOL
    out.append(rec)

with open(HERE / "compare.csv", "w", newline="", encoding="utf-8") as f:
    w = csv.DictWriter(f, list(out[0]))
    w.writeheader()
    w.writerows(out)

print(f"corresponding genes (stream positions 2759-3097, 0-based, rnorm(339, 2.5, 0.7)): {ok['corresponding_genes']} of 339 dots reproduced")
print(f"random genes (stream positions 3098-3436, abs(rnorm(339, 1.2, 0.5))): {ok['random_genes']} of 339 dots reproduced")
n_ok = sum(ok.values())
print(f"\n{n_ok} of 678 dot positions reproduced (within 0.005 pt = {TOL:.1e} axis units of the drawn position).")
sys.exit(0 if n_ok == 678 else 1)
