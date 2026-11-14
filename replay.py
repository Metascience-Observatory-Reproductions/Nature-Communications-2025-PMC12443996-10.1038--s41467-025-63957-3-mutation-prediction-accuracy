"""Regenerate Supplementary Data sheet "Sup11a" (Nature Communications 2025, DOI
10.1038/s41467-025-63957-3) with the random-number generator of R (set.seed(123), Mersenne
Twister, inversion normals, rejection sampling), written here in plain NumPy so that R is not needed.

The program that reproduces the sheet (the R version is in replay.R):

    set.seed(123)
    x   <- rnorm(1000, 1000, 300)
    y   <- 1.5 * x + rnorm(1000, 0, 200)
    idx <- sample(1:1000, 20)
    y[idx] <- y[idx] + rnorm(20, 0, 1500)
    fit <- lm(y ~ x);  predicted <- fitted(fit);  s <- sd(residuals(fit))
    std_resid <- residuals(fit) / s
    parallel_upper / parallel_lower <- predicted +/- 0.5 * s
    Outlier_upper  / Outlier_lower  <- predicted +/- 2 * s
    colors <- "#D0587E" if std_resid > 2, "#4C62AB" if std_resid < -2, "#B4EEB4" if |std_resid| < 0.5, else "grey"

Writes compare.csv (published, generated, diff for every cell). Exits non-zero unless every cell
reproduces. Run:  python replay.py
"""
import csv
import glob
import math
import sys

import numpy as np

SEED = 123
N = 1000
NSHIFT = 20
BIG = 134217728.0  # 2**27, used by R's inversion normal generator
I2_32M1 = 2.328306437080797e-10


# ---------------------------------------------------------------- R's random number generator
class RStream:
    """R's default generator: set.seed(seed) with Mersenne-Twister, Inversion, Rejection."""

    def __init__(self, seed, nwords=20000):
        s = np.uint32(seed)
        with np.errstate(over="ignore"):
            for _ in range(50):                      # initial scrambling of the seed
                s = np.uint32(69069) * s + np.uint32(1)
            key = np.empty(625, dtype=np.uint32)
            for j in range(625):                     # fill the 625 seed words (dummy[0] is mti)
                s = np.uint32(69069) * s + np.uint32(1)
                key[j] = s
        bg = np.random.MT19937()
        bg.state = {"bit_generator": "MT19937", "state": {"key": key[1:], "pos": 624}}
        self.words = bg.random_raw(nwords).astype(np.uint64)   # 32-bit words, in order
        self.pos = 0

    def unif_rand(self):
        v = float(self.words[self.pos]) * 2.3283064365386963e-10
        self.pos += 1
        if v <= 0.0:
            return 0.5 * I2_32M1
        if 1.0 - v <= 0.0:
            return 1.0 - 0.5 * I2_32M1
        return v

    def norm_rand(self):                             # INVERSION
        u = self.unif_rand()
        u = int(BIG * u) + self.unif_rand()
        return qnorm(u / BIG)

    def rnorm(self, n, mean=0.0, sd=1.0):
        return np.array([mean + sd * self.norm_rand() for _ in range(n)])

    def rbits(self, bits):
        v = 0
        for _ in range(0, bits + 1, 16):
            v = 65536 * v + int(math.floor(self.unif_rand() * 65536))
        if bits < 64:
            v &= (1 << bits) - 1
        return v

    def unif_index(self, dn):                        # rejection sampling (R >= 3.6.0)
        bits = int(math.ceil(math.log2(dn)))
        while True:
            dv = self.rbits(bits)
            if dv < dn:
                return dv

    def sample_int(self, n, k):                      # sample.int(n, k) without replacement
        x = list(range(n))
        out = []
        for _ in range(k):
            j = self.unif_index(n)
            out.append(x[j] + 1)
            n -= 1
            x[j] = x[n]
        return out


def qnorm(p):
    """R's qnorm5 (Wichura's algorithm AS 241), for 1e-17 < p < 1 - 1e-17."""
    q = p - 0.5
    if abs(q) <= 0.425:
        r = 0.180625 - q * q
        return q * (((((((r * 2509.0809287301226727 + 33430.575583588128105) * r + 67265.770927008700853) * r
                        + 45921.953931549871457) * r + 13731.693765509461125) * r + 1971.5909503065514427) * r
                     + 133.14166789178437745) * r + 3.387132872796366608) / (
            ((((((r * 5226.495278852545925 + 28729.085735721942674) * r + 39307.89580009271061) * r
                + 21213.794301586595867) * r + 5394.1960214247511077) * r + 687.1870074920579083) * r
             + 42.313330701600911252) * r + 1.0)
    r = p if q < 0 else 1.0 - p
    r = math.sqrt(-math.log(r))
    if r <= 5.0:
        r -= 1.6
        val = (((((((r * 7.7454501427834140764e-4 + 0.0227238449892691845833) * r + 0.24178072517745061177) * r
                   + 1.27045825245236838258) * r + 3.64784832476320460504) * r + 5.7694972214606914055) * r
                + 4.6303378461565452959) * r + 1.42343711074968357734) / (
            ((((((r * 1.05075007164441684324e-9 + 5.475938084995344946e-4) * r + 0.0151986665636164571966) * r
                + 0.14810397642748007459) * r + 0.68976733498510000455) * r + 1.6763848301838038494) * r
             + 2.05319162663775882187) * r + 1.0)
    else:
        raise ValueError("tail branch not needed for 27-bit inversion draws")
    return -val if q < 0 else val


# ---------------------------------------------------------------- the generating program
def generate():
    rs = RStream(SEED)
    x = rs.rnorm(N, 1000.0, 300.0)
    p1 = rs.pos
    y = 1.5 * x + rs.rnorm(N, 0.0, 200.0)
    p2 = rs.pos
    idx = np.array(rs.sample_int(N, NSHIFT)) - 1
    p3 = rs.pos
    y[idx] = y[idx] + rs.rnorm(NSHIFT, 0.0, 1500.0)
    p4 = rs.pos
    print(f"32-bit words consumed: rnorm(x) {p1}, rnorm(noise) {p2 - p1}, sample() {p3 - p2}, rnorm(shift) {p4 - p3}")
    A = np.column_stack([np.ones(N), x])
    coef = np.linalg.lstsq(A, y, rcond=None)[0]       # lm(y ~ x)
    pred = A @ coef
    res = y - pred
    s = res.std(ddof=1)
    gen = {
        "x": x, "y": y, "std_resid": res / s, "predicted": pred,
        "parallel_upper": pred + 0.5 * s, "parallel_lower": pred - 0.5 * s,
        "Outlier_lower": pred - 2 * s, "Outlier_upper": pred + 2 * s,
    }
    sr = gen["std_resid"]
    gen["colors"] = np.where(sr > 2, "#D0587E", np.where(sr < -2, "#4C62AB",
                    np.where(np.abs(sr) < 0.5, "#B4EEB4", "grey")))
    return gen, idx


def main():
    path = [p for p in glob.glob("*.csv") if p != "compare.csv"][0]
    with open(path, newline="", encoding="utf-8") as f:
        rows = list(csv.DictReader(f))
    assert len(rows) == N
    gen, idx = generate()
    perturbed = np.zeros(N, dtype=int)
    perturbed[idx] = 1

    DRAWN = ("x", "y")                                # exact at the printed 15 significant digits
    FITTED = ("std_resid", "predicted", "parallel_upper", "parallel_lower", "Outlier_lower", "Outlier_upper")
    cols = DRAWN + FITTED[:1] + FITTED[1:] + ("colors",)
    ok = {c: 0 for c in cols}
    out = []
    for i, r in enumerate(rows):
        rec = {"sheet_row": i + 2, "y_shifted_by_rnorm": int(perturbed[i])}
        for c in cols:
            if c == "colors":
                g, p = str(gen[c][i]), r[c]
                rec[c + "_published"], rec[c + "_generated"], rec[c + "_diff"] = p, g, ""
                ok[c] += int(g == p)
                continue
            p, g = float(r[c]), float(gen[c][i])
            d = p - g
            if c in DRAWN:      # half a unit of the 15th significant digit, plus 4 ulp of float noise
                tol = 0.5 * 10.0 ** (math.floor(math.log10(abs(p))) - 14) + 4 * 2.2e-16 * abs(p)
            else:               # fitted columns: agreement to 1e-12 relative (see README)
                tol = 1e-12 * max(abs(p), 1.0)
            ok[c] += int(abs(d) <= tol)
            rec[c + "_published"], rec[c + "_generated"] = r[c], repr(g)
            rec[c + "_diff"] = "0" if d == 0 else f"{d:.2e}"
        out.append(rec)

    with open("compare.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(out[0].keys()), lineterminator="\n")
        w.writeheader()
        w.writerows(out)

    for c in cols:
        kind = "text" if c == "colors" else ("exact at 15 digits" if c in DRAWN else "within 1e-12 relative")
        print(f"{c}: {ok[c]} of {N} reproduced ({kind})")
    total, n = sum(ok.values()), N * len(cols)
    print(f"y values shifted by the 20 sampled rnorm draws: rows {sorted(int(i) + 2 for i in idx)}")
    print(f"\n{total} of {n} published cells reproduced from the seed-123 R stream")
    sys.exit(0 if total == n else 1)


if __name__ == "__main__":
    main()
