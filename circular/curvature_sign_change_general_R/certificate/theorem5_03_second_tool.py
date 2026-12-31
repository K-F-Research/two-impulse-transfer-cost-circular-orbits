# Copyright (c) 2026 Frederic G. Speyser & Kseniya Vyatkina
#
# Theorem 5: verification of step 2 with a second computer algebra system.
#
# Uses PARI/GP (through cypari) and plain integer arithmetic, on the files
# written by steps 1 and 2.
#
# The script:
#   (a) compares the factorization of Res_rho(F, W) and the resultant
#       Res_w(Gamma, dGamma/dw) at random points modulo 61-bit primes;
#   (b) counts exactly the real zeros in (1, oo) of every irreducible factor;
#   (c) gives rational isolating intervals of width 10^-30, each confirmed by
#       an exact change of sign in integer arithmetic;
#   (d) recomputes, at 200 digits, the common zeros of F and W at the three
#       exceptional values of t. Part (d) is numerical and not certified.
#
# Input: F.txt, W.txt, Gamma.txt, disc_Gamma_factors.txt, eliminant_w1.txt,
# eliminant_L0.txt.
# Output: isolating_intervals.txt.
# Requires: cypari.
# Usage: python3 theorem5_03_second_tool.py [dir]

import sys
import os
import random
from fractions import Fraction as Q
from cypari import pari

pari.allocatemem(2 * 10**9)
D = sys.argv[1] if len(sys.argv) > 1 else "."
rd = lambda f: open(os.path.join(D, f)).read().split("\n")


def poly(f):
    return {tuple(map(int, l.split()[:-1])): int(l.split()[-1]) for l in rd(f)}


F, W, G = poly("F.txt"), poly("W.txt"), poly("Gamma.txt")
L = rd("disc_Gamma_factors.txt")
cst = int(L[0].split()[1])
fac = [
    (int(l.split(";")[0].split()[1]), list(map(int, l.split(":")[1].split())))
    for l in L[1:]
]
print("PARI version", pari("version()"))
random.seed(20261228)
primes = [int(pari("nextprime(2^60+%d)" % random.randrange(2**59))) for _ in range(4)]


def ev3(P, t, w, q):
    c = {}
    for (i, j, l), v in P.items():
        c[l] = (c.get(l, 0) + v * pow(t, i, q) * pow(w, j, q)) % q
    return [c.get(l, 0) for l in range(max(c) + 1)]


def res(a, b, q):
    return int(
        pari(
            "lift(polresultant(Mod(1,%d)*Pol(%s),Mod(1,%d)*Pol(%s)))"
            % (q, a[::-1], q, b[::-1])
        )
    )


n = 0
for q in primes:
    for _ in range(50):
        t, w = random.randrange(q), random.randrange(q)
        r = res(ev3(F, t, w, q), ev3(W, t, w, q), q)
        B = (
            3 * t**3 * w**2
            - 8 * t**3 * w
            + 6 * t**3
            + 3 * t**2 * w**2
            - 8 * t**2 * w
            + 6 * t**2
            + 3 * t * w**2
            - 8 * t * w
            + 3 * w**2
        )
        De = 2 * t * t - (t * t + 1) * w * w
        Le = 2 * t * t * w - 3 * t * t + 2 * t * w - 3 * t + 2 * w
        g = sum(v * pow(t, i, q) * pow(w, j, q) for (i, j), v in G.items()) % q
        x = -34828517376 * g
        for b, e in (
            (t, 42),
            (t - 1, 30),
            (t + 1, 14),
            (t * t + 2, 1),
            (2 * t * t + 1, 1),
            (B, 36),
            (De, 8),
            (Le, 16),
            (t - w, 6),
            (w - 1, 6),
        ):
            x = x * pow(b % q, e, q) % q
        assert x % q == r
        n += 1
print("(a) Res_rho(F,W) = -c E5 E6 Gamma: %d random points, all equal" % n)
n = 0
for q in primes:
    for _ in range(50):
        t = random.randrange(q)
        c = [0] * 26
        for (i, j), v in G.items():
            c[j] = (c[j] + v * pow(t, i, q)) % q
        r = res(c, [k * c[k] % q for k in range(1, 26)], q)
        x = cst % q
        for e, co in fac:
            h = 0
            for a in reversed(co):
                h = (h * t + a) % q
            x = x * pow(h, e, q) % q
        assert x == r
        n += 1
print(
    "(a) Res_w(Gamma,dGamma/dw) = product of the stored factors: %d random values of t, all equal"
    % n
)


def isolate(co, name, out):
    P = pari("Pol(%s)" % co[::-1])
    k = int(pari("(P)->polsturm(P,[1,+oo])")(P))
    one = sum(co) == 0
    k -= one
    if len(co) > 50 or k:
        print(
            "(b) %s, irreducible factor of degree %d: %d real zeros > 1"
            % (name, len(co) - 1, k)
        )
    if not k:
        return []
    pari("default(realprecision,120)")
    rts = [x for x in pari("(P)->polrootsreal(P,[1,+oo])")(P) if x > 1]
    assert len(rts) == k
    res_ = []
    for x in rts:
        m = int(pari("(x)->floor(x*10^30)")(x))
        s = []
        for a in (m, m + 1):
            v = 0
            de = 10**30
            pw = 1
            for c in reversed(co):
                v = v * a + c * pw
                pw *= de
            s.append((v > 0) - (v < 0))
        assert s[0] * s[1] < 0
        res_.append(m)
        out.append("%s | degree %d | [%d, %d] / 10^30" % (name, len(co) - 1, m, m + 1))
    return res_


out = []
tot = []
for e, co in fac:
    if len(co) > 1:
        tot += isolate(co, "Res_w(Gamma,dGamma/dw)", out)
print("(b) total: %d zeros in (1,oo)" % len(tot))
assert len(tot) == 6
for f, nm in (("eliminant_w1.txt", "w=1"), ("eliminant_L0.txt", "L=0")):
    co = list(map(int, rd(f)[0].split()))
    P = pari("Pol(%s)" % co[::-1])
    z = []
    M = pari("(P)->factor(P)")(P)
    for i in range(int(pari("(M)->matsize(M)[1]")(M))):
        g = [int(a) for a in pari("(M,i)->Vecrev(M[i,1])")(M, i + 1)]
        z += isolate(g, nm, out)
    print("(b) %s: %d zeros in (1,oo)" % (nm, len(z)))
    assert len(z) == (1 if nm == "w=1" else 0)
    tot += z
open(os.path.join(D, "isolating_intervals.txt"), "w").write(
    "\n".join(
        [
            "# polynomial | degree of the irreducible factor | interval for t (opposite exact signs at the two ends)"
        ]
        + out
    )
    + "\n"
)
print("(c) sign changes confirmed in integer arithmetic:")
[
    print("   t in 10^-30 * [%d, +1]   R=%.6f" % (m, (m / 1e30) ** 2))
    for m in sorted(tot)
]
pari("default(realprecision,220)")
gp = lambda P, names: "+".join(
    "(%d)*%s" % (v, "*".join("%s^%d" % (n_, k_) for n_, k_ in zip(names, k)))
    for k, v in P.items()
)
pari("GG(t,w)=%s" % gp(G, "tw")) if False else None


def at(P, t):  # P(t,.,.) as a PARI polynomial in w (and r)
    d = {}
    for k, v in P.items():
        d.setdefault(k[1:], []).append((k[0], v))
    return d


for lab, m in (("first", min(tot)), ("last", sorted(tot)[-2]), ("w=1", max(tot))):
    co = {"first": None}
    t = None
    # refine t with PARI at 220 digits from the factor that has the zero
    cand = [c for e, c in fac if len(c) > 50] + [
        [int(a) for a in rd("eliminant_w1.txt")[0].split()]
    ]
    for c in cand:
        P = pari("Pol(%s)" % c[::-1])
        a, b = Q(m, 10**30), Q(m + 1, 10**30)
        va, vb = [
            pari("(P,x)->sign(subst(P,variable(P),x))")(
                P, pari("%d/%d" % (x.numerator, x.denominator))
            )
            for x in (a, b)
        ]
        if va * vb < 0:
            t = pari("(P,a,b)->solve(x=a,b,subst(P,variable(P),x*1.))")(
                P, pari("%d/10^30" % m), pari("%d/10^30" % (m + 1))
            )
            break
    mm = pari("(t)->sqrt(2*t^2/(t^2+1))")(t)
    ev = lambda P, w: [
        sum((pari(v) * t**i * w**j for (i, j, l), v in P.items() if l == ll), pari(0))
        for ll in range(max(k[2] for k in P) + 1)
    ]
    if lab == "w=1":
        w = pari(1)
    else:
        gw = [
            sum((pari(v) * t**i for (i, j), v in G.items() if j == jj), pari(0))
            for jj in range(26)
        ]
        dg = pari("(v)->my(p=Polrev(v));[p,polroots(p')]")(gw)
        w = None
        for z in dg[1]:
            x = pari("real")(z)
            if (
                abs(float(pari("imag")(z))) < 1e-60
                and 0 < x < mm
                and abs(float(pari("(p,x)->subst(p,variable(p),x)")(dg[0], x) / gw[25]))
                < 1e-60
            ):
                w = x
    fr, wr = ev(F, w), ev(W, w)
    rts = pari("(v)->polroots(Polrev(v))")(fr)
    print(
        "(d) t=%.10f w=%.10f; roots rho of F, |W| there relative to the sum of its terms, N_rho:"
        % (float(t), float(w))
    )
    for z in rts:
        val = sum((wr[k] * z**k for k in range(4)), pari(0))
        sc = sum((abs(wr[k]) * abs(z) ** k for k in range(4)), pari(0))
        N = (
            3 * t * (t - 1) * (t + 1) * z**2
            + 2 * (t**3 * (w - 1) + (w - t)) * z
            - (t - 1) * (2 * t**2 * w - 3 * t**2 + 2 * t * w - 3 * t + 2 * w)
        )
        print(
            "      rho=%.10f%+.10fi  %.1e  N_rho=%+.4g"
            % (
                float(pari("real")(z)),
                float(pari("imag")(z)),
                float(abs(val) / sc),
                float(pari("real")(N)),
            )
        )
print("DONE")
