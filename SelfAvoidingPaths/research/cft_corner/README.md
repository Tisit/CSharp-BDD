# Corner exponents from c = -2 (2026-11-05)

Physics-level argument plus numerical tests. Not a proof. No prior statement of it was found in a
short literature search, which does not establish novelty.

## Claim
Walks at fugacity 1 in a box are in the dense O(n->0) phase: c = -2, boundary 1-leg h = -1/8,
bulk 1-leg x = -3/16. A 90-degree corner holding a boundary operator of weight h has weight
2h - c/16 (Cardy-Peschel), so an empty corner is +1/8 and a 1-leg corner is -1/8.
Counts scale as lambda^(L^2 + bL + c) L^g with g = -(sum of corner weights) + integrated endpoints.

| walk class | g derived | published (Guttmann-Jensen 2022, Owczarek 2022) |
|---|---|---|
| polygons in square | -1/2 | -0.500 +- 0.005 |
| corner to corner (A007764) | 0 | 0.000 +- 0.005 |
| spanning | 7/4 | 1.75 +- 0.01 (assumes both ends on boundary; definition not re-read) |
| free endpoints | 31/8 = 3.875 | 3.9 +- 0.1 |

These four were known before the derivation, so they are a consistency check, not a test.

## New predictions, tested with stpaths (arbitrary s-t, validated vs OEIS and brute force)
Two-point form on the disk: Z(a,b) ~ |w'(a)|^h |w'(b)|^h |w(a)-w(b)|^(-2h).

| quantity | prediction | data (n <= 17) | status |
|---|---|---|---|
| adjacent/opposite corners | 2^(-1/8) = 0.91700 | 0.92045 at n=17; free-power fits 0.91756, 0.91722, 0.91713 (n<=15,16,17) | strong |
| near/far side midpoints | tan(pi/8)^(1/4) = 0.80224 | 0.81831 at n=17; fits 0.800-0.814 | consistent, loose |
| side-mid adjacent/opposite | 0.91700 | 0.92284 at n=17; fits unstable | consistent, loose |
| boundary profile shape | sin(th/2)^(1/4) abs(sin 2th)^(-1/16) | rms 2.68% (n=13), 2.20% (n=15), >= 4 sites from corners | good, incl. far-side dip |
| corner to far mid, g | -1/8 | local slope -0.1115 at n=19; 1/L extrapolation -0.122, 1/L^2 -0.117 | supportive, not decisive |
| mid to opposite mid, g | -1/4 | local slope -0.2195 at n=19; 1/L extrapolation -0.248, 1/L^2 -0.233 | supportive, not decisive |

n=19 (test box, res19.txt, 34 min and 5.5 GB per job) ruled out a plateau at the n=17 slopes. Slope
increments went -0.0017 then -0.0014 (far) and -0.0048 then -0.0038 (mid), a ratio near (16/18)^2,
which is what a 1/L correction gives, so the 1/L extrapolations are the better guide. The mid/far
slope ratio is 1.97 against a predicted 2. Both estimates still land slightly short of the targets,
and log corrections cannot be excluded at this size.
Polynomial-in-1/L fits of adj/opp scatter
over 0.913-0.925; the leading correction looks like L^-2.2, not 1/L.

27-term fit (fit_g.py) reproduces lambda, b, c, g ~ 0; parity term ~1e-11; with g=0 the 1/L
coefficient is also ~0 (0.0002 at K=3).

## Files
stpaths/ counter (stdin "n sr sc tr tc", arg = threads); jobs.txt/prof.txt inputs; res.txt/
prof_res.txt outputs (n=17 ~4 min per job, 5 parallel); an.py, ex.py analysis (run where res.txt is).
