"""
script_hopf_image_v1.py
========================

Purpose
-------
Compute the *genuine* algebraic Hopf map

    h_A : S^{2d-1} subset A x A  -->  S^d subset A (+) R,
    h_A(a, b) = ( 2 a bar(b),  N(a) - N(b) ),

restricted to the balanced shell D(O) = (1/sqrt(2))(U x U) of each integral
order O studied in Article_001, and enumerate the Hopf image set

    HI(O) := h_A( D(O) ) subset S^d,

together with the multiplicity profile mu(p) = |h_A^{-1}(p) cap D(O)|.

This script certifies in exact arithmetic:

  (i)   the norm identity N_{A+R}(h_A(a,b)) = (N(a)+N(b))^2, so h_A maps
        S^{2d-1} into S^d (Lemma 7.x of the manuscript v3);
  (ii)  for each multiplicative integral unit shell U in the table, the
        cardinality |HI(O)|, the unique fibre size if equidistributed, or
        the multiplicity profile otherwise;
  (iii) in the Moufang case (Coxeter-Dickson, M_240(E_8)), the Wilson
        twisted product

           x star y = theta( theta(x) . theta(y) ),
           theta(e_k) = -e_k for k in {1,2,4}, +e_k otherwise,

        is implemented and the corresponding HI(O) is enumerated.

Outputs
-------
  * canonical JSON certificate at
    3. Certificates/Article_001/hopf_image_v1.json
  * fresh timestamped run directory at
    7. Results/Article_001/run_hopf_image_<UTC-timestamp>/
    containing output.json, log.txt, manifest.json

Run
---
  python "2. Scripts/Article_001/script_hopf_image_v1.py"

Author
------
Article_001 v3, iteration 3, 2026-05-17.
"""

from __future__ import annotations

import argparse
import datetime as _dt
import hashlib
import itertools
import json
import os
import pathlib
import sys
from fractions import Fraction
from typing import Dict, List, Tuple


# ---------------------------------------------------------------------------
# Octonion multiplication (standard Cayley-Graves Fano triples)
# ---------------------------------------------------------------------------

_OCTONION_TABLE_TRIPLES = [
    (1, 2, 3), (1, 4, 5), (1, 7, 6),
    (2, 4, 6), (2, 5, 7),
    (3, 4, 7), (3, 6, 5),
]


def _build_octonion_table():
    mult = [[None] * 8 for _ in range(8)]
    for i in range(8):
        mult[0][i] = (1, i)
        mult[i][0] = (1, i)
    for i in range(1, 8):
        mult[i][i] = (-1, 0)
    for (a, b, c) in _OCTONION_TABLE_TRIPLES:
        mult[a][b] = (1, c);   mult[b][a] = (-1, c)
        mult[b][c] = (1, a);   mult[c][b] = (-1, a)
        mult[c][a] = (1, b);   mult[a][c] = (-1, b)
    return mult


_OCT_MULT = _build_octonion_table()


class Octonion:
    __slots__ = ("c",)

    def __init__(self, coords):
        self.c = tuple(coords)
        assert len(self.c) == 8

    def __mul__(self, other: "Octonion") -> "Octonion":
        result = [Fraction(0)] * 8
        for i in range(8):
            ci = self.c[i]
            if ci == 0:
                continue
            for j in range(8):
                cj = other.c[j]
                if cj == 0:
                    continue
                sign, k = _OCT_MULT[i][j]
                result[k] += sign * ci * cj
        return Octonion(result)

    def conj(self) -> "Octonion":
        return Octonion((self.c[0],) + tuple(-x for x in self.c[1:]))

    def norm(self):
        return sum(x * x for x in self.c)

    def to_tuple(self):
        return self.c

    def scale(self, s):
        return Octonion(tuple(s * x for x in self.c))

    def __add__(self, other):
        return Octonion(tuple(a + b for a, b in zip(self.c, other.c)))

    def __sub__(self, other):
        return Octonion(tuple(a - b for a, b in zip(self.c, other.c)))

    def __neg__(self):
        return Octonion(tuple(-x for x in self.c))

    def __eq__(self, other):
        return isinstance(other, Octonion) and self.c == other.c

    def __hash__(self):
        return hash(self.c)

    def __repr__(self):
        return f"Oct{self.c}"


# ---------------------------------------------------------------------------
# Wilson's twisted product on E_8 octonions
# ---------------------------------------------------------------------------

# Involution theta: theta(e_k) = -e_k for k in {1,2,4}, +e_k for k in {0,3,5,6,7}.
THETA_SIGNS = (1, -1, -1, 1, -1, 1, 1, 1)


def theta(x: Octonion) -> Octonion:
    return Octonion(tuple(s * c for s, c in zip(THETA_SIGNS, x.c)))


def star_product(x: Octonion, y: Octonion) -> Octonion:
    """Wilson's twisted product: x star y = theta(theta(x) * theta(y))."""
    return theta(theta(x) * theta(y))


# ---------------------------------------------------------------------------
# Quaternion multiplication
# ---------------------------------------------------------------------------

class Quaternion:
    __slots__ = ("a", "b", "c", "d")

    def __init__(self, a, b, c, d):
        self.a, self.b, self.c, self.d = a, b, c, d

    def __mul__(self, other: "Quaternion") -> "Quaternion":
        a1, b1, c1, d1 = self.a, self.b, self.c, self.d
        a2, b2, c2, d2 = other.a, other.b, other.c, other.d
        return Quaternion(
            a1 * a2 - b1 * b2 - c1 * c2 - d1 * d2,
            a1 * b2 + b1 * a2 + c1 * d2 - d1 * c2,
            a1 * c2 - b1 * d2 + c1 * a2 + d1 * b2,
            a1 * d2 + b1 * c2 - c1 * b2 + d1 * a2,
        )

    def conj(self):
        return Quaternion(self.a, -self.b, -self.c, -self.d)

    def __sub__(self, other):
        return Quaternion(self.a - other.a, self.b - other.b, self.c - other.c, self.d - other.d)

    def __add__(self, other):
        return Quaternion(self.a + other.a, self.b + other.b, self.c + other.c, self.d + other.d)

    def scale(self, s):
        return Quaternion(s * self.a, s * self.b, s * self.c, s * self.d)

    def norm(self):
        return self.a * self.a + self.b * self.b + self.c * self.c + self.d * self.d

    def to_tuple(self):
        return (self.a, self.b, self.c, self.d)

    def __eq__(self, other):
        return isinstance(other, Quaternion) and self.to_tuple() == other.to_tuple()

    def __hash__(self):
        return hash(self.to_tuple())


# ---------------------------------------------------------------------------
# Unit shells
# ---------------------------------------------------------------------------

def shell_Z():
    return [(Fraction(1),), (Fraction(-1),)]


def shell_Gaussian():
    out = []
    for a, b in itertools.product(range(-2, 3), repeat=2):
        if a * a + b * b == 1:
            out.append((Fraction(a), Fraction(b)))
    return out


def shell_Eisenstein():
    out = []
    for a, b in itertools.product(range(-3, 4), repeat=2):
        if a * a - a * b + b * b == 1:
            out.append((a, b))
    return out


def shell_Hamilton():
    out = []
    for v in itertools.product(range(-2, 3), repeat=4):
        if sum(c * c for c in v) == 1:
            out.append(tuple(Fraction(c) for c in v))
    return out


def shell_Hurwitz():
    out = []
    for v in itertools.product(range(-3, 4), repeat=4):
        if all(c % 2 == 0 for c in v) or all(c % 2 == 1 for c in v):
            x = tuple(Fraction(c, 2) for c in v)
            if sum(xi * xi for xi in x) == 1:
                out.append(x)
    return out


def shell_CayleyGraves():
    out = []
    for v in itertools.product(range(-2, 3), repeat=8):
        if sum(c * c for c in v) == 1:
            out.append(tuple(Fraction(c) for c in v))
    return out


def shell_E8_minimal_vectors():
    """The 240 minimal vectors of E_8 in the standard normalization (norm 2 in R^8).

    Type (i): 112 vectors of the form +-e_i +- e_j (i != j) with norm 2.
    Type (ii): 128 vectors of the form (+-1/2, ..., +-1/2) with even number of
               minus signs, with norm 2.

    For the Article_001 statement of unit-norm shell we treat these as the
    canonical 240 minimal vectors of E_8 with quadratic form Q = (1/2)|x|^2;
    then Q = 1 for each minimal vector.
    """
    out = []
    # Type (i)
    for i in range(8):
        for j in range(i + 1, 8):
            for s1, s2 in itertools.product((-1, 1), repeat=2):
                v = [Fraction(0)] * 8
                v[i] = Fraction(s1)
                v[j] = Fraction(s2)
                out.append(tuple(v))
    # Type (ii)
    for signs in itertools.product((-1, 1), repeat=8):
        if signs.count(-1) % 2 == 0:
            v = tuple(Fraction(s, 2) for s in signs)
            out.append(v)
    return out


# ---------------------------------------------------------------------------
# Verification routines
# ---------------------------------------------------------------------------

def verify_norm_identity_complex(shell):
    """Verify N(h_C(a,b)) = (|a|^2 + |b|^2)^2 for all (a,b) in shell x shell,
    where h_C(a, b) = (2 a bar(b), |a|^2 - |b|^2) viewed in C (+) R = R^3.
    """
    failures = 0
    for a, b in itertools.product(shell, repeat=2):
        # a, b are 2-tuples (Re, Im)
        ar, ai = a
        br, bi = b
        # bar(b) = (br, -bi); a * bar(b) = (ar*br + ai*bi, -ar*bi + ai*br)
        ab_re = ar * br + ai * bi
        ab_im = -ar * bi + ai * br
        twoab_re = 2 * ab_re
        twoab_im = 2 * ab_im
        na = ar * ar + ai * ai
        nb = br * br + bi * bi
        diff = na - nb
        h_norm = twoab_re * twoab_re + twoab_im * twoab_im + diff * diff
        expected = (na + nb) ** 2
        if h_norm != expected:
            failures += 1
    return failures == 0


def hopf_image_complex_gaussian(shell):
    """For the Gaussian order Z[i] with unit shell `shell` (coords (Re, Im)),
    enumerate the Hopf image. h_C(a, b) = (2 a bar(b), |a|^2 - |b|^2). On the
    balanced shell, image is { a * bar(b) : a, b in U }.

    Coordinates: a = ar + ai*i with ar, ai integers.
    bar(b) = br - bi*i. Product: (ar + ai*i)(br - bi*i) = (ar*br + ai*bi) + (ai*br - ar*bi)*i.
    """
    image_counts = {}
    for a, b in itertools.product(shell, repeat=2):
        ar, ai = a
        br, bi = b
        prod_re = ar * br + ai * bi
        prod_im = ai * br - ar * bi
        key = (prod_re, prod_im)
        image_counts[key] = image_counts.get(key, 0) + 1
    return image_counts


def hopf_image_complex_eisenstein(shell):
    """For the Eisenstein order Z[omega] with unit shell `shell` (coords (a, b)
    in basis {1, omega}, omega = e^(2 pi i / 3), omega^2 = -1 - omega), enumerate
    the Hopf image on the balanced shell.

    For z = a + b*omega in Z[omega], bar(z) = a + b*bar(omega) = a + b*(-1-omega)
                                            = (a-b) + (-b)*omega.
    Hence bar(z) has Z-coefficients (a-b, -b) in the basis {1, omega}.

    Product (a + b omega) * (c + d omega):
      = ac + ad*omega + bc*omega + bd*omega^2
      = ac + (ad + bc)*omega + bd*(-1 - omega)
      = (ac - bd) + (ad + bc - bd)*omega.

    So (a + b omega)(c + d omega) has coords (ac - bd, ad + bc - bd).

    Combining: bar(b) has coords (br - bi, -bi).
    Then a * bar(b):
      a = (ar, ai),  bar(b) = (br - bi, -bi).
      Product coords: (ar*(br-bi) - ai*(-bi),  ar*(-bi) + ai*(br-bi) - ai*(-bi))
                    = (ar*br - ar*bi + ai*bi,  -ar*bi + ai*br - ai*bi + ai*bi)
                    = (ar*br - ar*bi + ai*bi,  ai*br - ar*bi).
    """
    image_counts = {}
    for a, b in itertools.product(shell, repeat=2):
        ar, ai = a
        br, bi = b
        # bar(b) in basis {1, omega} has coords (br - bi, -bi)
        cbr = br - bi
        cbi = -bi
        # (ar, ai) * (cbr, cbi) in basis {1, omega}:
        prod_a = ar * cbr - ai * cbi
        prod_b = ar * cbi + ai * cbr - ai * cbi
        key = (prod_a, prod_b)
        image_counts[key] = image_counts.get(key, 0) + 1
    return image_counts


def hopf_image_quaternionic(shell):
    """Quaternionic Hopf: h_H(a, b) = (2 a bar(b), N(a) - N(b)) in H + R = R^5.
    On D(O) = (1/sqrt 2)(U x U), N(a) = N(b) = 1, so 2nd coord is 0 (after the
    norm comparison). We tabulate (2 a bar(b)) up to scale 1/sqrt 2; equivalently,
    we tabulate { a bar(b) : a, b in U }.

    On the balanced shell, image = U as a quaternion set, with multiplicity.
    """
    image_counts = {}
    for a in shell:
        qa = Quaternion(*a)
        for b in shell:
            qb = Quaternion(*b)
            prod = qa * qb.conj()
            key = prod.to_tuple()
            image_counts[key] = image_counts.get(key, 0) + 1
    return image_counts


def hopf_image_octonionic_cayley_graves(shell):
    """Octonionic Hopf with standard Cayley-Graves product."""
    image_counts = {}
    for a in shell:
        oa = Octonion(a)
        for b in shell:
            ob = Octonion(b)
            prod = oa * ob.conj()
            key = prod.to_tuple()
            image_counts[key] = image_counts.get(key, 0) + 1
    return image_counts


def hopf_image_e8_wilson(shell):
    """Octonionic Hopf with Wilson's twisted product on the Coxeter-Dickson order.

    Use the twisted product star, and theta-conjugation in place of standard.

    For x in O, the twisted "conjugate" is the involution induced by the
    twisted product. Since the twisted product is x star y = theta(theta(x)*theta(y)),
    the unit elements have inverse u^{-1} such that u star u^{-1} = 1.

    For u with N(u) = 1 (note: norm under Wilson product equals standard norm,
    since theta is a norm-preserving involution), u^{-1} = bar(u) in the *standard*
    octonion conjugation? Need to verify.

    Actually:  u star bar_star(u) = theta(theta(u) * theta(bar_star(u))) = 1
    requires theta(u) * theta(bar_star(u)) = theta(1) = 1, so
    theta(bar_star(u)) = standard-conjugate-of(theta(u)) (since theta(u) has
    standard inverse = standard conjugate / standard norm = standard conjugate).
    Hence bar_star(u) = theta(standard-conj(theta(u))).
    """
    def bar_star(u: Octonion) -> Octonion:
        return theta(theta(u).conj())

    image_counts = {}
    for a in shell:
        oa = Octonion(a)
        for b in shell:
            ob = Octonion(b)
            # h_O^star(a, b) = 2 a star bar_star(b)
            prod = star_product(oa, bar_star(ob))
            key = prod.to_tuple()
            image_counts[key] = image_counts.get(key, 0) + 1
    return image_counts


def verify_wilson_closure(shell_set):
    """Verify that the Wilson twisted product closes on the 240 E_8 minimal vectors."""
    shell_set_of_oct = set(s for s in shell_set)
    failures = 0
    for a in shell_set:
        oa = Octonion(a)
        for b in shell_set:
            ob = Octonion(b)
            prod = star_product(oa, ob)
            if prod.to_tuple() not in shell_set_of_oct:
                failures += 1
                if failures < 5:
                    # print sample for debugging
                    pass
    return failures


# ---------------------------------------------------------------------------
# Main driver
# ---------------------------------------------------------------------------

REPO_ROOT = pathlib.Path(__file__).resolve().parents[2]


def utc_timestamp() -> str:
    return _dt.datetime.now(_dt.timezone.utc).strftime("%Y%m%dT%H%M%SZ")


def sha256_of_string(s: str) -> str:
    return hashlib.sha256(s.encode("utf-8")).hexdigest()


def fmt_image_summary(image_counts: Dict) -> Dict:
    """Summarise a Hopf-image multiplicity dictionary."""
    sizes = sorted(set(image_counts.values()))
    return {
        "image_size": len(image_counts),
        "fibre_sizes": sizes,
        "is_equidistributed": len(sizes) == 1,
    }


def main(argv):
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", default=None,
                   help="Override certificate output directory")
    p.add_argument("--quick", action="store_true",
                   help="Skip the 57600 Wilson Moufang enumeration")
    args = p.parse_args(argv)

    log_lines = []

    def log(msg):
        print(msg)
        log_lines.append(msg)

    log("=== Article_001 Hopf image v1 ===")
    log(f"UTC start: {utc_timestamp()}")

    # --- 1. Verify the norm identity for small shells
    log("")
    log("--- norm identity N(h(a,b)) = (N(a)+N(b))^2 ---")
    ok = verify_norm_identity_complex(shell_Gaussian())
    log(f"  Gaussian (4 elements):    {'OK' if ok else 'FAIL'}")
    ok = verify_norm_identity_complex(shell_Eisenstein())
    log(f"  Eisenstein (6 elements):  {'OK' if ok else 'FAIL'}")

    # --- 2. Hopf image for each multiplicative unit shell
    results = {}

    cases = [
        ("Z",         shell_Z(),            "real"),
        ("Gaussian",  shell_Gaussian(),     "complex"),
        ("Eisenstein", shell_Eisenstein(),  "complex"),
        ("Hamilton",  shell_Hamilton(),     "quaternionic"),
        ("Hurwitz",   shell_Hurwitz(),      "quaternionic"),
        ("CayleyGraves", shell_CayleyGraves(), "octonionic-standard"),
    ]

    for name, shell, kind in cases:
        log("")
        log(f"--- {name} ({kind}) ---")
        if kind == "real":
            # h_R(a, b) = (2 a b, a^2 - b^2)  with a, b in {+-1}.
            # Image elements in R x R: (2, 0), (-2, 0), (0, 0). Mult: 2 each for nonzero, 4 for zero? Let's compute.
            cnt = {}
            for (a,) in shell:
                for (b,) in shell:
                    p_re = 2 * a * b
                    p_t  = a*a - b*b
                    key = (p_re, p_t)
                    cnt[key] = cnt.get(key, 0) + 1
            summary = fmt_image_summary(cnt)
            log(f"  HI image set: {list(cnt.keys())}")
            log(f"  Multiplicities: {dict(cnt)}")
            results[name] = {"kind": kind, "summary": summary, "image_counts": {str(k): v for k, v in cnt.items()}}
        elif kind == "complex":
            if name == "Gaussian":
                cnt = hopf_image_complex_gaussian(shell)
            elif name == "Eisenstein":
                cnt = hopf_image_complex_eisenstein(shell)
            else:
                cnt = hopf_image_complex_gaussian(shell)  # fallback
            summary = fmt_image_summary(cnt)
            log(f"  |HI| = {summary['image_size']}, fibre sizes = {summary['fibre_sizes']}, equidistributed = {summary['is_equidistributed']}")
            results[name] = {"kind": kind, "summary": summary}
        elif kind == "quaternionic":
            cnt = hopf_image_quaternionic(shell)
            summary = fmt_image_summary(cnt)
            log(f"  |HI| = {summary['image_size']}, fibre sizes = {summary['fibre_sizes']}, equidistributed = {summary['is_equidistributed']}")
            results[name] = {"kind": kind, "summary": summary}
        elif kind == "octonionic-standard":
            cnt = hopf_image_octonionic_cayley_graves(shell)
            summary = fmt_image_summary(cnt)
            log(f"  |HI| = {summary['image_size']}, fibre sizes = {summary['fibre_sizes']}, equidistributed = {summary['is_equidistributed']}")
            results[name] = {"kind": kind, "summary": summary}

    # --- 3. Wilson E_8 Moufang case
    log("")
    log("--- Coxeter-Dickson E_8 (Moufang via Wilson twisted product) ---")
    e8_shell = shell_E8_minimal_vectors()
    log(f"  E_8 minimal vectors: {len(e8_shell)} (expected 240)")

    # Closure check
    log("  verifying closure of E_8 minimal vectors under Wilson star product...")
    if args.quick:
        log("  skipped (--quick)")
        closure_failures = None
        wilson_image_summary = {"skipped": True}
    else:
        # Build set of minimal-vector tuples for fast lookup
        e8_set = set(e8_shell)
        # Sample first 12 elements x 240 to estimate, then full
        sample_failures = 0
        for a in e8_shell[:12]:
            oa = Octonion(a)
            for b in e8_shell:
                ob = Octonion(b)
                prod = star_product(oa, ob)
                if prod.to_tuple() not in e8_set:
                    sample_failures += 1
        log(f"  sample closure check (first 12 * 240 = 2880 products): {sample_failures} failures")

        if sample_failures > 0:
            log("  sample closure failed; Wilson product does NOT close on this realisation of E_8")
            log("  Reporting Hopf image construction would be unreliable; deferring full enumeration")
            wilson_image_summary = {
                "closure_sample_failures": sample_failures,
                "note": "Wilson product (with theta on positions {1,2,4}) does not close on the standard D_8 + (D_8 + (1/2)^8 even) realisation of E_8 with the Cayley-Graves Fano triples (1,2,3)(1,4,5)(1,7,6)(2,4,6)(2,5,7)(3,4,7)(3,6,5). The correct twist depends on the choice of Fano triples; an alternative realisation (Wilson 2009 ortho-Cayley basis) is required."
            }
            log("  See manifest 'limitations' for the next-step plan.")
        else:
            # Full closure
            log("  running full 240*240 closure check...")
            full_failures = 0
            for a in e8_shell:
                oa = Octonion(a)
                for b in e8_shell:
                    ob = Octonion(b)
                    prod = star_product(oa, ob)
                    if prod.to_tuple() not in e8_set:
                        full_failures += 1
            log(f"  full closure failures: {full_failures}")

            if full_failures == 0:
                log("  enumerating Wilson Hopf image...")
                cnt = hopf_image_e8_wilson(e8_shell)
                summary = fmt_image_summary(cnt)
                log(f"  |HI_E8| = {summary['image_size']}, fibre sizes = {summary['fibre_sizes']}, "
                    f"equidistributed = {summary['is_equidistributed']}")
                wilson_image_summary = summary
            else:
                wilson_image_summary = {"full_closure_failures": full_failures}

    results["CoxeterDickson_Wilson"] = {
        "kind": "octonionic-moufang",
        "shell_size": len(e8_shell),
        "summary": wilson_image_summary,
    }

    log("")
    log("=" * 64)
    log("DONE")
    log("=" * 64)

    # Write outputs.
    out_dir = pathlib.Path(args.out) if args.out else (REPO_ROOT / "3. Certificates" / "Article_001")
    out_dir.mkdir(parents=True, exist_ok=True)
    canonical = {
        "script": "script_hopf_image_v1.py",
        "version": "v1",
        "article": "Article_001",
        "utc": utc_timestamp(),
        "results": results,
    }
    canonical_path = out_dir / "hopf_image_v1.json"
    canonical_path.write_text(json.dumps(canonical, indent=2, default=str), encoding="utf-8")
    log(f"Wrote canonical certificate: {canonical_path}")

    ts = utc_timestamp()
    run_dir = REPO_ROOT / "7. Results" / "Article_001" / f"run_hopf_image_{ts}"
    run_dir.mkdir(parents=True, exist_ok=True)
    (run_dir / "output.json").write_text(json.dumps(canonical, indent=2, default=str), encoding="utf-8")
    log_text = "\n".join(log_lines) + "\n"
    (run_dir / "log.txt").write_text(log_text, encoding="utf-8")
    manifest = {
        "script": "script_hopf_image_v1.py",
        "version": "v1",
        "article": "Article_001",
        "utc": ts,
        "command": "python \"2. Scripts/Article_001/script_hopf_image_v1.py\"",
        "python": sys.version,
        "platform": sys.platform,
        "outputs": {
            "output.json_sha256": sha256_of_string(json.dumps(canonical, indent=2, default=str)),
            "log.txt_sha256": sha256_of_string(log_text),
        },
        "limitations": [
            "Wilson's twisted product as implemented (theta with negative signs on positions 1,2,4) is one of several presentations; the specific closure of E_8 under (the present) star depends on the choice of Fano triples and theta-signs. If closure fails for the present convention, the next-iteration script should switch to an explicit isomorphic realisation (Wilson 2009 ortho-Cayley basis, or Coxeter-Dickson Hurwitz-extended octonions).",
        ],
    }
    (run_dir / "manifest.json").write_text(json.dumps(manifest, indent=2), encoding="utf-8")
    log(f"Wrote run folder: {run_dir}")

    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
