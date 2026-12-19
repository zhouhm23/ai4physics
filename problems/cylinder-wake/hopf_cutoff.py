"""Rigorous harmonic cutoff from EXTERNALLY certified coefficient envelopes.

Input JSON {"R_hi":"...", "omega_lo":"...", "zones":[
  {"speed":"...", "strain":"...", "spin":"..."}, ...]}
Every number must be a string (decimal or fraction), or an integer.
The zones must jointly cover the infinite domain and parameter box.
No input envelopes are certified by this script. No third-party packages.
"""
from fractions import Fraction as F
from math import isqrt
import json
import sys


def read_num(x):
    if type(x) not in (str, int):
        raise ValueError("Supply decimals as quoted strings")
    return F(x)


def sqrt_up(x):
    y = x * 10**32
    lo = isqrt(y.numerator // y.denominator)
    return F(lo + int(lo*lo < y), 10**16)


def cutoff(data):
    R, omega = map(read_num, (data["R_hi"], data["omega_lo"]))
    zones = [tuple(read_num(c[key]) for key in ("speed", "strain", "spin"))
             for c in data["zones"]]
    if R <= 0 or omega <= 0 or not zones or any(min(c) < 0 for c in zones):
        raise ValueError("Invalid envelope")

    def ht(t):
        return max(t*R*u*u/4 + sqrt_up((s/t)**2+w*w) for u,s,w in zones)

    U, S, W = map(max, zip(*zones))
    if U < 1:
        raise ValueError("The uniform incoming speed equals one")
    h0 = U*sqrt_up(S*R) + W
    # Every candidate is an upper bound, no global optimality needed.
    grid = [F(2)**j for j in range(-30, 11)]
    t = min(grid, key=ht)
    lo, hi = t/2, 2*t
    for _ in range(52):
        a, b = (2*lo+hi)/3, (lo+2*hi)/3
        if ht(a) <= ht(b):
            hi = b
        else:
            lo = a
    t = (lo+hi)/2
    h = min(ht(t), h0)
    return {"tau":str(t), "joint_upper":str(ht(t)),
            "separate_upper":str(h0), "last_possible_k":h//omega}


if __name__ == "__main__":
    if sys.argv[1:] == ["--test"]:
        # Scalar arithmetic tests only. These are not cylinder-flow data.
        def check(zones):
            return cutoff({"R_hi":100, "omega_lo":1,
                           "zones":[dict(speed=u,strain=s,spin=w)
                                    for u,s,w in zones]})
        x = check([(1,0,0)])
        y = check([(1,1,0)])
        z = check([(2,0,0),(0,1,0)])
        if [c["last_possible_k"] for c in [x,y,z]] != [0,10,10]:
            raise ArithmeticError((x,y,z))
        if F(z["separate_upper"]) != 20:
            raise ArithmeticError(z)
        print("Arithmetic self-tests passed; no physical field verified.")
    elif len(sys.argv) == 2:
        with open(sys.argv[1], encoding="utf-8-sig") as fp:
            print(json.dumps(cutoff(json.load(fp)), indent=2))
    else:
        raise SystemExit("Use: python hopf_cutoff.py INPUT.json or --test")
