"""The table of every M done: reads centre/*.json, prints the table and the tallies, writes centre.json.
Run time: 1 second."""
import json
import os
from fractions import Fraction

import lib5

rows = []
for name in os.listdir("centre"):
    rows.append(json.load(open(os.path.join("centre", name))))
rows.sort(key=lambda r: Fraction(r["M"]))
est = [r for r in rows if r.get("established")]
print(" M      conductor   factored                                   open prime: factor      Gamma sign bits  L(5/2)     L(3)     controls")
for r in rows:
    if not r.get("established"):
        print(f" {r['M']:5s}  not established ({r.get('bits')} bits at N = {r['N']})")
        continue
    op = f"{r['open_prime']}^{r['exp_open']}: {r['factor_open']}" if (r["exp_open"] or r["open_prime"] != 2) else "-"
    ctl = [v for v in r.get("controls", {}).values() if v != -999]
    print(f" {r['M']:5s} {r['N']:10d}   {r['N_factored']:42s} {op:23s} {r['gamma']}     {r['sign']:+d}   {r.get('bits_at_38_digits') or r['bits']:3d}  "
          f"{r['centre'][0]:8.5f}  {r['L3']:8.5f}   {sum(v < 20 for v in ctl)} of {len(ctl)} fail")
D = lambda M: (M * M - 4) * (M * M - 36) * (M * M - 100)
gam = sum((r["gamma"] == "A") == (D(Fraction(r["M"])) > 0) for r in est)
tested_gamma = sum("other_gamma" in r.get("controls", {}) for r in est)
ev = [(r["M"], p, n) for r in est for p, n in r["even_power"].items()]
ev_ctl = [(r["M"], k, v) for r in est for k, v in r.get("controls", {}).items() if k.startswith("other_fifth") or k == "plain_rule"]
print(f"\nfunctional equation established: {len(est)} of {len(rows)} M tried")
print(f"sign +: {sum(r['sign'] == 1 for r in est)} of {len(est)};  no zero at s = 5/2: {sum(r['order'] == 0 for r in est)} of {len(est)}")
print(f"Gamma factor follows the sign of (M^2-4)(M^2-36)(M^2-100): {gam} of {len(est)} (the other factor tested and failing at {tested_gamma})")
print(f"even-power primes that are good with the predicted number: {len(ev)} cases in {len(set(m for m, _, _ in ev))} M: {ev}")
print(f"controls on the even-power rule (plain rule, other sign) that fail: {sum(v < 20 for _, _, v in ev_ctl if v != -999)} of {sum(v != -999 for _, _, v in ev_ctl)}")
ctl = [v for r in est for k, v in r.get("controls", {}).items() if v != -999]
print(f"all controls that fail (< 20 bits): {sum(v < 20 for v in ctl)} of {len(ctl)}; largest {max(ctl)} bits")
A = [r for r in est if r["gamma"] == "A"]
Bt = [r for r in est if r["gamma"] == "B"]
print(f"L(2) = 0 with Gamma_R(s-2): {sum(abs(r['L2']) < 1e-12 for r in A)} of {len(A)};  L(2) > 0 with Gamma_R(s-1): {sum(r['L2'] > 1e-6 for r in Bt)} of {len(Bt)}")
print(f"L(5/2) > 0: {sum(r['centre'][0] > 0 for r in est)} of {len(est)}; smallest {min(r['centre'][0] for r in est):.5f} at M = {min(est, key=lambda r: r['centre'][0])['M']}")
json.dump(rows, open("centre.json", "w"), indent=1)
if "--md" in __import__("sys").argv:
    print()
    print("| M | conductor | at 2 or at the open prime | Gamma_R | sign | bits | L(5/2) | L(3) | even-power primes (number given back) |")
    print("|---|---|---|---|---|---|---|---|---|")
    for r in est:
        f = r["N_factored"].strip("[]").split("; ")
        fac = " · ".join((a.split(", ")[0] + ("^" + a.split(", ")[1] if a.split(", ")[1] != "1" else "")) for a in f)
        op = "good" if (r["open_prime"] == 2 and not r["exp_open"]) else f"{r['open_prime']}^{r['exp_open']}, {len(r['factor_open']) - 1} number{'s' if len(r['factor_open']) != 2 else ''}"
        ev = ", ".join(f"{p} ({'+' if n['fifth'] > 0 else '−'}{int(p) ** 2})" for p, n in r["even_power"].items()) or "none"
        print(f"| {r['M']} | {r['N']} = {fac} | {op} | {'s−2' if r['gamma'] == 'A' else 's−1'} | + | {r.get('bits_at_38_digits') or r['bits']} | {r['centre'][0]:.6f} | {r['L3']:.6f} | {ev} |")

