"""Sensitivity of the plant output to ambient temperature, on the stream that each reference case delivers at its horizon.

    python ambient.py      -> results/AM_ambient.json   (prints the table)

Post-processing of results/DT_types.json and results/DT_summary.json: no simulation is run. Liquid streams go to the binary plant
(GEOPHIRES practical correlation) at 25, 35 and 45 C ambient in place of the 15 C of the reference conditions; two-phase and steam
streams go to the flash or steam plant with the condenser at 50 C in place of 40 C. Each output is given as a share of the gross
output of the case at the reference conditions. The cyclic cases (types 12 and 13) and the cases that give no electricity are left out.
"""
from __future__ import annotations

import math

import CoolProp.CoolProp as CP

from common import save, load
from aharrsim import plant

AMBIENT_C = (25.0, 35.0, 45.0)
CONDENSER_C = 50.0


def label(tid):
    return "3b" if tid == 3.5 else ("14b" if tid == 14.5 else str(int(tid)))


def main():
    R = {float(r["id"]): r for r in load("DT_types")}
    S = {float(r["id"]): r for r in load("DT_summary")}
    rows = []
    for t in sorted(S):
        s, r = S[t], R[t]
        if not s.get("gross_last_MWe") or t in (12, 13):
            continue
        k = "1" if t == 17 else str(s["horizon"])              # the heat store is evaluated in year 1, when it still generates
        rec = r["T_out"].get(k) or r["T_out"].get(k + ".0")
        if rec is None or rec.get("h") is None:
            continue
        m = r["assumptions"].get("mdot")
        m = m[0] if isinstance(m, list) else m
        if t == 15:
            m = 8 * r["assumptions"]["mdot_per_well"]
        if t == 17:
            m = 20.0
        h, p = rec["h"], rec["p_MPa"] * 1e6
        if t == 17:
            h = CP.PropsSI("H", "T", rec["T_C"] + 273.15, "P", p, "Water")
        base = s["gross_first_MWe"] if t == 17 else s["gross_last_MWe"]
        row = dict(id=t, label=label(t), plant=s["plant"], T_C=rec.get("T_C"), mdot=m, base_MWe=base)
        if "binary" in s["plant"]:
            row["binary_share"] = {}
            for Ta in AMBIENT_C:
                W = plant.orc_practical(m, h, p, Ta)["W_net"] / 1e6
                row["binary_share"][f"{Ta:.0f}"] = W / base
        else:
            x = CP.PropsSI("Q", "H", h, "P", p, "Water")
            if x >= 1.0 or h > CP.PropsSI("H", "P", p, "Q", 1, "Water"):
                W = plant.dry_steam(m, h, p, T_cond_C=CONDENSER_C)["W_net"] / 1e6
            else:
                W = max(plant.flash(m, h, p, T_cond_C=CONDENSER_C)["W_net"], plant.flash(m, h, p, T_cond_C=CONDENSER_C, double=True)["W_net"]) / 1e6
            row["condenser_share"] = W / base
        rows.append(row)

    fall = {f"{Ta:.0f}": sorted(1 - r["binary_share"][f"{Ta:.0f}"] for r in rows if "binary_share" in r) for Ta in AMBIENT_C}
    cond = sorted(1 - r["condenser_share"] for r in rows if "condenser_share" in r)
    out = dict(note="share of the gross output at the reference conditions (15 C ambient, 40 C condenser), on the horizon stream of each case",
               rows=rows,
               binary_fall_range={k: [v[0], v[-1]] for k, v in fall.items()},
               condenser_fall_range=[cond[0], cond[-1]])
    save("AM_ambient", out)
    print(f"{'case':>5} {'plant':<36} {'T (C)':>7} {'base MWe':>9}   25 C   35 C   45 C   cond 50 C")
    for r in rows:
        b = r.get("binary_share")
        cells = "  ".join(f"{100 * b[k]:5.1f}" for k in ("25", "35", "45")) if b else " " * 19
        c = f"{100 * r['condenser_share']:9.1f}" if "condenser_share" in r else ""
        T = r["T_C"] if r["T_C"] is not None and math.isfinite(r["T_C"]) else float("nan")
        print(f"{r['label']:>5} {r['plant']:<36} {T:7.1f} {r['base_MWe']:9.3f}  {cells} {c}")
    print("binary output lower by (per cent, smallest to largest):", {k: [round(100 * v[0], 1), round(100 * v[1], 1)] for k, v in out["binary_fall_range"].items()})
    print("flash and steam output lower by (per cent):", [round(100 * x, 1) for x in out["condenser_fall_range"]])


if __name__ == "__main__":
    main()
