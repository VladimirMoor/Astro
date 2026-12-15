"""Сводные таблицы -2 Delta lnL(m22) по вариантам подгонки (markdown) и пределы на m22.

Запуск: <python> scripts/summarize.py > results/summary.md
"""
import json
import pathlib

import numpy as np

ROOT = pathlib.Path(__file__).resolve().parents[1]
GALS = ["Fornax", "Sculptor", "UrsaMinor", "Draco"]
VARIANTS = [("", "Основной (LOS + PM DR4, r_c свободен)"),
            ("_los", "Только лучевые скорости (контроль)"),
            ("_strict", "Строгая связь ядро-гало Schive+2014 (±0.3 dex)"),
            ("_b3", "Шире центральная анизотропия (beta0 >= -3)"),
            ("_seed7", "Другая затравка глобального поиска"),
            ("_d2", "Жёсткое априорное расстояние (±2% вместо ±5%)")]


def load(path):
    return json.loads(path.read_text()) if path.exists() else None


def curve(name, tag):
    od = ROOT / "results" / "fits"
    if tag in ("_d2",):
        prof = load(od / f"{name}_profile{tag}.json")
        base = load(od / f"{name}_baseline{tag}.json")
    elif tag == "_strict":
        prof = load(od / f"{name}_profile_strict.json")
        base = load(od / f"{name}_baseline.json")
    elif tag == "_seed7":
        prof = load(od / f"{name}_profile_seed7.json")
        base = load(od / f"{name}_baseline.json")
    else:
        prof = load(od / f"{name}_profile{tag}.json")
        base = load(od / f"{name}_baseline{tag}.json")
    if not prof:
        return None
    m = np.array(sorted(float(k) for k in prof))
    L = np.array([prof[f"{v:g}"]["lnL"] for v in m])
    ref = max(L.max(), base["nfw"]["lnL"]) if base and tag != "_strict" else L.max()
    out = dict(m=m, d=2 * (ref - L))
    if base:
        out["zhao_gamma"] = base["zhao"]["params"]["gamma"]
        out["zhao_minus_nfw"] = 2 * (base["zhao"]["lnL"] - base["nfw"]["lnL"])
    return out


def lower_limit(m, d, level):
    """Наименьшая m22, выше которой все точки сетки допустимы (d < level), и запрещённые интервалы."""
    bad = d >= level
    if not bad.any():
        return None, []
    runs, cur = [], None
    for mm, b in zip(m, bad):
        if b and cur is None:
            cur = [mm, mm]
        elif b:
            cur[1] = mm
        elif cur is not None:
            runs.append(tuple(cur))
            cur = None
    if cur is not None:
        runs.append(tuple(cur))
    return runs[0][1] if runs[0][0] == m[0] else None, runs


def main():
    for tag, title in VARIANTS:
        rows, tot, ms = [], None, None
        for n in GALS:
            c = curve(n, tag)
            if c is None:
                continue
            ms = c["m"]
            rows.append((n, c))
            tot = c["d"] if tot is None else tot + c["d"]
        if not rows:
            continue
        print(f"\n### {title}\n")
        print("| m22 | " + " | ".join(f"{v:g}" for v in ms) + " |")
        print("|---|" + "---|" * len(ms))
        for n, c in rows:
            print(f"| {n} | " + " | ".join(f"{v:.1f}" for v in c["d"]) + " |")
        t = tot - tot.min()
        print(f"| **sum ({len(rows)})** | " + " | ".join(f"**{v:.1f}**" for v in t) + " |")
        for lev, lab in ((4.0, "2σ"), (9.0, "3σ")):
            ll, runs = lower_limit(ms, t, lev)
            txt = ", ".join(f"{a:g}–{b:g}" if a != b else f"{a:g}" for a, b in runs) or "нет"
            print(f"\nИсключено по сумме на {lab} (Δχ² ≥ {lev:g}), точки сетки m22: {txt}")
        z = [(n, c["zhao_gamma"], c["zhao_minus_nfw"]) for n, c in rows if "zhao_gamma" in c]
        if z and tag in ("", "_los", "_b3", "_d2"):
            print("\nZhao (свободный наклон): " + "; ".join(f"{n} γ={g:.2f}, Δχ²(Zhao−NFW)={d:+.1f}" for n, g, d in z))


if __name__ == "__main__":
    main()


def jackknife():
    """Сумма без одной галактики и сумма с Fornax только по лучевым скоростям (подозрение на систематику PM)."""
    base = {n: curve(n, "") for n in GALS}
    m = base[GALS[0]]["m"]
    print("\n### Устойчивость к отдельным галактикам (основной вариант)\n")
    print("| сумма | " + " | ".join(f"{v:g}" for v in m) + " |")
    print("|---|" + "---|" * len(m))
    combos = [(f"без {x}", {n: base[n] for n in GALS if n != x}) for x in GALS]
    combos.append(("Fornax только LOS, остальные LOS+PM",
                   {**{n: base[n] for n in GALS if n != "Fornax"}, "Fornax": curve("Fornax", "_los")}))
    for lab, cs in combos:
        t = sum(c["d"] for c in cs.values())
        t = t - t.min()
        print(f"| {lab} | " + " | ".join(f"{v:.1f}" for v in t) + " |")


if __name__ == "__main__":
    jackknife()
