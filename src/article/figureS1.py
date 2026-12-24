"""Supplementary Figure S1: hot spot area by year, and reliability of the forecast probabilities."""

from article_figures import *

X = HS / "Hotspot_results.xlsx"
h = pd.read_excel(X, sheet_name="Hotspots by year").dropna(subset=["Year"])
c = pd.read_excel(X, sheet_name="Calibration").dropna()
f, (a, d) = plt.subplots(1, 2, figsize=(10, 4.6), layout="constrained", width_ratios=[1.35, 1])
a.axvspan(2012.5, 2025.5, color="#f1f1f1", zorder=0)
a.plot(h.Year, h["Gi* hot share %"], "o-", color=O, lw=1.8, ms=6)
a.text(2013, 22.6, "Landsat 8 onwards", color=MUT, fontsize=12)
a.set(ylim=(0, 24), ylabel="Hot spot area (% of Keraniganj)")
title(a, "a", "Hot spot area by year")
d.plot([0, 1], [0, 1], "--", color=INK, lw=1.3)
d.plot(c.Predicted, c.Observed, "o-", color=B, lw=1.8, ms=7)
d.set(xlim=(0, 1), ylim=(0, 1), xlabel="Forecast probability", ylabel="Observed frequency")
title(d, "b", "Reliability, 2016–2025")
d.text(0.52, 0.42, "Perfect reliability", rotation=0, fontsize=12, color=MUT)
[x.grid(color=G) for x in (a, d)]
[x.set_axisbelow(True) for x in (a, d)]
save(f, "Figure_S1")
