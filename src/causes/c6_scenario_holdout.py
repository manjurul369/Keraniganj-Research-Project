"""Time hold-out for the scenario models: fit on 1995, 2005, 2015 only; predict the 2015-2025 change in LST anomaly from land-cover change."""

from scenarios import *

tr = T[T.Year < 2025]
cnt = tr
w2 = (
    cnt[V + ["LST"]]
    - cnt[V + ["LST"]].groupby(cnt.id).transform("mean")
    - cnt[V + ["LST"]].groupby(cnt.Year).transform("mean")
    + cnt[V + ["LST"]].mean()
)
b = np.linalg.lstsq(w2[V], w2.LST, rcond=None)[0]
m = xgb.XGBRegressor(**XP).fit(tr[V], tr.LST)
a, c = [T[T.Year == y].set_index("id").sort_index() for y in (2015, 2025)]
obs = c.LST - a.LST
rows = []
for n, p in (
    ("Same-cell (fixed effects)", (c[V] - a[V]) @ b),
    ("XGBoost", pd.Series(m.predict(c[V]) - m.predict(a[V]), a.index)),
    ("No change", obs * 0),
):
    p = p - p.mean() + obs.mean() if n != "No change" else p
    rows.append(
        {
            "Model": n,
            "Correlation": np.corrcoef(p, obs)[0, 1] if n != "No change" else np.nan,
            "R2": r2_score(obs, p),
            "MAE C": mean_absolute_error(obs, p),
            "Slope observed~predicted": np.polyfit(p, obs, 1)[0] if n != "No change" else np.nan,
        }
    )
R = pd.DataFrame(rows)
R.to_csv(RES / "scenario_holdout.csv", index=False)
print(R.round(3).to_string())
