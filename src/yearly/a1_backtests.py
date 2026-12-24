"""Rolling-origin backtests of all models -> results/backtest_*.csv"""

import yearly_models as M

M.A.backtest().to_csv(M.RES / "backtest_time_series_models.csv", index=False)
M.exog_backtest().to_csv(M.RES / "backtest_supplementary_models.csv", index=False)
print("done")
