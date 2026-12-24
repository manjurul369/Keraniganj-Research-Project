"""The 16 yearly time-series models, their combination, and the rolling-origin backtest.

Every model is a function f(series, h) that returns h forecasts for the years after the last year of the series.
A model only ever sees years up to the forecast origin.
"""

import os
import warnings

os.environ.setdefault("TF_CPP_MIN_LOG_LEVEL", "3")
import numpy as np
import pandas as pd
import statsmodels.api as sm
from scipy import stats
from sklearn.ensemble import RandomForestRegressor
from sklearn.neural_network import MLPRegressor
from sklearn.svm import SVR
from statsmodels.tsa.arima.model import ARIMA
from statsmodels.tsa.holtwinters import ExponentialSmoothing, SimpleExpSmoothing
from paths import YEARLY

warnings.filterwarnings("ignore")

VARS = ["LST", "NDVI", "NDBI"]
SENSOR_CHANGE = 2013  # first Landsat 8 year
ORIGINS = range(2015, 2025)  # first origin has three Landsat 8 years in training
H = 5  # longest lead time, years


def load(var):
    """Yearly March-May mean of LST (deg C), NDVI or NDBI."""
    return pd.read_csv(YEARLY / f"{var}.csv").set_index("Year").iloc[:, 0].astype(float)


# ------------------------------------------------------------------ forecasting models: f(series, h) -> h values
def _fill(s):  # gaps inside the training window only
    return s.reindex(range(s.index[0], s.index[-1] + 1)).interpolate()


def _yrs(s, h):
    return np.arange(s.index[-1] + 1, s.index[-1] + 1 + h)


def naive(s, h):
    return np.repeat(s.iloc[-1], h)


def mean_all(s, h):
    return np.repeat(s.mean(), h)


def era_mean(s, h):
    e = s[s.index >= SENSOR_CHANGE]
    return np.repeat((e if len(e) >= 3 else s).mean(), h)


def drift(s, h):
    return s.iloc[-1] + (s.iloc[-1] - s.iloc[0]) / (s.index[-1] - s.index[0]) * np.arange(1, h + 1)


def linear(s, h):
    b, a = np.polyfit(s.index, s, 1)
    return a + b * _yrs(s, h)


def theil_sen(s, h):
    b, a = stats.theilslopes(s, s.index)[:2]
    return a + b * _yrs(s, h)


def linear_step(s, h):
    t = s.index.values
    X = np.c_[np.ones(len(s)), t - 2012, t >= SENSOR_CHANGE]
    b = np.linalg.lstsq(X, s.values, rcond=None)[0]
    f = _yrs(s, h)
    return np.c_[np.ones(h), f - 2012, f >= SENSOR_CHANGE] @ b


def ses(s, h):
    return SimpleExpSmoothing(_fill(s).values, initialization_method="estimated").fit().forecast(h)


def holt_damped(s, h):
    return (
        ExponentialSmoothing(_fill(s).values, trend="add", damped_trend=True, initialization_method="estimated")
        .fit()
        .forecast(h)
    )


def arima(s, h):
    y = s.reindex(range(s.index[0], s.index[-1] + 1)).values  # the Kalman filter handles gaps
    best = (np.inf, None)
    d = int(sm.tsa.stattools.kpss(_fill(s), nlags="auto")[1] < 0.05)
    for p in range(3):
        for q in range(3):
            if p + q > 2:
                continue
            try:
                m = ARIMA(y, order=(p, d, q), trend="n" if d else "c").fit()
                if m.aicc < best[0]:
                    best = (m.aicc, m)
            except Exception:
                pass
    return best[1].forecast(h)


def prophet(s, h):
    import logging

    logging.getLogger("cmdstanpy").setLevel(logging.CRITICAL)
    logging.getLogger("prophet").setLevel(logging.CRITICAL)
    from prophet import Prophet

    m = Prophet(yearly_seasonality=False, weekly_seasonality=False, daily_seasonality=False)
    m.fit(pd.DataFrame({"ds": pd.to_datetime(s.index.astype(str) + "-01-01"), "y": s.values}), seed=42)
    return m.predict(pd.DataFrame({"ds": pd.to_datetime([f"{y}-01-01" for y in _yrs(s, h)])})).yhat.values


LAGS = 3


def _recursive(make):
    def f(s, h):
        y = _fill(s).values
        mu, sd = y.mean(), y.std()
        z = (y - mu) / sd
        X = np.array([z[i - LAGS : i] for i in range(LAGS, len(z))])
        m = make().fit(X, z[LAGS:])
        z = list(z)
        for _ in range(h):
            z.append(float(m.predict(np.array([z[-LAGS:]]))[0]))
        return np.array(z[-h:]) * sd + mu

    return f


random_forest = _recursive(lambda: RandomForestRegressor(300, min_samples_leaf=2, random_state=42, n_jobs=-1))
svr = _recursive(lambda: SVR(C=1.0, epsilon=0.1))
mlp = _recursive(
    lambda: MLPRegressor(hidden_layer_sizes=(16,), alpha=1.0, solver="lbfgs", max_iter=2000, random_state=42)
)


def _xgb():
    from xgboost import XGBRegressor

    return XGBRegressor(n_estimators=100, max_depth=2, learning_rate=0.05, subsample=0.8, random_state=42)


xgboost = _recursive(_xgb)


class _LSTM:
    def fit(self, X, y):
        import tensorflow as tf

        self.m = []
        for seed in (1, 2, 3):
            tf.keras.utils.set_random_seed(seed)
            m = tf.keras.Sequential([tf.keras.Input((LAGS, 1)), tf.keras.layers.LSTM(8), tf.keras.layers.Dense(1)])
            m.compile("adam", "mse")
            m.fit(X[..., None], y, epochs=100, batch_size=8, verbose=0)
            self.m.append(m)
        return self

    def predict(self, X):
        return np.mean([m(X[..., None], training=False).numpy()[:, 0] for m in self.m], 0)


lstm = _recursive(_LSTM)

MODELS = {
    "Naive (last value)": naive,
    "Long-term mean": mean_all,
    "Sensor-era mean": era_mean,
    "Drift": drift,
    "Linear trend": linear,
    "Linear trend + sensor step": linear_step,
    "Theil-Sen trend": theil_sen,
    "Exponential smoothing": ses,
    "Damped Holt": holt_damped,
    "ARIMA (AICc)": arima,
    "Prophet": prophet,
    "Random forest": random_forest,
    "XGBoost": xgboost,
    "SVR": svr,
    "MLP": mlp,
    "LSTM": lstm,
}
FAMILY = {
    **{k: "Baseline" for k in list(MODELS)[:3]},
    **{k: "Statistical" for k in list(MODELS)[3:11]},
    **{k: "Machine learning" for k in list(MODELS)[11:]},
}
FAMILY["Combination"] = "Statistical"
COMBO = ["Sensor-era mean", "Exponential smoothing", "ARIMA (AICc)", "Linear trend + sensor step"]


def backtest(variables=None, origins=None, loader=None, models=None):
    """Every model, every origin 2015-2024, 1 to 5 years ahead. Each model sees only years up to the origin."""
    rows = []
    loader = loader or load
    models = models or MODELS
    for v in variables or VARS:
        s = loader(v)
        for o in origins or ORIGINS:
            tr = s[s.index <= o]
            # forecasts start the year after the last training year, so origin = last observed year
            assert tr.index[-1] == o
            P = {k: np.asarray(f(tr, H), float) for k, f in models.items()}
            if all(k in P for k in COMBO):
                P["Combination"] = np.mean([P[k] for k in COMBO], 0)
            for k, p in P.items():
                for h in range(1, H + 1):
                    y = o + h
                    if y in s.index:
                        rows.append([v, k, o, h, y, s[y], p[h - 1], tr.mean()])
    return pd.DataFrame(
        rows, columns=["Variable", "Model", "Origin", "h", "Year", "Observed", "Predicted", "TrainMean"]
    )
