"""Generate test/reference.txt with gs-quant's results on the series in data/.

Usage:  python tools/make_reference.py PATH_TO_gs-quant [output]

Each result is written as two lines, "name.d n d1 ... dn" (dates as days since
1970-01-01) and "name.v n v1 ... vn"; scalars as one line "name n v".
data/prices.csv holds prices of GOOG, AAPL, XOM and SPY on the last 800 dates where
all have prices in PyPortfolioOpt's test data (tests/resources/stock_prices.csv and
spy_prices.csv); it is recreated from those files, copied to data/, if it is missing.
"""
import datetime as dt
import os
import sys
import warnings

import numpy as np
import pandas as pd

src = sys.argv[1] if len(sys.argv) > 1 else "../gs-quant"
sys.path.insert(0, os.path.abspath(src))
warnings.filterwarnings("ignore")

import gs_quant.timeseries as ts  # noqa: E402
from gs_quant.timeseries import Window  # noqa: E402
from gs_quant.timeseries.analysis import LagMode, FillMethod, FillFrequency, ThresholdType  # noqa
from gs_quant.timeseries.algebra import FilterOperator  # noqa: E402
from gs_quant.timeseries.datetime import (AggregateFunction, AggregatePeriod, Extrapolate,  # noqa
                                          SpliceAdjust, SpliceAnchor)
from gs_quant.timeseries.helper import Interpolate, Returns, SeriesType, CurveType  # noqa
from gs_quant.timeseries.technicals import SeasonalModel, Frequency  # noqa: E402
from gs_quant.datetime import DayCountConvention  # noqa: E402
from gs_quant.datetime.date import PaymentFrequency  # noqa: E402

here = os.path.dirname(os.path.abspath(__file__))
data = os.path.join(here, "..", "data")
out_name = sys.argv[2] if len(sys.argv) > 2 else os.path.join(here, "..", "test", "reference.txt")
EPOCH = pd.Timestamp("1970-01-01")
lines = []


def D(x):
    """the series with datetime.date labels, which some gs-quant functions need for tenors"""
    y = x.copy()
    y.index = y.index.date
    return y


def days(index):
    return [(pd.Timestamp(d) - EPOCH).days for d in index]


def put(name, x):
    if isinstance(x, pd.Series):
        lines.append(f"{name}.d {len(x)} " + " ".join(str(d) for d in days(x.index)))
        lines.append(f"{name}.v {len(x)} " + " ".join(repr(float(v)) for v in x.values))
    else:
        a = np.atleast_1d(np.asarray(x, dtype=float)).ravel()
        lines.append(f"{name} {a.size} " + " ".join(repr(float(v)) for v in a))


prices_file = os.path.join(data, "prices.csv")
if not os.path.exists(prices_file):
    stock = pd.read_csv(os.path.join(data, "stock_prices.csv"), parse_dates=True, index_col="date")
    spy = pd.read_csv(os.path.join(data, "spy_prices.csv"), parse_dates=True, index_col="date")
    df = stock[["GOOG", "AAPL", "XOM"]].join(spy, how="inner").dropna().iloc[-800:]
    df.round(6).to_csv(prices_file, index_label="date")
df = pd.read_csv(prices_file, parse_dates=True, index_col="date")
s = df["AAPL"]
g = df["GOOG"]
xom = df["XOM"]
spy = df["SPY"]
r = s.pct_change().dropna()
# a series with gaps (NaN values), used by the fill and NaN tests
sn = s.copy()
sn.iloc[[3, 4, 10, 50, 51, 52, 200]] = np.nan
sn.to_frame("AAPL_NAN").to_csv(os.path.join(data, "aapl_nan.csv"), index_label="date")
# monthly series (month ends)
m = s.resample("ME").last()
m.to_frame("AAPL_M").to_csv(os.path.join(data, "aapl_monthly.csv"), index_label="date")
# a short series on other dates, for alignment
short = (g.iloc[::7].iloc[:40] / 10.0).round(3)
short.to_frame("SHORT").to_csv(os.path.join(data, "short.csv"), index_label="date")

# ------------------------------------------------------------ statistics
for wname, w in [("none", None), ("22", 22), ("1m", "1m"), ("w10r0", Window(10, 0)),
                 ("w2w_r1m", Window("2w", "1m")), ("3m", "3m")]:
    kw = {} if w is None else {"w": w}
    put(f"min.{wname}", ts.min_(s, **kw))
    put(f"max.{wname}", ts.max_(s, **kw))
    put(f"range.{wname}", ts.range_(s, **kw))
    put(f"mean.{wname}", ts.mean(s, **kw))
    put(f"median.{wname}", ts.median(s, **kw))
    put(f"sum.{wname}", ts.sum_(r, **kw))
    put(f"product.{wname}", ts.product(1 + r, **kw))
    put(f"std.{wname}", ts.std(r, **kw))
    put(f"var.{wname}", ts.var(r, **kw))
    put(f"zscores.{wname}", ts.zscores(s, **kw))
    put(f"percentile.{wname}", ts.percentile(s, 75, **kw) if w is not None else ts.percentile(s, 75))
    put(f"max_drawdown.{wname}", ts.max_drawdown(s, **kw))
put("mean.quadratic22", ts.mean(r, 22, ts.MeanType.QUADRATIC))
put("mean.list", ts.mean([s, g], 5))
put("min.list", ts.min_([s, g, short]))
put("max.list", ts.max_([s, short], Window(3, 0)))
put("sum.list", ts.sum_([r, g.pct_change()], 5))
put("sum.nan.1d", ts.sum_(sn.pct_change(), "3d"))
put("mean.nan.5", ts.mean(sn, 5))
put("std.nan.5", ts.std(sn, 5))
put("mode.10", ts.mode(s.round(0), 10))
put("cov.22", ts.cov(r, spy.pct_change(), 22))
rd = r.copy()
rd.index = rd.index.date  # gs-quant's cov with a tenor needs datetime.date labels
spyd = spy.pct_change()
spyd.index = spyd.index.date
put("cov.1m", ts.cov(rd, spyd, "1m"))
put("cov.short", ts.cov(s, short, Window(5, 0)))
put("expstd", ts.exponential_std(r))
put("expstd.09", ts.exponential_std(s, 0.9))
put("winsorize", ts.winsorize(r, 2.5))
put("winsorize.w", ts.winsorize(r, 1.5, Window(None, 10)))
put("percentiles.none", ts.percentiles(s))
put("percentiles.22", ts.percentiles(s, w=22))
put("percentiles.xy", ts.percentiles(s, g, Window(30, 30)))
put("percentiles.1m", ts.percentiles(s, w="1m"))
put("percentile.scalar", ts.percentile(s, 30))
put("linear_trend", ts.linear_trend(s))
put("linear_trend.range", ts.linear_trend(s, start_date=s.index[100].date(), end_date=s.index[300].date()))
put("linear_trend.domain", ts.linear_trend(s, start_date=s.index[100].date(), end_date=s.index[300].date(),
                                            extrapolate=Extrapolate.BOTH, domain=s))
lr = ts.LinearRegression([spy.pct_change(), g.pct_change()], r)
put("lr.coef", [lr.coefficient(0), lr.coefficient(1), lr.coefficient(2)])
put("lr.r2", lr.r_squared())
put("lr.sd", lr.standard_deviation_of_errors())
put("lr.fitted", lr.fitted_values())
put("lr.predict", lr.predict([spy.pct_change().iloc[-10:], g.pct_change().iloc[-10:]]))
lr0 = ts.LinearRegression(spy.pct_change(), r, fit_intercept=False)
put("lr0.coef", lr0.coefficient(1))
put("lr0.r2", lr0.r_squared())
rlr = ts.RollingLinearRegression([spy.pct_change(), g.pct_change()], r, 60)
put("rlr.c0", rlr.coefficient(0))
put("rlr.c1", rlr.coefficient(1))
put("rlr.r2", rlr.r_squared())
put("rlr.fitted", rlr.fitted_values())
put("rlr.sd", rlr.standard_deviation_of_errors())

# ------------------------------------------------------------ econometrics
put("returns.1", ts.returns(s))
put("returns.5", ts.returns(s, 5))
put("returns.log", ts.returns(s, 1, Returns.LOGARITHMIC))
put("returns.abs", ts.returns(s, 2, Returns.ABSOLUTE))
put("returns.1m", ts.returns(s, "1m"))
put("returns.1y", ts.returns(s, "1y"))
put("returns.ytd", ts.returns(s, "ytd"))
put("returns.qtd", ts.returns(s, "qtd"))
put("prices.simple", ts.prices(r, 100))
put("prices.log", ts.prices(ts.returns(s, 1, Returns.LOGARITHMIC).dropna(), 1, Returns.LOGARITHMIC))
put("prices.abs", ts.prices(ts.returns(s, 1, Returns.ABSOLUTE).dropna(), 5, Returns.ABSOLUTE))
put("index", ts.index(s))
put("index.date", ts.index(s, 100, s.index[50].date()))
put("change", ts.change(s))
put("annualize", ts.annualize(r))
for wname, w in [("none", None), ("22", 22), ("1m", "1m"), ("w22r0", Window(22, 0)), ("3m", "3m")]:
    kw = {} if w is None else {"w": w}
    put(f"vol.{wname}", ts.volatility(s, **kw))
    put(f"corr.{wname}", ts.correlation(s, spy, **kw))
    put(f"beta.{wname}", ts.beta(s, spy, **kw))
put("vol.zero_mean", ts.volatility(s, 22, Returns.LOGARITHMIC, 252, True))
put("vol.returns_none", ts.volatility(r, 22, None))
put("vol_swap", ts.vol_swap_volatility(s, 22))
put("vol_swap.all", ts.vol_swap_volatility(s))
put("corr.zero_mean", ts.correlation(s, spy, 22, assume_zero_mean=True))
put("corr.returns", ts.correlation(r, spy.pct_change(), 22, SeriesType.RETURNS))
put("corr.log", ts.correlation(s, spy, 22, returns_type=Returns.LOGARITHMIC))
put("corr.short", ts.correlation(s, short, 5))
put("corr_swap", ts.corr_swap_correlation(s, spy, 22))
put("beta.returns", ts.beta(r, spy.pct_change(), 22, prices=False))
put("excess.rate", ts.excess_returns(s, 0.02))
put("excess.rate365", ts.excess_returns(s, 0.05, day_count_convention=DayCountConvention.ACTUAL_365F))
put("excess.pure", ts.excess_returns_pure(s, spy / 100))
er = ts.excess_returns(s, 0.02)
for wname, w in [("none", None), ("66", 66), ("6m", "6m")]:
    put(f"sharpe.{wname}", ts.sharpe_ratio(er, w=w, curve_type=CurveType.EXCESS_RETURNS))
put("dcf.365l", ts.day_count_fractions(list(s.index.date[:30]), DayCountConvention.ACTUAL_365L,
                                       PaymentFrequency.ANNUALLY))
put("dcf.360", ts.day_count_fractions(list(s.index.date[:30])))

# ------------------------------------------------------------ technicals
put("ma.22", ts.moving_average(s, 22))
put("ma.1m", ts.moving_average(s, "1m"))
bb = ts.bollinger_bands(s, 20, 2)
put("bb.lower", bb.iloc[:, 0])
put("bb.upper", bb.iloc[:, 1])
put("sma.14", ts.smoothed_moving_average(s, 14))
put("sma.2w", ts.smoothed_moving_average(D(s), "2w"))
put("rsi.14", ts.relative_strength_index(s))
put("rsi.1m", ts.relative_strength_index(D(s), "1m"))
put("ema", ts.exponential_moving_average(s))
put("ema.09", ts.exponential_moving_average(s, 0.9))
put("macd", ts.macd(s))
put("macd.s9", ts.macd(s, 12, 26, 9))
put("expvol", ts.exponential_volatility(s))
put("expspreadvol", ts.exponential_spread_volatility(s, 0.8))
for fname, f in [("year", Frequency.YEAR), ("quarter", Frequency.QUARTER), ("month", Frequency.MONTH),
                 ("week", Frequency.WEEK)]:
    put(f"sa.add.{fname}", ts.seasonally_adjusted(s, SeasonalModel.ADDITIVE, f))
    put(f"trend.add.{fname}", ts.trend(s, SeasonalModel.ADDITIVE, f))
put("sa.mul.year", ts.seasonally_adjusted(s, SeasonalModel.MULTIPLICATIVE, Frequency.YEAR))
put("sa.monthly.year", ts.seasonally_adjusted(m, SeasonalModel.ADDITIVE, Frequency.YEAR))
put("sa.monthly.quarter", ts.seasonally_adjusted(m, SeasonalModel.MULTIPLICATIVE, Frequency.QUARTER))
put("trend.monthly", ts.trend(m))

# ------------------------------------------------------------ analysis
put("lag.1", ts.lag(s, 1))
put("lag.m2", ts.lag(s, -2))
put("lag.3t", ts.lag(s, 3, LagMode.TRUNCATE))
put("lag.1m", ts.lag(s, "1m"))
put("lag.1mt", ts.lag(s, "1m", LagMode.TRUNCATE))
put("lag.1y", ts.lag(s, "1y"))
put("diff.1", ts.diff(s))
put("diff.3", ts.diff(s, 3))
put("diff.2w", ts.diff(s, "2w"))
put("compare", ts.compare(s, g / 3))
put("compare.short", ts.compare(s, short * 2))
put("spikes.pct", ts.smooth_spikes(s, 0.02))
put("spikes.abs", ts.smooth_spikes(s, 2.0, ThresholdType.absolute))
spiky = s.copy()
spiky.iloc[[20, 100, 101, 400]] = spiky.iloc[[20, 100, 101, 400]] * 2.5
put("outliers", ts.smooth_outliers(spiky, 0.3))
put("repeat.1", ts.repeat(s.iloc[:60]))
put("repeat.3", ts.repeat(s.iloc[:60], 3))
put("fill.linear", ts.fill_missing(sn))
put("fill.step", ts.fill_missing(sn, FillMethod.STEP))
put("fill.zero", ts.fill_missing(sn, FillMethod.ZERO))
put("fill.day", ts.fill_missing(sn.iloc[:40], FillMethod.LINEAR, FillFrequency.DAY))
put("fill.weekday", ts.fill_missing(sn.iloc[:40], FillMethod.STEP, FillFrequency.WEEKDAY))
put("first", ts.first(s))
put("last", ts.last(sn))
put("last_value", ts.last_value(sn))
put("count", ts.count(sn))
put("consecutive.pos", ts.consecutive(r))
put("consecutive.neg", ts.consecutive(r, "negative"))

# ------------------------------------------------------------ algebra
put("add", ts.add(s, short))
put("add.nan", ts.add(s, short, Interpolate.NAN))
put("add.time", ts.add(s, short, Interpolate.TIME))
put("subtract", ts.subtract(s, short))
put("multiply.intersect", ts.multiply(s, short, Interpolate.INTERSECT))
put("divide.zero", ts.divide(s, short, Interpolate.ZERO))
put("floordiv", ts.floordiv(s, short))
put("floordiv.scalar", ts.floordiv(s, 7.3))
put("exp", ts.exp(r))
put("log", ts.log(s))
put("power", ts.power(s, 0.5))
put("sqrt", ts.sqrt(s))
put("abs", ts.abs_(r))
put("floor", ts.floor(r, 0.0))
put("ceil", ts.ceil(r, 0.01))
put("filter.gt", ts.filter_(s, FilterOperator.GREATER, 150.0))
put("filter.le", ts.filter_(s, FilterOperator.L_EQUALS, 150.0))
put("filter.ne", ts.filter_(s.round(0), FilterOperator.N_EQUALS, 150.0))
put("filter.nan", ts.filter_(sn))
put("filter_dates.lt", ts.filter_dates(s, FilterOperator.LESS, s.index[700].date()))
put("filter_dates.eq", ts.filter_dates(s, FilterOperator.EQUALS, [s.index[3].date(), s.index[9].date()]))
put("filter_dates.ne", ts.filter_dates(s, FilterOperator.N_EQUALS, [s.index[3].date(), s.index[9].date()]))
f1 = (r > 0) * 1
f2 = (spy.pct_change().dropna() > 0) * 1
put("and", ts.and_(f1, f2))
put("or", ts.or_(f1, f2))
put("not", ts.not_(f1))
put("if.tt", ts.if_(f1, r, -r))
put("if.tr", ts.if_(f1, r, 0.0))
put("weighted_sum", ts.weighted_sum([s, g, short], [1.0, 2.0, 0.5]))
put("geo", ts.geometrically_aggregate(r))

# ------------------------------------------------------------ datetime
sd = list(short.index.date)
put("interp.step", ts.interpolate(short, s.iloc[:300], Interpolate.STEP))
put("interp.time", ts.interpolate(short, s.iloc[:300], Interpolate.TIME))
put("interp.nan", ts.interpolate(short, s.iloc[:300], Interpolate.NAN))
put("interp.zero", ts.interpolate(short, list(s.index[:300].date), Interpolate.ZERO))
put("interp.intersect", ts.interpolate(s, short))
xa, ya = ts.align(s, short, Interpolate.STEP)
put("align.step.x", xa)
put("align.step.y", ya)
xa, ya = ts.align(s, short, Interpolate.TIME)
put("align.time.y", ya)
put("value", ts.value(short, s.index[33].date()))
put("day", ts.day(s))
put("month", ts.month(s))
put("year", ts.year(s))
put("quarter", ts.quarter(s))
put("weekday", ts.weekday(s))
put("date_range.dates", ts.date_range(s, s.index[10].date(), s.index[50].date()))
put("date_range.obs", ts.date_range(s, 5, 7))
put("date_range.weekdays", ts.date_range(ts.repeat(s.iloc[:30]), weekdays_only=True))
put("exclude_range", ts.exclude_range(s, s.index[10].date(), s.index[700].date()))
put("in_range", ts.in_range(s, s.index[10].date(), s.index[700].date()))
put("replace_range", ts.replace_range(s, g, s.index[100].date(), s.index[200].date()))
put("replace_range.y", ts.replace_range(s, short))
put("append", ts.append([s.iloc[:100], g.iloc[50:150], short]))
put("prepend", ts.prepend([s.iloc[:100], g.iloc[50:150]]))
put("union", ts.union([sn, g]))
put("splice", ts.splice(s, g))
put("splice.date.mul", ts.splice(s, g, s.index[400].date(), SpliceAdjust.MULTIPLICATIVE))
put("splice.date.add.earlier", ts.splice(s, g, s.index[400].date(), SpliceAdjust.ADDITIVE, SpliceAnchor.EARLIER))
for agg in ["max", "min", "mean", "sum", "first", "last"]:
    for per in ["week", "month", "quarter", "year"]:
        put(f"bucket.{agg}.{per}", ts.bucketize(s, AggregateFunction(agg), AggregatePeriod(per)))
put("day_count", [ts.day_count(dt.date(2020, 1, 1), dt.date(2020, 3, 15)),
                  ts.day_count(dt.date(2021, 7, 9), dt.date(2021, 7, 3))])
put("countdown", ts.day_countdown(dt.date(2020, 3, 15), dt.date(2020, 1, 30)))
put("countdown.bus", ts.day_countdown(dt.date(2020, 3, 15), dt.date(2020, 1, 30), True))
put("constant", ts.constant(2.5, s.iloc[:10]))
put("line", ts.line(dt.date(2020, 1, 1), 1.0, dt.date(2020, 3, 1), 3.0))
put("line.domain", ts.line(s.index[50].date(), 100.0, s.index[150].date(), 120.0,
                           Extrapolate.BOTH, domain=s))
put("line_slope", ts.line_slope(s.index[10].date(), 50.0, 12.0, s.index[200].date(), "1m", domain=s))
put("line_slope.fwd", ts.line_slope(s.index[10].date(), 50.0, 3.65, domain=s))

with open(out_name, "w") as f:
    f.write("\n".join(lines) + "\n")
print("wrote", len(lines), "lines to", out_name)
