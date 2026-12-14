# fquant-ts

**Time-series analytics for quantitative finance in modern Fortran.** This is a translation of
the time-series analytics of [gs-quant](https://github.com/goldmansachs/gs-quant)
(`gs_quant.timeseries`, Copyright Goldman Sachs, Apache License 2.0), packaged for the
[Fortran Package Manager](https://fpm.fortran-lang.org). It covers:

- rolling statistics
- returns, volatility, correlation, beta and drawdowns
- Sharpe ratios
- technical indicators
- seasonal adjustment
- regressions
- lags and filling
- arithmetic on series with different dates
- date functions

It has no dependencies beyond a Fortran 2008 compiler, and it needs neither the Marquee
service nor Python.

```
fpm build
fpm test
fpm run --example xfquant_ts
```

To use it from another fpm project:

```toml
[dependencies]
fquant-ts = { git = "https://github.com/<owner>/fquant-ts" }   # or a path
```

## Example

```fortran
use fquant_ts
type(tseries) :: aapl, spy, vol, corr, b, lower, upper

aapl = read_series_csv('data/prices.csv', 'AAPL')    ! dates in the first column
spy = read_series_csv('data/prices.csv', 'SPY')
vol = volatility(aapl, window(22))                   ! annualized, in percent
corr = correlation(aapl, spy, window('3m'))          ! of the returns, over 3 months
b = beta(aapl, spy, window(66))
call bollinger_bands(aapl, lower, upper, window(20))
call ts_print(vol)
```

`example/xfquant_ts.f90` prints, among others:

```
         22-day volatility (%)  2018-04-11     27.8609
  3-month correlation with SPY  2018-04-11      0.8172
            66-day beta to SPY  2018-04-11      1.0645
          maximum drawdown (%)  2018-04-11    -30.4438
                 RSI (14 days)  2018-04-11     51.3157
```

## Series and windows

A `tseries` has `dates(:)`, integer days since 1970-01-01 (the pandas epoch), and `values(:)`,
with NaN for missing values. Dates are built with `ymd_to_date(y, m, d)` or
`parse_date('2020-01-31')` and printed with `date_str`. `read_series_csv` and
`read_series_table` read CSV files whose first column holds dates.

A window, as gs-quant's `Window(w, r)`, has a size `w` and a ramp-up `r`, the number of initial
results that are dropped:

| gs-quant | fquant-ts | |
|---|---|---|
| no window | argument omitted | the statistic over all observations up to each date |
| `22` | `window(22)` | the last 22 observations; the first 22 results are dropped |
| `'1m'` | `window('1m')` | the dates in (date − 1 month, date]; the first month of results is dropped |
| `Window(22, 0)` | `window(22, 0)` | no ramp-up |
| `Window('2w', '1m')` | `window('2w', '1m')` | a 2-week window and a 1-month ramp-up |
| `Window(None, 10)` | `no_window(10)` | |

Tenors are `d`, `w`, `m` and `y`. Months and years clip to the month end, as
`pandas.DateOffset` does. Missing values are treated as pandas rolling windows treat them, with
`min_periods=0`. Binary operations (`add`, `subtract`, ..., `compare`) align the two series
first. As in gs-quant, `interp_step` is the default: each series takes its last value on the
dates of the other. The alternatives are `interp_intersect`, `interp_nan`, `interp_zero` and
`interp_time`.

## Contents

| Module | Functions |
|---|---|
| `fquant_ts_statistics` | `min_`, `max_`, `range_`, `mean`, `median`, `mode`, `sum_`, `product`, `std`, `var`, `cov`, `exponential_std`, `zscores`, `winsorize`, `percentiles`, `percentile`, `percentile_value`, `linear_trend`, `linear_regression`, `rolling_linear_regression`, `generate_series`, and `min_of`, `max_of`, `sum_of`, `mean_of` for several series |
| `fquant_ts_econometrics` | `returns` (and `returns_tenor` for `'1m'`, `'ytd'`, `'qtd'`), `prices`, `index_`, `change`, `annualize`, `volatility`, `vol_swap_volatility`, `correlation`, `corr_swap_correlation`, `beta`, `max_drawdown`, `excess_returns` (over a rate, with day count conventions), `excess_returns_pure` (over a benchmark series), `sharpe_ratio`, `get_ratio_pure`, `day_count_fraction` |
| `fquant_ts_technicals` | `moving_average`, `bollinger_bands`, `smoothed_moving_average`, `relative_strength_index`, `exponential_moving_average`, `macd`, `exponential_volatility`, `exponential_spread_volatility`, `seasonally_adjusted`, `trend`, `seasonal_decompose` |
| `fquant_ts_analysis` | `lag` (and `lag_tenor`), `diff` (and `diff_tenor`), `compare`, `smooth_spikes`, `smooth_outliers`, `repeat`, `fill_missing`, `first`, `last`, `last_value`, `count`, `consecutive` |
| `fquant_ts_algebra` | `add`, `subtract`, `multiply`, `divide`, `floordiv` (series or numbers), `ts_exp`, `ts_log`, `power`, `ts_sqrt`, `abs_`, `floor_`, `ceil_`, `filter_`, `filter_dates`, `and_`, `or_`, `not_`, `if_`, `weighted_sum`, `geometrically_aggregate` |
| `fquant_ts_datetime` | `day`, `month`, `year`, `quarter`, `ts_weekday`, `day_count_fractions`, `ts_date_range`, `exclude_range`, `in_range`, `replace_range`, `append`, `prepend`, `union`, `splice`, `bucketize`, `day_count`, `day_countdown`, `constant`, `line`, `line_slope` |
| `fquant_ts_core` | `tseries`, `window`, `align`, `interpolate`, `series_value`, `reindex`, `drop_nan`, `ts_print` |

`use fquant_ts` gives access to all of them.

Some names differ from Python:

- **Name collisions.** `index_`, `floor_`, `ceil_`, `ts_exp`, `ts_log`, `ts_sqrt`,
  `ts_weekday` and `ts_date_range` avoid clashes with Fortran intrinsics or other procedures.
- **Argument types.** A window given as an integer or a string becomes `window(...)`. Lags
  and returns over tenors are separate functions (`lag_tenor`, `diff_tenor`,
  `returns_tenor`).
- **Several series.** Functions on several series take an array of them, such as
  `mean_of([s, g], window(5))` or `and_([f1, f2])`.
- **Enumerations.** Python enumerations become integer constants, such as
  `returns_logarithmic`, `interp_time`, `seasonal_model_multiplicative` and `agg_last`.
- **Errors.** Errors stop the program with a message, where gs-quant raises `MqValueError`.

### Not translated

- **Functions that fetch data from Marquee.** These are all the `measures_*` modules, and
  `excess_returns` and `sharpe_ratio` over a currency's risk-free rate. Pass the rate as a
  number or a benchmark series instead.
- **Relative dates relative to today**, such as `'-1y'`, and holiday calendars
  (`align_calendar`).
- **Intraday series.** Dates are daily.
- **The epidemic models** (`SIRModel`, `SEIRModel`).

## Tests

`tools/make_reference.py` runs gs-quant on the series in `data/` (prices of AAPL, GOOG, XOM
and SPY on 800 trading days, from PyPortfolioOpt's test data) and writes about 290 results,
with their dates, to `test/reference.txt`. The tests compare all of them, dates included.
They cover every function above, with count windows, tenor windows and ramp-ups, missing
values, and series on different dates.

All 297 checks pass, in debug and release builds. The largest absolute difference from
gs-quant is 1.5e-11, on yearly sums of prices of about 40,000, which is a relative difference
of about 1e-15. The regressions agree with statsmodels to 5e-14.

While writing the reference script, two gs-quant problems turned up:

- **Tenor windows on pandas `DatetimeIndex` series.** `cov` and `smoothed_moving_average`
  (and therefore `relative_strength_index`) fail with a type error, because they compare
  timestamps with dates. They work with `datetime.date` labels, so the script converts to
  those for these calls.
- **The last label of `bucketize`.** It is the last date of the series, not a period end, so
  a seasonal decomposition of its result treats the series as irregular. The example drops
  the incomplete last month.

## Code reused, with thanks

- From [fQuantInvestStrats](https://github.com/Beliavsky/fQuantInvestStrats) (MIT), with the
  module names changed from `qis_*` to `fqts_*`:
  - `fqts_dates`: pandas-compatible calendar, date ranges, frequency inference
  - `fqts_regression`: statsmodels-compatible OLS
  - `fqts_linalg`, `fqts_dist`, `fqts_kinds`
- From [fPortfolioOpt](https://github.com/Beliavsky/fPortfolioOpt) (MIT): `fqts_io`, the CSV
  reader.

## License

MIT; see LICENSE. The parts translated from gs-quant are a derivative work under the Apache
License 2.0, whose text is in LICENSE-gs-quant, with gs-quant's notice in NOTICE.
