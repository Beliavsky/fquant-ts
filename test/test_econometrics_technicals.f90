!> econometrics and technicals against gs-quant
program test_econometrics_technicals
use fquant_ts
use fqts_test_utils
implicit none
type(window_t) :: wins(5), w
character(len=8) :: wnames(5)
character(len=:), allocatable :: nm
character(len=8) :: fnames(4)
integer :: freqs(4)
type(tseries) :: t, er, lower, upper, spy100
integer :: k

call load_reference()
call load_data()

call check_series('returns.1', returns(s))
call check_series('returns.5', returns(s, 5))
call check_series('returns.log', returns(s, 1, returns_logarithmic))
call check_series('returns.abs', returns(s, 2, returns_absolute))
call check_series('returns.1m', returns_tenor(s, '1m'))
call check_series('returns.1y', returns_tenor(s, '1y'))
call check_series('returns.ytd', returns_tenor(s, 'ytd'))
call check_series('returns.qtd', returns_tenor(s, 'qtd'))
call check_series('prices.simple', prices(r, 100.0_dp))
t = returns(s, 1, returns_logarithmic)
t = drop_nan(t)
call check_series('prices.log', prices(t, 1.0_dp, returns_logarithmic))
t = drop_nan(returns(s, 1, returns_absolute))
call check_series('prices.abs', prices(t, 5.0_dp, returns_absolute))
call check_series('index', index_(s))
call check_series('index.date', index_(s, 100.0_dp, s%dates(51)))
call check_series('change', change(s))
call check_series('annualize', annualize(r))

wnames = [character(len=8) :: 'none', '22', '1m', 'w22r0', '3m']
wins(2) = window(22)
wins(3) = window('1m')
wins(4) = window(22, 0)
wins(5) = window('3m')
do k = 1, 5
   nm = trim(wnames(k))
   if (k == 1) then
      call check_series('vol.none', volatility(s))
      call check_series('corr.none', correlation(s, spy))
      call check_series('beta.none', beta(s, spy))
      cycle
   end if
   w = wins(k)
   call check_series('vol.'//nm, volatility(s, w))
   call check_series('corr.'//nm, correlation(s, spy, w), 1.0e-9_dp, 1.0e-9_dp)
   call check_series('beta.'//nm, beta(s, spy, w), 1.0e-9_dp, 1.0e-9_dp)
end do
call check_series('vol.zero_mean', volatility(s, window(22), returns_logarithmic, 252, .true.))
call check_series('vol.returns_none', volatility(r, window(22), 0))
call check_series('vol_swap', vol_swap_volatility(s, 22))
call check_series('vol_swap.all', vol_swap_volatility(s))
call check_series('corr.zero_mean', correlation(s, spy, window(22), assume_zero_mean=.true.))
call check_series('corr.returns', correlation(r, spy_r, window(22), returns_given=.true.), &
   1.0e-9_dp, 1.0e-9_dp)
call check_series('corr.log', correlation(s, spy, window(22), returns_type=returns_logarithmic), &
   1.0e-9_dp, 1.0e-9_dp)
call check_series('corr.short', correlation(s, short, window(5)), 1.0e-9_dp, 1.0e-9_dp)
call check_series('corr_swap', corr_swap_correlation(s, spy, 22))
call check_series('beta.returns', beta(r, spy_r, window(22), returns_given=.true.), 1.0e-9_dp, 1.0e-9_dp)
call check_series('excess.rate', excess_returns(s, 0.02_dp))
call check_series('excess.rate365', excess_returns(s, 0.05_dp, dcc_actual_365f))
spy100 = spy
spy100%values = spy%values/100.0_dp
call check_series('excess.pure', excess_returns_pure(s, spy100))
er = excess_returns(s, 0.02_dp)
call check_series('sharpe.none', sharpe_ratio(er, excess_returns_given=.true.))
call check_series('sharpe.66', sharpe_ratio(er, w=window(66), excess_returns_given=.true.))
call check_series('sharpe.6m', sharpe_ratio(er, w=window('6m'), excess_returns_given=.true.))
call check_series('dcf.365l', day_count_fractions(s%dates(1:30), dcc_actual_365l, pay_annually))
call check_series('dcf.360', day_count_fractions(s%dates(1:30)))

! technicals
call check_series('ma.22', moving_average(s, window(22)))
call check_series('ma.1m', moving_average(s, window('1m')))
call bollinger_bands(s, lower, upper, window(20), 2.0_dp)
call check_series('bb.lower', lower)
call check_series('bb.upper', upper)
call check_series('sma.14', smoothed_moving_average(s, window(14)))
call check_series('sma.2w', smoothed_moving_average(s, window('2w')))
call check_series('rsi.14', relative_strength_index(s))
call check_series('rsi.1m', relative_strength_index(s, window('1m')))
call check_series('ema', exponential_moving_average(s))
call check_series('ema.09', exponential_moving_average(s, 0.9_dp))
call check_series('macd', macd(s))
call check_series('macd.s9', macd(s, 12, 26, 9))
call check_series('expvol', exponential_volatility(s))
call check_series('expspreadvol', exponential_spread_volatility(s, 0.8_dp))
fnames = [character(len=8) :: 'year', 'quarter', 'month', 'week']
freqs = [freq_year, freq_quarter, freq_month, freq_week]
do k = 1, 4
   call check_series('sa.add.'//trim(fnames(k)), seasonally_adjusted(s, seasonal_model_additive, freqs(k)))
   call check_series('trend.add.'//trim(fnames(k)), trend(s, seasonal_model_additive, freqs(k)))
end do
call check_series('sa.mul.year', seasonally_adjusted(s, seasonal_model_multiplicative, freq_year))
call check_series('sa.monthly.year', seasonally_adjusted(m, seasonal_model_additive, freq_year))
call check_series('sa.monthly.quarter', seasonally_adjusted(m, seasonal_model_multiplicative, freq_quarter))
call check_series('trend.monthly', trend(m))
call finish_tests()
end program test_econometrics_technicals
