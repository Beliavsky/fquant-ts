!> A tour of fquant-ts on daily prices of AAPL and SPY
program xfquant_ts
use fquant_ts
implicit none
type(tseries) :: aapl, spy, ret, vol, corr, b, dd, rsi, lower, upper, sa, sharpe, monthly
type(linear_regression) :: lr
integer :: n

aapl = read_series_csv('data/prices.csv', 'AAPL')
spy = read_series_csv('data/prices.csv', 'SPY')
n = n_obs(aapl)
write (*, '(a,i0,a)') 'AAPL: ', n, ' daily prices from '//date_str(aapl%dates(1))//' to '// &
   date_str(aapl%dates(n))

ret = returns(aapl)
vol = volatility(aapl, window(22))
corr = correlation(aapl, spy, window('3m'))
b = beta(aapl, spy, window(66))
dd = max_drawdown(aapl)
rsi = relative_strength_index(aapl)
call bollinger_bands(aapl, lower, upper, window(20))
sharpe = sharpe_ratio(aapl, 0.02_dp, window('1y'))

write (*, '(/,a)') 'last values:'
call show('price', aapl)
call show('daily return (%)', scaled(ret, 100.0_dp))
call show('22-day volatility (%)', vol)
call show('3-month correlation with SPY', corr)
call show('66-day beta to SPY', b)
call show('maximum drawdown (%)', scaled(dd, 100.0_dp))
call show('RSI (14 days)', rsi)
call show('lower Bollinger band', lower)
call show('upper Bollinger band', upper)
call show('1-year Sharpe ratio', sharpe)

! regression of the returns of AAPL on those of SPY
call lr%init([returns(spy)], ret)
write (*, '(/,a,f8.4,a,f8.4,a,f6.3)') 'regression on SPY: alpha ', lr%coefficient(0), &
   ', beta ', lr%coefficient(1), ', R2 ', lr%r_squared()

! month-end prices and their seasonally adjusted values. bucketize labels the
! last (incomplete) month with the last date, which is dropped here so that the
! dates are month ends and the seasonal period is 12 months
monthly = bucketize(aapl, agg_last, period_month)
monthly = tseries(monthly%dates(:n_obs(monthly) - 1), monthly%values(:n_obs(monthly) - 1))
sa = seasonally_adjusted(monthly, freq=freq_year)
write (*, '(/,a)') 'last month-end prices and seasonally adjusted values:'
call show('month-end price', monthly)
call show('seasonally adjusted', drop_nan(sa))

contains

subroutine show(label, x)
character(len=*), intent(in) :: label
type(tseries), intent(in) :: x
integer :: k
k = last_valid(x)
write (*, '(a30,2x,a,f12.4)') label, date_str(x%dates(k)), x%values(k)
end subroutine show

function scaled(x, f) result(y)
type(tseries), intent(in) :: x
real(kind=dp), intent(in) :: f
type(tseries) :: y
y = x
y%values = f*x%values
end function scaled

end program xfquant_ts
