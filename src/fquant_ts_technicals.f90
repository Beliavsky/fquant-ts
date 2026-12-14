!> Technical indicators and seasonal adjustment: a translation of
!> gs_quant.timeseries.technicals (gs-quant, Copyright Goldman Sachs, Apache
!> License 2.0). The seasonal decomposition is that of statsmodels
!> seasonal_decompose (moving averages), with gs-quant's choice of period.
module fquant_ts_technicals
use fqts_kinds, only: nan, is_nan
use fqts_dates, only: infer_freq, date_range, searchsorted_right
use fquant_ts_core
use fquant_ts_statistics, only: mean, std, exponential_std, ewm_mean
use fquant_ts_analysis, only: diff
use fquant_ts_econometrics, only: returns, annualize
implicit none
private
public :: moving_average, bollinger_bands, smoothed_moving_average, relative_strength_index, &
   exponential_moving_average, macd, exponential_volatility, exponential_spread_volatility, &
   seasonally_adjusted, trend, seasonal_decompose, seasonal_model_additive, &
   seasonal_model_multiplicative, freq_week, freq_month, freq_quarter, freq_year

integer, parameter :: seasonal_model_additive = 1, seasonal_model_multiplicative = 2
integer, parameter :: freq_week = 1, freq_month = 2, freq_quarter = 3, freq_year = 4

contains

!> rolling mean (moving average)
function moving_average(x, w) result(y)
type(tseries), intent(in) :: x
type(window_t), intent(in), optional :: w
type(tseries) :: y
type(window_t) :: win, w0
if (n_obs(x) == 0) then
   y = empty_series()
   return
end if
win = normalize_window(n_obs(x), w)
w0 = win
w0%r_is_tenor = .false.
w0%r = 0
y = apply_ramp(mean(x, w0), win)
end function moving_average

!> Bollinger bands: moving average -/+ k (2 by default) rolling standard deviations
subroutine bollinger_bands(x, lower, upper, w, k)
type(tseries), intent(in) :: x
type(tseries), intent(out) :: lower, upper
type(window_t), intent(in), optional :: w
real(kind=dp), intent(in), optional :: k
type(tseries) :: avg, sigma
type(window_t) :: win
real(kind=dp) :: kk
kk = 2.0_dp
if (present(k)) kk = k
win = normalize_window(n_obs(x), w)
avg = moving_average(x, win)
sigma = std(x, win)
lower = avg
upper = avg
lower%values = avg%values - kk*sigma%values
upper%values = avg%values + kk*sigma%values
end subroutine bollinger_bands

!> smoothed (Wilder) moving average: starts at the first moving average, then
!> s(i) = ((n - 1) s(i-1) + x(i))/n with n the window size
function smoothed_moving_average(x, w) result(s)
type(tseries), intent(in) :: x
type(window_t), intent(in), optional :: w
type(tseries) :: s
type(tseries) :: means, xx
type(window_t) :: win, w0
integer :: i, nelem, k
win = normalize_window(n_obs(x), w)
w0 = win
w0%r_is_tenor = .false.
w0%r = 0
means = apply_ramp(mean(x, w0), win)
if (n_obs(means) < 1) then
   s = empty_series()
   return
end if
xx = x
if (win%r_is_tenor .or. win%r > 0) xx = apply_ramp(x, win)
s = xx
s%values = 0.0_dp
s%values(1) = means%values(1)
do i = 2, n_obs(xx)
   if (win%w_is_tenor) then
      k = searchsorted_right(xx%dates, shift_date(xx%dates(i), win%wt, -1)) + 1
      nelem = i - k + 1
   else
      nelem = win%w
   end if
   s%values(i) = ((nelem - 1)*s%values(i - 1) + xx%values(i))/nelem
end do
end function smoothed_moving_average

!> relative strength index over a window (14 observations by default)
function relative_strength_index(x, w) result(rsi)
type(tseries), intent(in) :: x
type(window_t), intent(in), optional :: w
type(tseries) :: rsi
type(tseries) :: ch, gains, losses, g, l
type(window_t) :: win
if (present(w)) then
   win = normalize_window(n_obs(x), w)
else
   win = normalize_window(n_obs(x), window(14))
end if
ch = diff(x, 1)
ch = tseries(ch%dates(2:), ch%values(2:))
gains = ch
losses = ch
where (gains%values < 0.0_dp) gains%values = 0.0_dp
where (losses%values > 0.0_dp) losses%values = 0.0_dp
losses%values = -losses%values + 0.0_dp
g = smoothed_moving_average(gains, win)
l = smoothed_moving_average(losses, win)
rsi = g
where (l%values == 0.0_dp)
   rsi%values = 100.0_dp
elsewhere
   rsi%values = 100.0_dp - 100.0_dp/(1.0_dp + g%values/l%values)
end where
end function relative_strength_index

!> exponentially weighted moving average with weight beta (0.75 by default) on
!> the previous average
function exponential_moving_average(x, beta) result(y)
type(tseries), intent(in) :: x
real(kind=dp), intent(in), optional :: beta
type(tseries) :: y
real(kind=dp) :: b
b = 0.75_dp
if (present(beta)) b = beta
y = x
y%values = ewm_mean(x%values, 1.0_dp - b, .false.)
end function exponential_moving_average

!> moving average convergence divergence: EMA(span m) - EMA(span n), smoothed by
!> an EMA of span s
function macd(x, m, n, s) result(y)
type(tseries), intent(in) :: x
integer, intent(in), optional :: m, n, s
type(tseries) :: y
integer :: mm, nn, ss
mm = 12; nn = 26; ss = 1
if (present(m)) mm = m
if (present(n)) nn = n
if (present(s)) ss = s
y = x
y%values = ewm_mean(x%values, 2.0_dp/(mm + 1), .false.) - ewm_mean(x%values, 2.0_dp/(nn + 1), .false.)
y%values = ewm_mean(y%values, 2.0_dp/(ss + 1), .false.)
end function macd

!> annualized exponentially weighted volatility (percent) of the returns
function exponential_volatility(x, beta) result(y)
type(tseries), intent(in) :: x
real(kind=dp), intent(in), optional :: beta
type(tseries) :: y
y = annualize(exponential_std(returns(x), beta))
y%values = 100.0_dp*y%values
end function exponential_volatility

!> annualized exponentially weighted volatility of the daily changes
function exponential_spread_volatility(x, beta) result(y)
type(tseries), intent(in) :: x
real(kind=dp), intent(in), optional :: beta
type(tseries) :: y
y = annualize(exponential_std(diff(x, 1), beta))
end function exponential_spread_volatility

!> the series on a regular calendar (forward filled) and the seasonal period,
!> chosen as gs-quant does from the inferred frequency of the dates
subroutine freq_to_period(x, freq, xr, period)
type(tseries), intent(in) :: x
integer, intent(in) :: freq
type(tseries), intent(out) :: xr
integer, intent(out) :: period
character(len=:), allocatable :: pfreq
integer :: base
pfreq = infer_freq(x%dates)
base = 0
if (len(pfreq) > 0) then
   select case (pfreq(1:1))
   case ('D'); base = 7
   case ('B'); base = 5
   case ('W'); base = 52
   case ('M'); base = 12
   case ('Q'); base = 4
   case ('Y', 'A'); base = 1
   case default
      if (index(pfreq, 'D') > 0) base = 0 ! multiples of days: treated as irregular
   end select
   if (pfreq(1:1) >= '0' .and. pfreq(1:1) <= '9') base = 0
end if
if (base == 7 .or. base == 0) then
   xr = asfreq_ffill(x, 'D')
   select case (freq)
   case (freq_year); period = 365
   case (freq_quarter); period = 91
   case (freq_month); period = 30
   case default; period = 7
   end select
else if (base == 5) then
   if (freq == freq_week) then
      xr = asfreq_ffill(x, 'B')
   else
      xr = asfreq_ffill(x, 'D')
   end if
   select case (freq)
   case (freq_year); period = 365
   case (freq_quarter); period = 91
   case (freq_month); period = 30
   case default; period = 5
   end select
else if (base == 52) then
   xr = asfreq_ffill(x, 'W')
   select case (freq)
   case (freq_year); period = 52
   case (freq_quarter); period = 13
   case (freq_month); period = 4
   case default
      call fqts_error('Frequency week not compatible with series with frequency '//pfreq//'.')
   end select
else if (base == 12) then
   xr = asfreq_ffill(x, 'ME')
   select case (freq)
   case (freq_year); period = 12
   case (freq_quarter); period = 3
   case default
      call fqts_error('Frequency not compatible with series with frequency '//pfreq//'.')
   end select
else
   xr = x
   period = base
end if
end subroutine freq_to_period

!> the series on the dates of a pandas frequency from its first to its last date,
!> each taking the last value on or before it (pandas asfreq(freq, method='ffill'))
function asfreq_ffill(x, freq) result(y)
type(tseries), intent(in) :: x
character(len=*), intent(in) :: freq
type(tseries) :: y
integer :: i, k
y%dates = date_range(x%dates(1), x%dates(n_obs(x)), freq)
allocate (y%values(size(y%dates)))
do i = 1, size(y%dates)
   k = searchsorted_right(x%dates, y%dates(i))
   if (k == 0) then
      y%values(i) = nan()
   else
      y%values(i) = x%values(k)
   end if
end do
end function asfreq_ffill

!> classical decomposition into trend (centred moving average), seasonal and
!> residual components (statsmodels seasonal_decompose with the period chosen by
!> gs-quant for freq: year, quarter, month or week)
subroutine seasonal_decompose(x, trend_, seasonal, resid, model, freq)
type(tseries), intent(in) :: x
type(tseries), intent(out) :: trend_, seasonal, resid
integer, intent(in), optional :: model, freq
type(tseries) :: xr
real(kind=dp), allocatable :: filt(:), detr(:), avg(:)
integer :: md, fr, period, n, i, j, h, nfilt
character(len=20) :: buf
md = seasonal_model_additive
if (present(model)) md = model
fr = freq_year
if (present(freq)) fr = freq
call freq_to_period(x, fr, xr, period)
n = n_obs(xr)
if (n < 2*period) then
   write (buf, '(i0)') n
   call fqts_error('Series must have two complete cycles to be analyzed. Series has only '// &
      trim(buf)//' dpts.')
end if
if (any(is_nan(xr%values))) call fqts_error('This function does not handle missing values')
if (mod(period, 2) == 0) then
   nfilt = period + 1
   allocate (filt(nfilt))
   filt = 1.0_dp/period
   filt(1) = 0.5_dp/period
   filt(nfilt) = 0.5_dp/period
else
   nfilt = period
   allocate (filt(nfilt))
   filt = 1.0_dp/period
end if
h = nfilt/2
trend_ = xr
trend_%values = nan()
do i = 1 + h, n - h
   trend_%values(i) = sum(filt*xr%values(i - h:i + h))
end do
if (md == seasonal_model_multiplicative) then
   detr = xr%values/trend_%values
else
   detr = xr%values - trend_%values
end if
allocate (avg(period))
do j = 1, period
   avg(j) = nan_mean(detr(j:n:period))
end do
if (md == seasonal_model_multiplicative) then
   avg = avg/(sum(avg)/period)
else
   avg = avg - sum(avg)/period
end if
seasonal = xr
do i = 1, n
   seasonal%values(i) = avg(mod(i - 1, period) + 1)
end do
resid = xr
if (md == seasonal_model_multiplicative) then
   resid%values = detr/seasonal%values
else
   resid%values = detr - seasonal%values
end if
end subroutine seasonal_decompose

!> the series without its seasonal component (trend + residual, or their product)
function seasonally_adjusted(x, model, freq) result(y)
type(tseries), intent(in) :: x
integer, intent(in), optional :: model, freq
type(tseries) :: y
type(tseries) :: t, s, r
integer :: md
md = seasonal_model_additive
if (present(model)) md = model
call seasonal_decompose(x, t, s, r, model, freq)
y = t
if (md == seasonal_model_multiplicative) then
   y%values = t%values*r%values
else
   y%values = t%values + r%values
end if
end function seasonally_adjusted

!> the trend component of the seasonal decomposition
function trend(x, model, freq) result(y)
type(tseries), intent(in) :: x
integer, intent(in), optional :: model, freq
type(tseries) :: y
type(tseries) :: s, r
call seasonal_decompose(x, y, s, r, model, freq)
end function trend

end module fquant_ts_technicals
