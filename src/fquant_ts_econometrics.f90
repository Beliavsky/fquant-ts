!> Returns, volatility, correlation, beta, drawdowns and Sharpe ratios of time
!> series: a translation of gs_quant.timeseries.econometrics (gs-quant, Copyright
!> Goldman Sachs, Apache License 2.0), without the functions that fetch risk-free
!> rates from the Marquee service (excess returns over a rate given as a number
!> or a benchmark series are supported).
module fquant_ts_econometrics
use fqts_kinds, only: nan, is_nan, is_finite
use fqts_dates, only: date_to_ymd, ymd_to_date, is_leap_year, searchsorted_right
use fquant_ts_core
use fquant_ts_statistics, only: mean, std, product, sum_
use fquant_ts_analysis, only: lag, lag_tenor, lag_truncate
implicit none
private
public :: returns, returns_tenor, prices, index_, change, annualize, annualization_factor, &
   volatility, vol_swap_volatility, correlation, corr_swap_correlation, beta, max_drawdown, &
   excess_returns, excess_returns_pure, sharpe_ratio, get_ratio_pure, day_count_fraction, &
   returns_simple, returns_logarithmic, returns_absolute, &
   dcc_actual_360, dcc_actual_364, dcc_actual_365f, dcc_actual_365l, dcc_actual_365_25, &
   dcc_one_one, pay_annually, pay_monthly

integer, parameter :: returns_simple = 1, returns_logarithmic = 2, returns_absolute = 3
integer, parameter :: dcc_actual_360 = 1, dcc_actual_364 = 2, dcc_actual_365f = 3, &
   dcc_actual_365l = 4, dcc_actual_365_25 = 5, dcc_one_one = 6
integer, parameter :: pay_annually = 1, pay_monthly = 2

contains

!> returns of x over obs observations (1 by default): simple (default),
!> logarithmic or absolute
function returns(x, obs, type) result(r)
type(tseries), intent(in) :: x
integer, intent(in), optional :: obs, type
type(tseries) :: r, s
if (n_obs(x) < 1) then
   r = x
   return
end if
s = lag(x, obs, lag_truncate)
r = x
r%values = ret_values(x%values, s%values, type)
end function returns

!> returns over a tenor such as '1m' (the dates are shifted as gs-quant lag does)
!> or 'ytd' / 'qtd' (relative to the last value of the previous year / quarter)
function returns_tenor(x, obs, type) result(r)
type(tseries), intent(in) :: x
character(len=*), intent(in) :: obs
integer, intent(in), optional :: type
type(tseries) :: r, s, xa
if (n_obs(x) < 1) then
   r = x
   return
end if
if (obs == 'ytd' .or. obs == 'YTD' .or. obs == 'qtd' .or. obs == 'QTD') then
   s = previous_period_close(x, obs(1:1) == 'q' .or. obs(1:1) == 'Q')
   r = x
   r%values = ret_values(x%values, s%values, type)
else
   s = lag_tenor(x, obs, lag_truncate)
   call align(x, s, interp_nan, xa, r)
   r%values = ret_values(xa%values, r%values, type)
end if
end function returns_tenor

elemental real(kind=dp) function ret_values(a, b, type) result(r)
real(kind=dp), intent(in) :: a, b
integer, intent(in), optional :: type
integer :: t
t = returns_simple
if (present(type)) t = type
select case (t)
case (returns_logarithmic)
   r = log(a) - log(b)
case (returns_absolute)
   r = a - b
case default
   r = a/b - 1.0_dp
end select
end function ret_values

!> the last value of the previous year (quarter), on each date
function previous_period_close(x, quarterly) result(s)
type(tseries), intent(in) :: x
logical, intent(in) :: quarterly
type(tseries) :: s
integer :: i, y, m, d, p, prev_p
real(kind=dp) :: prev_close, last_in_period
s = x
prev_close = nan()
last_in_period = nan()
prev_p = -huge(1)
do i = 1, n_obs(x)
   call date_to_ymd(x%dates(i), y, m, d)
   if (quarterly) then
      p = 4*y + (m - 1)/3
   else
      p = y
   end if
   if (p /= prev_p) then
      if (prev_p /= -huge(1)) prev_close = last_in_period
      prev_p = p
   end if
   last_in_period = x%values(i)
   s%values(i) = prev_close
end do
end function previous_period_close

!> prices from returns, starting at initial (1 by default)
function prices(x, initial, type) result(p)
type(tseries), intent(in) :: x
real(kind=dp), intent(in), optional :: initial
integer, intent(in), optional :: type
type(tseries) :: p, t
real(kind=dp) :: init
integer :: ty
init = 1.0_dp
if (present(initial)) init = initial
ty = returns_simple
if (present(type)) ty = type
if (n_obs(x) < 1) then
   p = x
   return
end if
t = x
select case (ty)
case (returns_logarithmic)
   t%values = exp(x%values)
   p = product(t)
   p%values = p%values*init
case (returns_absolute)
   p = sum_(x)
   p%values = p%values + init
case default
   t%values = 1.0_dp + x%values
   p = product(t)
   p%values = p%values*init
end select
end function prices

!> x scaled so that its value on date (or its first valid value) is initial
function index_(x, initial, date) result(y)
type(tseries), intent(in) :: x
real(kind=dp), intent(in), optional :: initial
integer, intent(in), optional :: date
type(tseries) :: y, valid
real(kind=dp) :: base, init
integer :: k
init = 1.0_dp
if (present(initial)) init = initial
valid = drop_nan(x)
if (n_obs(valid) == 0) then
   y = empty_series()
   return
end if
base = valid%values(1)
if (present(date)) then
   k = searchsorted_right(valid%dates, date)
   if (k > 0) base = valid%values(k)
end if
if (base == 0.0_dp) call fqts_error('Divide by zero error. Ensure that the value used by '// &
   'index(...) to normalize is non-zero')
y = x
y%values = init*x%values/base
end function index_

!> change from the first value
function change(x) result(y)
type(tseries), intent(in) :: x
type(tseries) :: y
y = x
y%values = x%values - x%values(1)
end function change

!> observations per year inferred from the mean spacing of the dates
integer function annualization_factor(x) result(factor)
type(tseries), intent(in) :: x
real(kind=dp) :: avg
integer :: i
character(len=40) :: buf
if (n_obs(x) < 2) call fqts_error('Cannot infer annualization factor from fewer than two dates')
do i = 2, n_obs(x)
   if (x%dates(i) == x%dates(i - 1)) call fqts_error('multiple data points on same date')
end do
avg = real(x%dates(n_obs(x)) - x%dates(1), dp)/(n_obs(x) - 1)
if (avg < 2.1_dp) then
   factor = 252
else if (avg >= 6 .and. avg < 8) then
   factor = 52
else if (avg >= 14 .and. avg < 17) then
   factor = 26
else if (avg >= 25 .and. avg < 35) then
   factor = 12
else if (avg >= 85 .and. avg < 97) then
   factor = 4
else if (avg >= 360 .and. avg < 386) then
   factor = 1
else
   write (buf, '(g0)') avg
   call fqts_error('Cannot infer annualization factor, average distance: '//trim(buf))
end if
end function annualization_factor

!> x times the square root of the annualization factor
function annualize(x) result(y)
type(tseries), intent(in) :: x
type(tseries) :: y
y = x
y%values = x%values*sqrt(real(annualization_factor(x), dp))
end function annualize

!> annualized volatility in percent of the returns of x (of x itself if
!> returns_type is 0), over a rolling window
function volatility(x, w, returns_type, annualization_factor_, assume_zero_mean) result(v)
type(tseries), intent(in) :: x
type(window_t), intent(in), optional :: w
integer, intent(in), optional :: returns_type, annualization_factor_
logical, intent(in), optional :: assume_zero_mean
type(tseries) :: v, ret
type(window_t) :: win, w0
integer :: rt
logical :: zm
win = normalize_window(n_obs(x), w)
if (n_obs(x) < 1) then
   v = x
   return
end if
rt = returns_simple
if (present(returns_type)) rt = returns_type
zm = .false.
if (present(assume_zero_mean)) zm = assume_zero_mean
if (rt == 0) then
   ret = x
else
   ret = returns(x, type=rt)
end if
w0 = win
w0%r_is_tenor = .false.
w0%r = 0
if (zm) then
   v = mean(ret, w0, quadratic=.true.)
else
   v = std(ret, w0)
end if
if (present(annualization_factor_)) then
   v%values = v%values*sqrt(real(annualization_factor_, dp))
else
   v = annualize(v)
end if
v%values = 100.0_dp*v%values
v = apply_ramp(v, win)
end function volatility

!> realized volatility as in a variance swap: log returns, zero mean, over n_days
!> prices (all by default), annualized with 252 by default
function vol_swap_volatility(x, n_days, annualization_factor_, assume_zero_mean) result(v)
type(tseries), intent(in) :: x
integer, intent(in), optional :: n_days, annualization_factor_
logical, intent(in), optional :: assume_zero_mean
type(tseries) :: v
integer :: n, af
logical :: zm
n = n_obs(x)
if (present(n_days)) n = n_days
af = 252
if (present(annualization_factor_)) af = annualization_factor_
zm = .true.
if (present(assume_zero_mean)) zm = assume_zero_mean
v = volatility(x, window(n, n - 1), returns_logarithmic, af, zm)
end function vol_swap_volatility

!> returns of two series on their common dates (prices), or the pairs of values
!> where both are present (returns)
subroutine paired_returns(x, y, given_prices, rx, ry, types)
type(tseries), intent(in) :: x, y
logical, intent(in) :: given_prices
type(tseries), intent(out) :: rx, ry
integer, intent(in), optional :: types(2)
type(tseries) :: xa, ya
logical, allocatable :: both(:)
integer :: t(2)
t = returns_simple
if (present(types)) t = types
call align(x, y, interp_intersect, xa, ya)
if (.not. given_prices) then
   both = .not. (is_nan(xa%values) .or. is_nan(ya%values))
   rx = xa
   ry = ya
   where (.not. both)
      rx%values = nan()
      ry%values = nan()
   end where
   return
end if
both = .not. (is_nan(xa%values) .or. is_nan(ya%values))
xa = subset(xa, both)
ya = subset(ya, both)
rx = returns(xa, type=t(1))
ry = returns(ya, type=t(2))
end subroutine paired_returns

!> pandas rolling correlation / covariance / variance on pairs with min_periods=0
subroutine rolling_pair_stats(a, b, lo, c, va, vb, sab, saa, sbb)
real(kind=dp), intent(in) :: a(:), b(:)
integer, intent(in) :: lo(:)
real(kind=dp), intent(out) :: c(:), va(:), vb(:), sab(:), saa(:), sbb(:)
logical :: ok(size(a))
integer :: i, n, k
real(kind=dp) :: ma, mb
ok = .not. (is_nan(a) .or. is_nan(b))
do i = 1, size(a)
   k = lo(i)
   n = count(ok(k:i))
   sab(i) = sum(a(k:i)*b(k:i), mask=ok(k:i))
   saa(i) = sum(a(k:i)**2, mask=ok(k:i))
   sbb(i) = sum(b(k:i)**2, mask=ok(k:i))
   if (n < 2) then
      c(i) = nan(); va(i) = nan(); vb(i) = nan()
   else
      ma = sum(a(k:i), mask=ok(k:i))/n
      mb = sum(b(k:i), mask=ok(k:i))/n
      c(i) = sum((a(k:i) - ma)*(b(k:i) - mb), mask=ok(k:i))/(n - 1)
      va(i) = sum((a(k:i) - ma)**2, mask=ok(k:i))/(n - 1)
      vb(i) = sum((b(k:i) - mb)**2, mask=ok(k:i))/(n - 1)
   end if
end do
end subroutine rolling_pair_stats

!> .true. where the values in the window are all equal (rolling max == min)
function constant_in_window(a, lo) result(c)
real(kind=dp), intent(in) :: a(:)
integer, intent(in) :: lo(:)
logical :: c(size(a))
integer :: i
do i = 1, size(a)
   if (all(is_nan(a(lo(i):i)))) then
      c(i) = .false.
   else
      c(i) = maxval(a(lo(i):i), mask=.not. is_nan(a(lo(i):i))) == &
         minval(a(lo(i):i), mask=.not. is_nan(a(lo(i):i)))
   end if
end do
end function constant_in_window

!> NaN for the ramp-up observations (keeping the dates)
subroutine blank_ramp(x, w)
type(tseries), intent(inout) :: x
type(window_t), intent(in) :: w
integer :: cutoff
if (n_obs(x) == 0) return
if (w%r_is_tenor) then
   cutoff = shift_date(x%dates(1), w%rt, 1)
   where (x%dates < cutoff) x%values = nan()
else
   x%values(1:min(w%r, n_obs(x))) = nan()
end if
end subroutine blank_ramp

!> rolling correlation of the returns of two price series (or of two return
!> series, with returns_given), on the dates of x
function correlation(x, y, w, returns_given, returns_type, assume_zero_mean) result(c)
type(tseries), intent(in) :: x, y
type(window_t), intent(in), optional :: w
logical, intent(in), optional :: returns_given, assume_zero_mean
integer, intent(in), optional :: returns_type
type(tseries) :: c, rx, ry
type(window_t) :: win
real(kind=dp), allocatable :: cv(:), va(:), vb(:), sab(:), saa(:), sbb(:)
integer, allocatable :: lo(:)
logical :: given_prices, zm
integer :: rt, n
win = normalize_window(n_obs(x), w)
if (n_obs(x) < 1) then
   c = x
   return
end if
given_prices = .true.
if (present(returns_given)) given_prices = .not. returns_given
zm = .false.
if (present(assume_zero_mean)) zm = assume_zero_mean
rt = returns_simple
if (present(returns_type)) rt = returns_type
call paired_returns(x, y, given_prices, rx, ry, [rt, rt])
n = n_obs(rx)
lo = window_bounds(rx%dates, win)
allocate (cv(n), va(n), vb(n), sab(n), saa(n), sbb(n))
call rolling_pair_stats(rx%values, ry%values, lo, cv, va, vb, sab, saa, sbb)
c = rx
if (zm) then
   c%values = sab/sqrt(saa*sbb)
else
   c%values = cv/sqrt(va*vb)
   where (constant_in_window(rx%values, lo) .or. constant_in_window(ry%values, lo)) c%values = nan()
end if
call blank_ramp(c, win)
c = interpolate(c, x%dates, interp_nan)
c = apply_ramp(c, win)
end function correlation

!> realized correlation as in a correlation swap: log returns, zero mean, over
!> n_days prices
function corr_swap_correlation(x, y, n_days, assume_zero_mean) result(c)
type(tseries), intent(in) :: x, y
integer, intent(in), optional :: n_days
logical, intent(in), optional :: assume_zero_mean
type(tseries) :: c
integer :: n
logical :: zm
n = min(n_obs(x), n_obs(y))
if (present(n_days)) n = n_days
zm = .true.
if (present(assume_zero_mean)) zm = assume_zero_mean
c = correlation(x, y, window(n - 1, n - 2), returns_type=returns_logarithmic, assume_zero_mean=zm)
end function corr_swap_correlation

!> rolling beta of the returns of x on those of the benchmark b (price series,
!> or return series with returns_given)
function beta(x, b, w, returns_given) result(r)
type(tseries), intent(in) :: x, b
type(window_t), intent(in), optional :: w
logical, intent(in), optional :: returns_given
type(tseries) :: r, rx, rb
type(window_t) :: win
real(kind=dp), allocatable :: cv(:), va(:), vb(:), sab(:), saa(:), sbb(:)
integer, allocatable :: lo(:)
logical :: given_prices
integer :: n
win = normalize_window(n_obs(x), w)
if (n_obs(x) < 1) then
   r = x
   return
end if
given_prices = .true.
if (present(returns_given)) given_prices = .not. returns_given
call paired_returns(x, b, given_prices, rx, rb)
n = n_obs(rx)
lo = window_bounds(rx%dates, win)
allocate (cv(n), va(n), vb(n), sab(n), saa(n), sbb(n))
call rolling_pair_stats(rx%values, rb%values, lo, cv, va, vb, sab, saa, sbb)
r = rx
r%values = cv/vb
where (constant_in_window(rb%values, lo)) r%values = nan()
r%values(1:min(3, n)) = nan()
call blank_ramp(r, win)
r = interpolate(r, x%dates, interp_nan)
r = apply_ramp(r, win)
end function beta

!> the largest fall from a running maximum within the values (NaN ignored)
real(kind=dp) function max_drawdown_in(v) result(dd)
real(kind=dp), intent(in) :: v(:)
real(kind=dp) :: peak, d
integer :: i
logical :: any_valid
peak = nan()
dd = huge(1.0_dp)
any_valid = .false.
do i = 1, size(v)
   if (.not. is_nan(v(i))) then
      if (is_nan(peak)) then
         peak = v(i)
      else
         peak = max(peak, v(i))
      end if
   end if
   if (is_nan(v(i)) .or. is_nan(peak)) cycle
   d = v(i)/peak - 1.0_dp
   if (is_nan(d)) cycle
   any_valid = .true.
   dd = min(dd, d)
end do
if (.not. any_valid) dd = nan()
end function max_drawdown_in

!> rolling maximum drawdown (a negative fraction)
function max_drawdown(x, w) result(y)
type(tseries), intent(in) :: x
type(window_t), intent(in), optional :: w
type(tseries) :: y
type(window_t) :: win
integer, allocatable :: lo(:)
integer :: i
win = normalize_window(n_obs(x), w)
lo = window_bounds(x%dates, win)
y = x
do i = 1, n_obs(x)
   y%values(i) = max_drawdown_in(x%values(lo(i):i))
end do
y = apply_ramp(y, win)
end function max_drawdown

!> day count fraction between two dates
real(kind=dp) function day_count_fraction(start, end, convention, frequency) result(f)
integer, intent(in) :: start, end
integer, intent(in), optional :: convention, frequency
integer :: c, fr, y, m, d, k, days_in_year
logical :: feb29
c = dcc_actual_360
if (present(convention)) c = convention
fr = pay_monthly
if (present(frequency)) fr = frequency
select case (c)
case (dcc_actual_360); f = (end - start)/360.0_dp
case (dcc_actual_364); f = (end - start)/364.0_dp
case (dcc_actual_365f); f = (end - start)/365.0_dp
case (dcc_actual_365_25); f = (end - start)/365.25_dp
case (dcc_one_one); f = 1.0_dp
case (dcc_actual_365l)
   if (fr == pay_annually) then
      feb29 = .false.
      do k = start + 1, end
         call date_to_ymd(k, y, m, d)
         if (m == 2 .and. d == 29) feb29 = .true.
      end do
      days_in_year = merge(366, 365, feb29)
   else
      call date_to_ymd(end, y, m, d)
      days_in_year = merge(366, 365, is_leap_year(y))
   end if
   f = real(end - start, dp)/days_in_year
case default
   call fqts_error('Unknown day count convention')
end select
end function day_count_fraction

!> excess return index of a price series over a benchmark series (common dates)
function excess_returns_pure(price_series, spot_curve) result(e)
type(tseries), intent(in) :: price_series, spot_curve
type(tseries) :: e, c, b
integer :: i
call align(price_series, spot_curve, interp_intersect, c, b)
e = c
do i = 2, n_obs(c)
   e%values(i) = e%values(i - 1)*(1.0_dp + c%values(i)/c%values(i - 1) - b%values(i)/b%values(i - 1))
end do
end function excess_returns_pure

!> excess return index of a price series over a constant rate, accrued with a day
!> count convention (Actual/360 by default)
function excess_returns(price_series, rate, convention) result(e)
type(tseries), intent(in) :: price_series
real(kind=dp), intent(in) :: rate
integer, intent(in), optional :: convention
type(tseries) :: e
integer :: j
real(kind=dp) :: fr
e = price_series
do j = 2, n_obs(price_series)
   fr = day_count_fraction(price_series%dates(j - 1), price_series%dates(j), convention)
   e%values(j) = e%values(j - 1) + price_series%values(j) - price_series%values(j - 1)*(1.0_dp + rate*fr)
end do
end function excess_returns

!> annualized return over the window ending at each date (0 at the first date)
function annualized_return(levels, w) result(r)
type(tseries), intent(in) :: levels
type(window_t), intent(in) :: w
type(tseries) :: r
integer :: i, s, n, sd
real(kind=dp) :: base
n = n_obs(levels)
r = levels
if (n == 0) return
r%values(1) = 0.0_dp
do i = 2, n
   if (w%w_is_tenor) then
      sd = shift_date(levels%dates(i), w%wt, -1)
      s = searchsorted_right(levels%dates, sd)
      base = nan()
      if (s > 0) then
         if (levels%dates(s) == sd) base = levels%values(s)
      end if
      r%values(i) = (levels%values(i)/base)**(365.25_dp/(levels%dates(i) - sd)) - 1.0_dp
   else
      s = max(1, i - w%w + 1)
      if (i <= w%w) s = 1
      r%values(i) = (levels%values(i)/levels%values(s))**(365.25_dp/(levels%dates(i) - levels%dates(s))) &
         - 1.0_dp
   end if
end do
end function annualized_return

!> rolling Sharpe ratio of an excess return series: annualized return over
!> annualized volatility (gs-quant get_ratio_pure)
function get_ratio_pure(er, w) result(r)
type(tseries), intent(in) :: er
type(window_t), intent(in), optional :: w
type(tseries) :: r, ann_ret, ann_vol, va, vb
type(window_t) :: win
logical :: long_enough
win = normalize_window(n_obs(er), w)
ann_ret = annualized_return(er, win)
if (win%w_is_tenor) then
   long_enough = shift_date(er%dates(n_obs(er)), win%wt, -1) >= er%dates(1)
else
   long_enough = win%w < n_obs(er)
end if
if (long_enough) then
   ann_vol = volatility(er, win)
   if (n_obs(ann_vol) > 0) ann_vol = tseries(ann_vol%dates(2:), ann_vol%values(2:))
else
   ann_vol = volatility(er)
end if
call align(ann_ret, ann_vol, interp_nan, va, vb)
r = va
r%values = va%values/vb%values*100.0_dp
r = apply_ramp(r, win)
end function get_ratio_pure

!> rolling Sharpe ratio of a price series over a constant risk-free rate (or of
!> an excess return series, with excess_returns_given)
function sharpe_ratio(x, rate, w, excess_returns_given) result(r)
type(tseries), intent(in) :: x
real(kind=dp), intent(in), optional :: rate
type(window_t), intent(in), optional :: w
logical, intent(in), optional :: excess_returns_given
type(tseries) :: r, er
logical :: given
real(kind=dp) :: rf
rf = 0.0_dp
if (present(rate)) rf = rate
given = .false.
if (present(excess_returns_given)) given = excess_returns_given
if (given) then
   er = x
else
   er = excess_returns(x, rf, dcc_actual_360)
end if
r = get_ratio_pure(er, w)
end function sharpe_ratio

end module fquant_ts_econometrics
