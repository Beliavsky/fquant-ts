!> statistics against gs-quant
program test_statistics
use fquant_ts
use fqts_test_utils
implicit none
type(window_t) :: wins(6)
character(len=8) :: wnames(6)
type(linear_regression) :: lr, lr0
type(rolling_linear_regression) :: rlr
type(tseries) :: t, last10(2), one_plus_r, rounded
integer :: k, d100, d300
type(window_t) :: w
character(len=:), allocatable :: nm

call load_reference()
call load_data()
wnames = [character(len=8) :: 'none', '22', '1m', 'w10r0', 'w2w_r1m', '3m']
wins(2) = window(22)
wins(3) = window('1m')
wins(4) = window(10, 0)
wins(5) = window('2w', '1m')
wins(6) = window('3m')
one_plus_r = r
one_plus_r%values = 1.0_dp + r%values
do k = 1, 6
   if (k == 1) then
      call check_series('min.none', min_(s))
      call check_series('max.none', max_(s))
      call check_series('range.none', range_(s))
      call check_series('mean.none', mean(s))
      call check_series('median.none', median(s))
      call check_series('sum.none', sum_(r))
      call check_series('product.none', product(one_plus_r))
      call check_series('std.none', std(r))
      call check_series('var.none', var(r))
      call check_series('zscores.none', zscores(s))
      call check('percentile.none', [percentile_value(s, 75.0_dp)])
      call check_series('max_drawdown.none', max_drawdown(s))
      cycle
   end if
   w = wins(k)
   nm = trim(wnames(k))
      call check_series('min.'//nm, min_(s, w))
      call check_series('max.'//nm, max_(s, w))
      call check_series('range.'//nm, range_(s, w))
      call check_series('mean.'//nm, mean(s, w))
      call check_series('median.'//nm, median(s, w))
      call check_series('sum.'//nm, sum_(r, w))
      call check_series('product.'//nm, product(one_plus_r, w))
      call check_series('std.'//nm, std(r, w))
      call check_series('var.'//nm, var(r, w))
      call check_series('zscores.'//nm, zscores(s, w))
      call check_series('percentile.'//nm, percentile(s, 75.0_dp, w))
      call check_series('max_drawdown.'//nm, max_drawdown(s, w))
end do
call check_series('mean.quadratic22', mean(r, window(22), quadratic=.true.))
call check_series('mean.list', mean_of([s, g], window(5)))
call check_series('min.list', min_of([s, g, short]))
call check_series('max.list', max_of([s, short], window(3, 0)))
t = returns(g)
call check_series('sum.list', sum_of([r, t], window(5)))
call check_series('sum.nan.1d', sum_(returns(sn), window('3d')))
call check_series('mean.nan.5', mean(sn, window(5)))
call check_series('std.nan.5', std(sn, window(5)))
rounded = s
rounded%values = round_even(s%values) ! as pandas round(0)
call check_series('mode.10', mode(rounded, window(10)))
call check_series('cov.22', cov(r, spy_r, window(22)))
call check_series('cov.1m', cov(r, spy_r, window('1m')))
call check_series('cov.short', cov(s, short, window(5, 0)))
call check_series('expstd', exponential_std(r))
call check_series('expstd.09', exponential_std(s, 0.9_dp))
call check_series('winsorize', winsorize(r, 2.5_dp))
call check_series('winsorize.w', winsorize(r, 1.5_dp, no_window(10)))
call check_series('percentiles.none', percentiles(s))
call check_series('percentiles.22', percentiles(s, w=window(22)))
call check_series('percentiles.xy', percentiles(s, g, window(30, 30)))
call check_series('percentiles.1m', percentiles(s, w=window('1m')))
call check('percentile.scalar', [percentile_value(s, 30.0_dp)])
call check_series('linear_trend', linear_trend(s))
d100 = s%dates(101)
d300 = s%dates(301)
call check_series('linear_trend.range', linear_trend(s, d100, d300))
call check_series('linear_trend.domain', linear_trend(s, d100, d300, extrapolate_both, domain=s))
call lr%init([spy_r, g_r], r)
call check('lr.coef', [lr%coefficient(0), lr%coefficient(1), lr%coefficient(2)])
call check('lr.r2', [lr%r_squared()])
call check('lr.sd', [lr%standard_deviation_of_errors()])
call check_series('lr.fitted', lr%fitted_values())
last10(1) = tseries(spy_r%dates(n_obs(spy_r) - 9:), spy_r%values(n_obs(spy_r) - 9:))
last10(2) = tseries(g_r%dates(n_obs(g_r) - 9:), g_r%values(n_obs(g_r) - 9:))
call check_series('lr.predict', lr%predict(last10))
call lr0%init([spy_r], r, fit_intercept=.false.)
call check('lr0.coef', [lr0%coefficient(1)])
call check('lr0.r2', [lr0%r_squared()])
call rlr%init([spy_r, g_r], r, 60)
call check_series('rlr.c0', rlr%coefficient(0), 1.0e-9_dp, 1.0e-8_dp)
call check_series('rlr.c1', rlr%coefficient(1), 1.0e-9_dp, 1.0e-8_dp)
call check_series('rlr.r2', rlr%r_squared(), 1.0e-9_dp, 1.0e-8_dp)
call check_series('rlr.fitted', rlr%fitted_values(), 1.0e-9_dp, 1.0e-8_dp)
call check_series('rlr.sd', rlr%standard_deviation_of_errors(), 1.0e-9_dp, 1.0e-8_dp)
call finish_tests()

contains

elemental real(kind=dp) function round_even(x) result(y)
real(kind=dp), intent(in) :: x
y = anint(x)
if (abs(x - aint(x)) == 0.5_dp) y = 2.0_dp*anint(x/2.0_dp)
end function round_even

end program test_statistics
