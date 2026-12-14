!> fquant-ts: time-series analytics for quantitative finance.
!>
!> A Fortran translation of the time-series analytics of gs-quant
!> (https://github.com/goldmansachs/gs-quant, Copyright Goldman Sachs, Apache
!> License 2.0). `use fquant_ts` gives access to everything.
module fquant_ts
use fqts_kinds, only: nan, is_nan, is_finite, verbose_warnings
use fqts_dates, only: ymd_to_date, date_to_ymd, parse_date, date_str, weekday, add_months, &
   date_range, bdate_range, infer_freq
use fqts_io, only: read_series_csv, read_series_table, write_series_csv, label_len
use fquant_ts_core
use fquant_ts_statistics
use fquant_ts_analysis
use fquant_ts_algebra
use fquant_ts_econometrics
use fquant_ts_technicals
use fquant_ts_datetime
implicit none
public
end module fquant_ts
