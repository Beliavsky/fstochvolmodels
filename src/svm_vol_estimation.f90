!> Realized-volatility estimation and point-in-time volatility forecasting.
!>
!> Translates the numerical core of estimation/{ohlc,realized_volatility}.py and
!> estimation/forecasting/{horizons,features,models,results,walk_forward}.py:
!>
!>  * per-bar OHLC variance estimators (Parkinson, Garman-Klass, Rogers-Satchell,
!>    close-to-close) and their aggregation to annualised volatility;
!>  * forward realized-variance and -volatility targets;
!>  * current, lagged, rolling-mean, linearly weighted and downside-return features;
!>  * five forecast models (expanding mean, persistence, EWMA, HAR by least squares,
!>    pooled OHLC by non-negative least squares) with fit and predict;
!>  * a purged expanding or rolling walk-forward forecast and its loss evaluation.
!>
!> pandas objects become plain arrays: a missing value is a NaN, a time series is a
!> vector, a DataFrame is a matrix with a separate vector of column names, and the
!> DatetimeIndex is replaced by 1-based row positions (0 meaning "none" where Python
!> returns None). Python's resampling and frequency inference are not reproduced:
!> estimate_hf_ohlc_vol averages per calendar date given as integers YYYYMMDD (the
!> same as resample("B") for weekday bars) and takes an explicit annualisation factor,
!> with ohlc_annualization_factor translating a pandas frequency string when wanted.
!> Least squares uses Householder QR instead of numpy's SVD (the same solution for a
!> design of full column rank) and NNLS is Lawson-Hanson, the algorithm of scipy's nnls.
!> Validation errors raised in Python stop the program here (error stop).
!>
!> Original Python code Copyright (c) 2024 Artur Sepp, MIT License.
module svm_vol_estimation
   use svm_kinds, only: dp, nan, is_nan, is_finite
   implicit none
   private

   !> OhlcEstimatorType
   integer, parameter, public :: OHLC_PARKINSON = 1, OHLC_GARMAN_KLASS = 2, OHLC_ROGERS_SATCHELL = 3, &
                                 OHLC_CLOSE_TO_CLOSE = 4
   !> VolatilityForecastModel
   integer, parameter, public :: VF_EXPANDING_MEAN = 1, VF_PERSISTENCE = 2, VF_EWMA = 3, VF_HAR = 4, &
                                 VF_POOLED_OHLC_NNLS = 5
   !> ForecastSpace / FeatureSpace
   integer, parameter, public :: SPACE_VOLATILITY = 1, SPACE_VARIANCE = 2
   !> length of feature and estimator names
   integer, parameter, public :: vol_name_len = 64

   !> ForecastHorizon: number of observation periods in a named horizon
   type, public :: forecast_horizon_t
      character(len=8) :: label = '1d'
      integer :: periods = 1
   end type forecast_horizon_t

   type(forecast_horizon_t), parameter, public :: TRADING_1D = forecast_horizon_t('1d', 1), &
                                                  TRADING_1W = forecast_horizon_t('1w', 5), &
                                                  TRADING_1M = forecast_horizon_t('1m', 21), &
                                                  CALENDAR_1D = forecast_horizon_t('1d', 1), &
                                                  CALENDAR_1W = forecast_horizon_t('1w', 7), &
                                                  CALENDAR_1M = forecast_horizon_t('1m', 30)

   !> VolForecastConfig: feature columns (into the feature matrix), forecast units, EWMA decay
   type, public :: vol_forecast_config_t
      integer, allocatable :: columns(:)
      integer :: space = SPACE_VOLATILITY
      real(dp) :: ewma_decay = 0.94_dp
   end type vol_forecast_config_t

   !> VolForecastFit; training_start/end are row positions in the caller's feature matrix
   type, public :: vol_forecast_fit_t
      integer :: model = 0
      type(vol_forecast_config_t) :: config
      real(dp) :: intercept = 0.0_dp
      real(dp), allocatable :: coefficients(:)
      integer :: training_start = 0, training_end = 0, n_obs = 0
      real(dp) :: residual_sum_squares = 0.0_dp
      logical :: has_ewma_state = .false.
      real(dp) :: ewma_state = 0.0_dp
   end type vol_forecast_fit_t

   !> VolForecastResult; positions are 1-based rows, 0 where Python has None
   type, public :: vol_forecast_result_t
      integer :: model = 0
      type(vol_forecast_config_t) :: config
      type(forecast_horizon_t) :: horizon
      real(dp) :: annualization_factor = 252.0_dp
      integer :: min_train_size = 0, refit_every = 0, window = 0   !< window 0: expanding
      integer, allocatable :: target_starts(:), target_ends(:)
      real(dp), allocatable :: predicted_variances(:), predicted_volatilities(:)
      real(dp), allocatable :: realized_variances(:), realized_volatilities(:)
      integer, allocatable :: refit_ids(:), training_starts(:), training_ends(:), training_n_obs(:)
      type(vol_forecast_fit_t), allocatable :: fits(:)
      integer, allocatable :: refit_origins(:)
   end type vol_forecast_result_t

   !> VolForecastEvaluation
   type, public :: vol_forecast_evaluation_t
      integer :: model = 0, horizon_periods = 0, n_obs = 0
      real(dp) :: volatility_rmse = 0.0_dp, volatility_mae = 0.0_dp, volatility_bias = 0.0_dp
      real(dp) :: variance_mse = 0.0_dp, variance_qlike = 0.0_dp
   end type vol_forecast_evaluation_t

   !> VolForecastComparison: positive gains mean a lower loss than the benchmark
   type, public :: vol_forecast_comparison_t
      integer :: model = 0, benchmark_model = 0, horizon_periods = 0, n_obs = 0
      real(dp) :: volatility_rmse_gain = 0.0_dp, volatility_mae_gain = 0.0_dp
      real(dp) :: absolute_volatility_bias_gain = 0.0_dp, variance_mse_gain = 0.0_dp, variance_qlike_gain = 0.0_dp
   end type vol_forecast_comparison_t

   public :: ohlc_estimator_name, estimate_ohlc_var, estimate_ohlc_variances, estimate_hf_ohlc_vol
   public :: ohlc_annualization_factor, day_of_week_yyyymmdd
   public :: make_forward_variance_target, make_forward_volatility_target
   public :: build_volatility_features, feature_columns
   public :: vol_forecast_config, fit_volatility_forecaster, predict_volatility_forecaster, forecast_var_vol
   public :: walk_forward_volatility_forecast, evaluate_volatility_forecast, compare_volatility_forecasts
   public :: lstsq_qr, nnls

contains

   ! ------------------------------------------------------------------ OHLC estimators

   !> lower-case estimator name used as a column name, e.g. "rogers_satchell"
   function ohlc_estimator_name(estimator) result(name)
      integer, intent(in) :: estimator
      character(len=:), allocatable :: name
      select case (estimator)
      case (OHLC_PARKINSON)
         name = 'parkinson'
      case (OHLC_GARMAN_KLASS)
         name = 'garman_klass'
      case (OHLC_ROGERS_SATCHELL)
         name = 'rogers_satchell'
      case (OHLC_CLOSE_TO_CLOSE)
         name = 'close_to_close'
      case default
         error stop 'ohlc_estimator_name: unknown estimator'
      end select
   end function ohlc_estimator_name

   !> estimate_ohlc_var: per-bar variance in log-price units; all NaN when fewer than
   !> min_size (default 2) bars are given (Python returns a scalar NaN)
   function estimate_ohlc_var(open, high, low, close, estimator, min_size) result(v)
      real(dp), intent(in) :: open(:), high(:), low(:), close(:)
      integer, intent(in), optional :: estimator, min_size
      real(dp), allocatable :: v(:)
      real(dp), allocatable :: lo(:), lh(:), ll(:), lc(:)
      integer :: n, est, ms
      n = size(open)
      if (size(high) /= n .or. size(low) /= n .or. size(close) /= n) &
         error stop 'estimate_ohlc_var: open, high, low and close must have equal lengths'
      est = OHLC_PARKINSON
      if (present(estimator)) est = estimator
      ms = 2
      if (present(min_size)) ms = min_size
      allocate (v(n))
      if (n == 0 .or. n < ms) then
         v = nan()
         return
      end if
      lo = log(open)
      lh = log(high)
      ll = log(low)
      lc = log(close)
      select case (est)
      case (OHLC_CLOSE_TO_CLOSE)
         v(1) = nan()
         v(2:) = (lc(2:) - lc(:n - 1))**2
      case (OHLC_PARKINSON)
         v = (lh - ll)**2/(4.0_dp*log(2.0_dp))
      case (OHLC_GARMAN_KLASS)
         v = 0.5_dp*(lh - ll)**2 - (2.0_dp*log(2.0_dp) - 1.0_dp)*(lc - lo)**2
      case (OHLC_ROGERS_SATCHELL)
         v = (lh - lc)*(lh - lo) + (ll - lc)*(ll - lo)
      case default
         error stop 'estimate_ohlc_var: unknown estimator'
      end select
   end function estimate_ohlc_var

   !> estimate_ohlc_variances: one column per estimator (default all four, in enum order);
   !> names, if present, receives the lower-case column names
   function estimate_ohlc_variances(open, high, low, close, estimators, min_size, names) result(v)
      real(dp), intent(in) :: open(:), high(:), low(:), close(:)
      integer, intent(in), optional :: estimators(:), min_size
      character(len=vol_name_len), allocatable, intent(out), optional :: names(:)
      real(dp), allocatable :: v(:, :)
      integer, allocatable :: est(:)
      integer :: j, ms
      if (present(estimators)) then
         est = estimators
      else
         est = [OHLC_PARKINSON, OHLC_GARMAN_KLASS, OHLC_ROGERS_SATCHELL, OHLC_CLOSE_TO_CLOSE]
      end if
      ms = 2
      if (present(min_size)) ms = min_size
      if (ms < 1) error stop 'estimate_ohlc_variances: min_size must be strictly positive'
      if (size(est) == 0) error stop 'estimate_ohlc_variances: ohlc_estimator_types must not be empty'
      do j = 2, size(est)
         if (any(est(:j - 1) == est(j))) error stop 'estimate_ohlc_variances: duplicate estimators'
      end do
      allocate (v(size(open), size(est)))
      if (present(names)) allocate (names(size(est)))
      do j = 1, size(est)
         v(:, j) = estimate_ohlc_var(open, high, low, close, est(j), ms)
         if (present(names)) names(j) = ohlc_estimator_name(est(j))
      end do
   end function estimate_ohlc_variances

   !> estimate_hf_ohlc_vol: annualised volatility from OHLC bars.
   !> With dates (YYYYMMDD per bar, nondecreasing) and aggregate (default true) the per-bar
   !> variances are averaged per date, ignoring NaN as pandas does (resample("B") for
   !> weekday bars, without inserting rows for empty days); labels returns the dates.
   !> Without aggregation labels returns the dates or, without dates, the bar positions.
   !> annualization_factor defaults to 252, which Python infers for business days.
   !> exclude_weekends (needs dates) drops Saturday and Sunday rows.
   subroutine estimate_hf_ohlc_vol(open, high, low, close, vols, labels, estimator, annualization_factor, &
                                   dates, aggregate, exclude_weekends)
      real(dp), intent(in) :: open(:), high(:), low(:), close(:)
      real(dp), allocatable, intent(out) :: vols(:)
      integer, allocatable, intent(out) :: labels(:)
      integer, intent(in), optional :: estimator, dates(:)
      real(dp), intent(in), optional :: annualization_factor
      logical, intent(in), optional :: aggregate, exclude_weekends
      real(dp), allocatable :: v(:), agg(:)
      integer, allocatable :: lab(:)
      logical, allocatable :: keep(:)
      logical :: do_agg, excl
      real(dp) :: af, s
      integer :: n, i, j, k, cnt, i0
      n = size(open)
      af = 252.0_dp
      if (present(annualization_factor)) af = annualization_factor
      do_agg = present(dates)
      if (present(aggregate)) do_agg = aggregate .and. present(dates)
      excl = .false.
      if (present(exclude_weekends)) excl = exclude_weekends
      if (excl .and. .not. present(dates)) error stop 'estimate_hf_ohlc_vol: exclude_weekends needs dates'
      if (present(dates)) then
         if (size(dates) /= n) error stop 'estimate_hf_ohlc_vol: dates must have one entry per bar'
      end if
      v = estimate_ohlc_var(open, high, low, close, estimator)
      if (n < 2) then
         allocate (vols(0), labels(0))
         return
      end if
      if (do_agg) then
         allocate (agg(n), lab(n))
         k = 0
         i0 = 1
         do i = 1, n
            if (i < n) then
               if (dates(i + 1) == dates(i)) cycle
               if (dates(i + 1) < dates(i)) error stop 'estimate_hf_ohlc_vol: dates must be nondecreasing'
            end if
            s = 0.0_dp
            cnt = 0
            do j = i0, i
               if (.not. is_nan(v(j))) then
                  s = s + v(j)
                  cnt = cnt + 1
               end if
            end do
            k = k + 1
            lab(k) = dates(i)
            agg(k) = merge(s/max(cnt, 1), nan(), cnt > 0)
            i0 = i + 1
         end do
         v = agg(:k)
         lab = lab(:k)
      else if (present(dates)) then
         lab = dates
      else
         lab = [(i, i=1, n)]
      end if
      vols = sqrt(af*v)
      if (excl) then
         allocate (keep(size(lab)))
         do i = 1, size(lab)
            keep(i) = day_of_week_yyyymmdd(lab(i)) < 5
         end do
         vols = pack(vols, keep)
         lab = pack(lab, keep)
      end if
      call move_alloc(lab, labels)
   end subroutine estimate_hf_ohlc_vol

   !> day of the week of a date YYYYMMDD, Monday = 0 ... Sunday = 6 (pandas dayofweek)
   pure integer function day_of_week_yyyymmdd(yyyymmdd) result(dow)
      integer, intent(in) :: yyyymmdd
      integer, parameter :: t(12) = [0, 3, 2, 5, 0, 3, 5, 1, 4, 6, 2, 4]
      integer :: y, m, d
      y = yyyymmdd/10000
      m = mod(yyyymmdd/100, 100)
      d = mod(yyyymmdd, 100)
      if (m < 3) y = y - 1
      dow = mod(y + y/4 - y/100 + y/400 + t(m) + d, 7)   ! Sunday = 0
      dow = mod(dow + 6, 7)
   end function day_of_week_yyyymmdd

   !> _annualization_factor: periods per year of a pandas frequency string such as
   !> "B", "W-FRI", "2B" or "15MIN"; unknown strings give 252 with known = .false.
   !> (Python warns)
   function ohlc_annualization_factor(frequency, known) result(af)
      character(len=*), intent(in) :: frequency
      logical, intent(out), optional :: known
      real(dp) :: af
      character(len=:), allocatable :: f, base
      integer :: i, i1, i2, mult
      logical :: ok
      af = 252.0_dp
      ok = .false.
      f = trim(adjustl(frequency))
      do i = 1, len(f)
         if (f(i:i) >= 'a' .and. f(i:i) <= 'z') f(i:i) = achar(iachar(f(i:i)) - 32)
      end do
      i1 = 1
      do while (i1 <= len(f))
         if (f(i1:i1) < '0' .or. f(i1:i1) > '9') exit
         i1 = i1 + 1
      end do
      mult = 1
      if (i1 > 1) read (f(:i1 - 1), *) mult
      i2 = i1
      do while (i2 <= len(f))
         if (f(i2:i2) < 'A' .or. f(i2:i2) > 'Z') exit
         i2 = i2 + 1
      end do
      base = f(i1:i2 - 1)
      if (len(base) > 0 .and. mult > 0) then
         ok = .true.
         if (i2 <= len(f)) then                 ! optional "-LETTERS" anchor
            ok = f(i2:i2) == '-' .and. i2 < len(f)
            do i = i2 + 1, len(f)
               if (f(i:i) < 'A' .or. f(i:i) > 'Z') ok = .false.
            end do
         end if
      end if
      if (ok) then
         select case (base)
         case ('B', 'C')
            af = 252.0_dp
         case ('D')
            af = 365.0_dp
         case ('W', 'WE')
            af = 52.0_dp
         case ('M', 'ME', 'MS', 'BM', 'BME', 'BMS')
            af = 12.0_dp
         case ('Q', 'QE', 'QS', 'BQ', 'BQS')
            af = 4.0_dp
         case ('Y', 'YE', 'YS', 'A')
            af = 1.0_dp
         case ('H')
            af = 252.0_dp*24.0_dp
         case ('MIN', 'T')
            af = 252.0_dp*24.0_dp*60.0_dp
         case default
            ok = .false.
         end select
         if (ok) af = af/mult
      end if
      if (.not. ok) af = 252.0_dp
      if (present(known)) known = ok
   end function ohlc_annualization_factor

   ! ------------------------------------------------------------------ targets

   !> make_forward_variance_target: annualization_factor * mean(v(t+1), ..., v(t+h)) at
   !> origin t, NaN when the window is incomplete or holds a NaN
   function make_forward_variance_target(per_period_variance, horizon, annualization_factor) result(target)
      real(dp), intent(in) :: per_period_variance(:)
      type(forecast_horizon_t), intent(in) :: horizon
      real(dp), intent(in) :: annualization_factor
      real(dp), allocatable :: target(:)
      real(dp), allocatable :: m(:)
      integer :: n, h, i
      call check_nonneg(per_period_variance, 'make_forward_variance_target: per_period_variance')
      call check_horizon(horizon)
      call check_annualization(annualization_factor)
      n = size(per_period_variance)
      h = horizon%periods
      m = rolling_mean(per_period_variance, h)
      allocate (target(n))
      target = nan()
      do i = 1, n - h
         target(i) = annualization_factor*m(i + h)
      end do
   end function make_forward_variance_target

   !> make_forward_volatility_target: square root of the forward variance target
   function make_forward_volatility_target(per_period_variance, horizon, annualization_factor) result(target)
      real(dp), intent(in) :: per_period_variance(:)
      type(forecast_horizon_t), intent(in) :: horizon
      real(dp), intent(in) :: annualization_factor
      real(dp), allocatable :: target(:)
      target = sqrt(make_forward_variance_target(per_period_variance, horizon, annualization_factor))
   end function make_forward_volatility_target

   ! ------------------------------------------------------------------ features

   !> build_volatility_features: for every variance column, in this order, the current
   !> value, each lag, and for each window above one its rolling mean and linearly
   !> weighted mean (weights 1..w, oldest first), all annualised and in volatility
   !> (square root) or variance units; then, with adjusted_returns, the downside-return
   !> leverage feature. Names follow Python, e.g. "parkinson_mean5_vol".
   !> Defaults: windows [1, 5, 21], lags [1], annualization 252, volatility space.
   subroutine build_volatility_features(variances, names, features, feature_names, adjusted_returns, windows, &
                                        lags, annualization_factor, feature_space)
      real(dp), intent(in) :: variances(:, :)
      character(len=*), intent(in) :: names(:)
      real(dp), allocatable, intent(out) :: features(:, :)
      character(len=vol_name_len), allocatable, intent(out) :: feature_names(:)
      real(dp), intent(in), optional :: adjusted_returns(:)
      integer, intent(in), optional :: windows(:), lags(:)
      real(dp), intent(in), optional :: annualization_factor
      integer, intent(in), optional :: feature_space
      integer, allocatable :: win(:), lag(:)
      real(dp) :: af
      integer :: space, n, k, j, i, nf, c
      character(len=3) :: suffix
      character(len=16) :: buf
      n = size(variances, 1)
      k = size(variances, 2)
      win = [1, 5, 21]
      if (present(windows)) win = windows
      lag = [1]
      if (present(lags)) lag = lags
      af = 252.0_dp
      if (present(annualization_factor)) af = annualization_factor
      space = SPACE_VOLATILITY
      if (present(feature_space)) space = feature_space
      if (k == 0) error stop 'build_volatility_features: per_period_variances must contain at least one column'
      if (size(names) /= k) error stop 'build_volatility_features: one name per variance column'
      do j = 2, k
         if (any(names(:j - 1) == names(j))) error stop 'build_volatility_features: column names must be unique'
      end do
      call check_nonneg(reshape(variances, [n*k]), 'build_volatility_features: per_period_variances')
      call check_periods(win, 'windows', .false.)
      call check_periods(lag, 'lags', .true.)
      call check_annualization(af)
      if (space /= SPACE_VOLATILITY .and. space /= SPACE_VARIANCE) &
         error stop "build_volatility_features: feature_space must be 'volatility' or 'variance'"
      suffix = merge('vol', 'var', space == SPACE_VOLATILITY)
      nf = k*(1 + size(lag) + 2*count(win > 1))
      if (present(adjusted_returns)) nf = nf + 1
      allocate (features(n, nf), feature_names(nf))
      c = 0
      do j = 1, k
         c = c + 1
         feature_names(c) = trim(names(j))//'_current_'//suffix
         features(:, c) = to_space(af*variances(:, j), space)
         do i = 1, size(lag)
            c = c + 1
            write (buf, '(i0)') lag(i)
            feature_names(c) = trim(names(j))//'_lag'//trim(buf)//'_'//suffix
            features(:, c) = to_space(af*shift_down(variances(:, j), lag(i)), space)
         end do
         do i = 1, size(win)
            if (win(i) == 1) cycle
            write (buf, '(i0)') win(i)
            c = c + 1
            feature_names(c) = trim(names(j))//'_mean'//trim(buf)//'_'//suffix
            features(:, c) = to_space(af*rolling_mean(variances(:, j), win(i)), space)
            c = c + 1
            feature_names(c) = trim(names(j))//'_lwma'//trim(buf)//'_'//suffix
            features(:, c) = to_space(af*rolling_lwma(variances(:, j), win(i)), space)
         end do
      end do
      if (present(adjusted_returns)) then
         if (size(adjusted_returns) /= n) error stop 'build_volatility_features: adjusted_returns must match the rows'
         if (any(.not. is_finite(adjusted_returns) .and. .not. is_nan(adjusted_returns))) &
            error stop 'build_volatility_features: adjusted_returns values must be finite or missing'
         c = c + 1
         feature_names(c) = 'downside_return_current_'//suffix
         do i = 1, n
            if (is_nan(adjusted_returns(i))) then
               features(i, c) = nan()
            else if (space == SPACE_VOLATILITY) then
               features(i, c) = sqrt(af)*max(-adjusted_returns(i), 0.0_dp)
            else
               features(i, c) = af*max(-adjusted_returns(i), 0.0_dp)**2
            end if
         end do
      end if
   end subroutine build_volatility_features

   !> column positions of the wanted feature names; error stop if one is missing
   function feature_columns(names, wanted) result(cols)
      character(len=*), intent(in) :: names(:), wanted(:)
      integer, allocatable :: cols(:)
      integer :: i, j
      allocate (cols(size(wanted)))
      do i = 1, size(wanted)
         cols(i) = 0
         do j = 1, size(names)
            if (trim(names(j)) == trim(wanted(i))) then
               cols(i) = j
               exit
            end if
         end do
         if (cols(i) == 0) then
            write (*, '(a,a)') 'feature_columns: features are missing required column ', trim(wanted(i))
            error stop 1
         end if
      end do
   end function feature_columns

   ! ------------------------------------------------------------------ models

   !> VolForecastConfig constructor with Python's validation
   function vol_forecast_config(columns, forecast_space, ewma_decay) result(cfg)
      integer, intent(in), optional :: columns(:), forecast_space
      real(dp), intent(in), optional :: ewma_decay
      type(vol_forecast_config_t) :: cfg
      integer :: j
      if (present(columns)) then
         cfg%columns = columns
      else
         allocate (cfg%columns(0))
      end if
      do j = 2, size(cfg%columns)
         if (any(cfg%columns(:j - 1) == cfg%columns(j))) error stop 'vol_forecast_config: feature_names must be unique'
      end do
      if (any(cfg%columns < 1)) error stop 'vol_forecast_config: feature columns must be positive'
      if (present(forecast_space)) cfg%space = forecast_space
      if (cfg%space /= SPACE_VOLATILITY .and. cfg%space /= SPACE_VARIANCE) &
         error stop "vol_forecast_config: forecast_space must be 'volatility' or 'variance'"
      if (present(ewma_decay)) cfg%ewma_decay = ewma_decay
      if (.not. is_finite(cfg%ewma_decay) .or. cfg%ewma_decay < 0.0_dp .or. cfg%ewma_decay >= 1.0_dp) &
         error stop 'vol_forecast_config: ewma_decay must be finite and in [0, 1)'
   end function vol_forecast_config

   !> fit_volatility_forecaster on an already eligible training window. Rows with a NaN
   !> target or requested feature are dropped. row_offset (default 0) is added to the
   !> reported training_start/end, so a slice of a larger sample reports its positions.
   function fit_volatility_forecaster(features, target, model, config, row_offset) result(fit)
      real(dp), intent(in) :: features(:, :), target(:)
      integer, intent(in) :: model
      type(vol_forecast_config_t), intent(in), optional :: config
      integer, intent(in), optional :: row_offset
      type(vol_forecast_fit_t) :: fit
      type(vol_forecast_config_t) :: cfg
      integer, allocatable :: rows(:)
      real(dp), allocatable :: y(:), design(:, :), params(:), fitted(:), resid(:)
      integer :: n, p, i, off
      if (present(config)) then
         cfg = config
      else
         cfg = vol_forecast_config()
      end if
      off = 0
      if (present(row_offset)) off = row_offset
      call validate_model_config(model, cfg)
      n = size(target)
      if (size(features, 1) /= n) error stop 'fit_volatility_forecaster: target index must exactly match features'
      call validate_feature_values(features, cfg%columns, .true.)
      call check_nonneg(target, 'fit_volatility_forecaster: target')
      rows = complete_rows(features, target, cfg%columns, 1, n)
      p = size(cfg%columns)
      call validate_training_size(model, size(rows), p)
      y = target(rows)
      fit%model = model
      fit%config = cfg
      select case (model)
      case (VF_EXPANDING_MEAN)
         fit%intercept = sum(y)/size(y)
         allocate (fit%coefficients(0))
         fitted = spread(fit%intercept, 1, size(y))
      case (VF_PERSISTENCE)
         fit%intercept = 0.0_dp
         fit%coefficients = [1.0_dp]
         fitted = features(rows, cfg%columns(1))
      case (VF_EWMA)
         fit%intercept = 0.0_dp
         allocate (fit%coefficients(0))
         fitted = ewma_path(features(rows, cfg%columns(1)), cfg%ewma_decay, fit%ewma_state)
         fit%has_ewma_state = .true.
      case default
         allocate (design(size(rows), p + 1))
         design(:, 1) = 1.0_dp
         do i = 1, p
            design(:, i + 1) = features(rows, cfg%columns(i))
         end do
         if (model == VF_HAR) then
            params = lstsq_qr(design, y)
         else
            params = nnls(design, y)
         end if
         fit%intercept = params(1)
         fit%coefficients = params(2:)
         fitted = matmul(design, params)
      end select
      resid = y - fitted
      fit%residual_sum_squares = dot_product(resid, resid)
      fit%training_start = rows(1) + off
      fit%training_end = rows(size(rows)) + off
      fit%n_obs = size(rows)
   end function fit_volatility_forecaster

   !> predict_volatility_forecaster for the rows of features (complete in the fitted
   !> columns), in the fitted space, floored at zero. first_row is the position of
   !> features(1, :) in the sample the fit's positions refer to; EWMA requires it to be
   !> after training_end and filters the rows in order from the fitted state.
   function predict_volatility_forecaster(fit, features, first_row) result(values)
      type(vol_forecast_fit_t), intent(in) :: fit
      real(dp), intent(in) :: features(:, :)
      integer, intent(in), optional :: first_row
      real(dp), allocatable :: values(:)
      real(dp) :: state
      integer :: n, i
      n = size(features, 1)
      call validate_feature_values(features, fit%config%columns, .false.)
      allocate (values(n))
      if (n == 0) return
      select case (fit%model)
      case (VF_EXPANDING_MEAN)
         values = fit%intercept
      case (VF_EWMA)
         if (.not. present(first_row)) error stop 'predict_volatility_forecaster: EWMA needs first_row'
         if (first_row <= fit%training_end) &
            error stop 'predict_volatility_forecaster: EWMA prediction rows must be strictly after training_end'
         if (.not. fit%has_ewma_state) error stop 'predict_volatility_forecaster: EWMA fit is missing its filtered state'
         state = fit%ewma_state
         do i = 1, n
            state = fit%config%ewma_decay*state + (1.0_dp - fit%config%ewma_decay)*features(i, fit%config%columns(1))
            values(i) = state
         end do
      case default
         values = fit%intercept + matmul(features(:, fit%config%columns), fit%coefficients)
      end select
      values = max(values, 0.0_dp)
      if (.not. all(is_finite(values))) error stop 'predict_volatility_forecaster: model produced non-finite predictions'
   end function predict_volatility_forecaster

   !> VolForecastPrediction.to_frame: annualised variance and volatility from forecasts
   !> in the given space
   subroutine forecast_var_vol(values, space, variance, volatility)
      real(dp), intent(in) :: values(:)
      integer, intent(in) :: space
      real(dp), allocatable, intent(out) :: variance(:), volatility(:)
      if (space == SPACE_VOLATILITY) then
         volatility = values
         variance = values**2
      else
         variance = values
         volatility = sqrt(values)
      end if
   end subroutine forecast_var_vol

   ! ------------------------------------------------------------------ walk-forward

   !> walk_forward_volatility_forecast: at origin t the latest training target origin is
   !> t - horizon, so every training target has completed by t. window (default 0)
   !> keeps that many eligible rows (0: expanding). Parameters are refitted every
   !> refit_every origins; a refit with fewer than min_train_size complete rows leaves
   !> the origin without a forecast. Defaults: 252, 504, 21 as in Python.
   function walk_forward_volatility_forecast(features, per_period_variance, horizon, model, config, &
                                             annualization_factor, min_train_size, refit_every, window) result(res)
      real(dp), intent(in) :: features(:, :), per_period_variance(:)
      type(forecast_horizon_t), intent(in) :: horizon
      integer, intent(in) :: model
      type(vol_forecast_config_t), intent(in), optional :: config
      real(dp), intent(in), optional :: annualization_factor
      integer, intent(in), optional :: min_train_size, refit_every, window
      type(vol_forecast_result_t) :: res
      type(vol_forecast_config_t) :: cfg
      type(vol_forecast_fit_t), allocatable :: fits(:), tmp(:)
      type(vol_forecast_fit_t) :: active
      real(dp), allocatable :: fit_target(:), pred(:), pv(:), pvol(:)
      real(dp) :: af
      integer :: n, h, mts, every, win, origin, eligible_end, eligible_start, nfit, active_id, last_refit, &
                 first, i
      logical :: has_active
      if (present(config)) then
         cfg = config
      else
         cfg = vol_forecast_config()
      end if
      af = 252.0_dp
      if (present(annualization_factor)) af = annualization_factor
      mts = 504
      if (present(min_train_size)) mts = min_train_size
      every = 21
      if (present(refit_every)) every = refit_every
      win = 0
      if (present(window)) win = window
      call validate_model_config(model, cfg)
      if (mts < 1) error stop 'walk_forward_volatility_forecast: min_train_size must be strictly positive'
      if (every < 1) error stop 'walk_forward_volatility_forecast: refit_every must be strictly positive'
      if (win < 0) error stop 'walk_forward_volatility_forecast: window must be strictly positive'
      if (win > 0 .and. win < mts) error stop 'walk_forward_volatility_forecast: window must be at least min_train_size'
      call validate_training_size(model, mts, size(cfg%columns))
      call validate_feature_values(features, cfg%columns, .true.)
      n = size(features, 1)
      if (size(per_period_variance) /= n) &
         error stop 'walk_forward_volatility_forecast: per_period_variance index must exactly match features'
      h = horizon%periods
      res%model = model
      res%config = cfg
      res%horizon = horizon
      res%annualization_factor = af
      res%min_train_size = mts
      res%refit_every = every
      res%window = win
      res%realized_variances = make_forward_variance_target(per_period_variance, horizon, af)
      res%realized_volatilities = make_forward_volatility_target(per_period_variance, horizon, af)
      if (cfg%space == SPACE_VARIANCE) then
         fit_target = res%realized_variances
      else
         fit_target = res%realized_volatilities
      end if
      allocate (res%predicted_variances(n), res%predicted_volatilities(n))
      res%predicted_variances = nan()
      res%predicted_volatilities = nan()
      allocate (res%refit_ids(n), res%training_starts(n), res%training_ends(n), res%training_n_obs(n))
      res%refit_ids = 0
      res%training_starts = 0
      res%training_ends = 0
      res%training_n_obs = 0
      allocate (fits(8), res%refit_origins(0))
      nfit = 0
      has_active = .false.
      active_id = 0
      last_refit = -huge(1)
      do origin = 1, n
         eligible_end = origin - h
         if (eligible_end < 1) cycle
         if (.not. has_active .or. origin - last_refit >= every) then
            eligible_start = 1
            if (win > 0) eligible_start = max(1, eligible_end - win + 1)
            if (size(complete_rows(features, fit_target, cfg%columns, eligible_start, eligible_end)) < mts) then
               has_active = .false.
               active_id = 0
               cycle
            end if
            active = fit_volatility_forecaster(features(eligible_start:eligible_end, :), &
                                               fit_target(eligible_start:eligible_end), model, cfg, eligible_start - 1)
            if (nfit == size(fits)) then
               allocate (tmp(2*nfit))
               tmp(:nfit) = fits
               call move_alloc(tmp, fits)
            end if
            nfit = nfit + 1
            fits(nfit) = active
            res%refit_origins = [res%refit_origins, origin]
            active_id = nfit
            has_active = .true.
            last_refit = origin
         end if
         if (.not. has_active) cycle
         res%refit_ids(origin) = active_id
         res%training_starts(origin) = active%training_start
         res%training_ends(origin) = active%training_end
         res%training_n_obs(origin) = active%n_obs
         first = origin
         if (model == VF_EWMA) first = active%training_end + 1
         if (size(cfg%columns) > 0) then
            if (any(is_nan(features(first:origin, cfg%columns)))) cycle
         end if
         pred = predict_volatility_forecaster(active, features(first:origin, :), first)
         call forecast_var_vol(pred(size(pred):), cfg%space, pv, pvol)
         res%predicted_variances(origin) = pv(1)
         res%predicted_volatilities(origin) = pvol(1)
      end do
      res%fits = fits(:nfit)
      allocate (res%target_starts(n), res%target_ends(n))
      do i = 1, n
         res%target_starts(i) = merge(i + 1, 0, i + 1 <= n)
         res%target_ends(i) = merge(i + h, 0, i + h <= n)
      end do
   end function walk_forward_volatility_forecast

   !> evaluate_volatility_forecast on rows with complete predictions and targets; QLIKE is
   !> mean(r - log r - 1) with r = max(realized, floor)/max(predicted, floor)
   function evaluate_volatility_forecast(result, variance_floor) result(ev)
      type(vol_forecast_result_t), intent(in) :: result
      real(dp), intent(in), optional :: variance_floor
      type(vol_forecast_evaluation_t) :: ev
      logical, allocatable :: valid(:)
      real(dp) :: floor
      floor = 1.0e-12_dp
      if (present(variance_floor)) floor = variance_floor
      call check_floor(floor)
      valid = is_finite(result%predicted_variances) .and. is_finite(result%predicted_volatilities) .and. &
              is_finite(result%realized_variances) .and. is_finite(result%realized_volatilities)
      ev = evaluate_arrays(result, valid, floor)
   end function evaluate_volatility_forecast

   !> compare_volatility_forecasts on the common set of valid origins
   function compare_volatility_forecasts(result, benchmark, variance_floor) result(cmp)
      type(vol_forecast_result_t), intent(in) :: result, benchmark
      real(dp), intent(in), optional :: variance_floor
      type(vol_forecast_comparison_t) :: cmp
      type(vol_forecast_evaluation_t) :: er, eb
      logical, allocatable :: valid(:)
      real(dp) :: floor
      if (size(result%predicted_variances) /= size(benchmark%predicted_variances)) &
         error stop 'compare_volatility_forecasts: result and benchmark origins must exactly match'
      if (result%horizon%periods /= benchmark%horizon%periods .or. result%horizon%label /= benchmark%horizon%label) &
         error stop 'compare_volatility_forecasts: result and benchmark horizons must match'
      if (result%annualization_factor /= benchmark%annualization_factor) &
         error stop 'compare_volatility_forecasts: result and benchmark annualization factors must match'
      floor = 1.0e-12_dp
      if (present(variance_floor)) floor = variance_floor
      call check_floor(floor)
      if (.not. all_close(result%realized_variances, benchmark%realized_variances)) &
         error stop 'compare_volatility_forecasts: result and benchmark realized variances must match'
      if (.not. all_close(result%realized_volatilities, benchmark%realized_volatilities)) &
         error stop 'compare_volatility_forecasts: result and benchmark realized volatilities must match'
      valid = is_finite(result%predicted_variances) .and. is_finite(result%predicted_volatilities) .and. &
              is_finite(result%realized_variances) .and. is_finite(result%realized_volatilities) .and. &
              is_finite(benchmark%predicted_variances) .and. is_finite(benchmark%predicted_volatilities)
      er = evaluate_arrays(result, valid, floor)
      eb = evaluate_arrays(benchmark, valid, floor)
      cmp%model = result%model
      cmp%benchmark_model = benchmark%model
      cmp%horizon_periods = result%horizon%periods
      cmp%n_obs = er%n_obs
      cmp%volatility_rmse_gain = eb%volatility_rmse - er%volatility_rmse
      cmp%volatility_mae_gain = eb%volatility_mae - er%volatility_mae
      cmp%absolute_volatility_bias_gain = abs(eb%volatility_bias) - abs(er%volatility_bias)
      cmp%variance_mse_gain = eb%variance_mse - er%variance_mse
      cmp%variance_qlike_gain = eb%variance_qlike - er%variance_qlike
   end function compare_volatility_forecasts

   ! ------------------------------------------------------------------ linear algebra

   !> least-squares solution of a x = b by Householder QR (a of full column rank)
   function lstsq_qr(a, b) result(x)
      real(dp), intent(in) :: a(:, :), b(:)
      real(dp), allocatable :: x(:)
      real(dp), allocatable :: r(:, :), y(:), v(:)
      real(dp) :: alpha, vnorm2, s
      integer :: m, n, k, j
      m = size(a, 1)
      n = size(a, 2)
      if (size(b) /= m) error stop 'lstsq_qr: a and b must have the same number of rows'
      if (m < n) error stop 'lstsq_qr: needs at least as many rows as columns'
      r = a
      y = b
      do k = 1, n
         v = r(k:, k)
         alpha = -sign(norm2(v), v(1))
         v(1) = v(1) - alpha
         vnorm2 = dot_product(v, v)
         if (vnorm2 > 0.0_dp) then
            do j = k, n
               s = 2.0_dp*dot_product(v, r(k:, j))/vnorm2
               r(k:, j) = r(k:, j) - s*v
            end do
            s = 2.0_dp*dot_product(v, y(k:))/vnorm2
            y(k:) = y(k:) - s*v
         end if
      end do
      allocate (x(n))
      do k = n, 1, -1
         if (r(k, k) == 0.0_dp) error stop 'lstsq_qr: design matrix is rank deficient'
         x(k) = (y(k) - dot_product(r(k, k + 1:n), x(k + 1:n)))/r(k, k)
      end do
   end function lstsq_qr

   !> non-negative least squares min |a x - b|, x >= 0 (Lawson and Hanson, as scipy's nnls,
   !> with its tolerance 10 eps max(m, n) |a|_1 and 3n outer iterations)
   function nnls(a, b) result(x)
      real(dp), intent(in) :: a(:, :), b(:)
      real(dp), allocatable :: x(:)
      real(dp), allocatable :: w(:), z(:), zp(:)
      logical, allocatable :: passive(:)
      integer, allocatable :: idx(:)
      real(dp) :: tol, alpha
      integer :: m, n, iter, maxiter, j, k
      m = size(a, 1)
      n = size(a, 2)
      allocate (x(n), z(n), passive(n))
      x = 0.0_dp
      passive = .false.
      tol = 10.0_dp*epsilon(1.0_dp)*max(m, n)*maxval(sum(abs(a), dim=1))
      maxiter = 3*n
      iter = 0
      w = matmul(b - matmul(a, x), a)
      do while (any(.not. passive .and. w > tol) .and. iter < maxiter)
         j = maxloc(w, dim=1, mask=.not. passive)
         passive(j) = .true.
         do
            iter = iter + 1
            idx = pack([(k, k=1, n)], passive)
            zp = lstsq_qr(a(:, idx), b)
            z = 0.0_dp
            z(idx) = zp
            if (all(zp > tol) .or. iter >= maxiter) exit
            alpha = minval(x(idx)/(x(idx) - zp), mask=zp <= tol)
            x = x + alpha*(z - x)
            passive = passive .and. x > tol
            where (.not. passive) x = 0.0_dp
            if (.not. any(passive)) exit
         end do
         x = z
         w = matmul(b - matmul(a, x), a)
      end do
   end function nnls

   ! ------------------------------------------------------------------ helpers

   function rolling_mean(x, w) result(m)
      real(dp), intent(in) :: x(:)
      integer, intent(in) :: w
      real(dp), allocatable :: m(:)
      integer :: i
      allocate (m(size(x)))
      m = nan()
      do i = w, size(x)
         if (.not. any(is_nan(x(i - w + 1:i)))) m(i) = sum(x(i - w + 1:i))/w
      end do
   end function rolling_mean

   function rolling_lwma(x, w) result(m)
      real(dp), intent(in) :: x(:)
      integer, intent(in) :: w
      real(dp), allocatable :: m(:)
      real(dp), allocatable :: wt(:)
      integer :: i
      allocate (m(size(x)))
      wt = [(real(i, dp), i=1, w)]
      m = nan()
      do i = w, size(x)
         if (.not. any(is_nan(x(i - w + 1:i)))) m(i) = dot_product(x(i - w + 1:i), wt)/sum(wt)
      end do
   end function rolling_lwma

   function shift_down(x, lag) result(y)
      real(dp), intent(in) :: x(:)
      integer, intent(in) :: lag
      real(dp), allocatable :: y(:)
      integer :: n
      n = size(x)
      allocate (y(n))
      y = nan()
      if (lag < n) y(lag + 1:) = x(:n - lag)
   end function shift_down

   function to_space(annualized_variance, space) result(y)
      real(dp), intent(in) :: annualized_variance(:)
      integer, intent(in) :: space
      real(dp), allocatable :: y(:)
      if (space == SPACE_VOLATILITY) then
         y = sqrt(annualized_variance)
      else
         y = annualized_variance
      end if
   end function to_space

   function ewma_path(values, decay, state) result(filtered)
      real(dp), intent(in) :: values(:), decay
      real(dp), intent(out) :: state
      real(dp), allocatable :: filtered(:)
      integer :: i
      allocate (filtered(size(values)))
      state = values(1)
      filtered(1) = state
      do i = 2, size(values)
         state = decay*state + (1.0_dp - decay)*values(i)
         filtered(i) = state
      end do
   end function ewma_path

   !> rows i0..i1 whose target and requested features are all present
   function complete_rows(features, target, columns, i0, i1) result(rows)
      real(dp), intent(in) :: features(:, :), target(:)
      integer, intent(in) :: columns(:), i0, i1
      integer, allocatable :: rows(:)
      logical, allocatable :: ok(:)
      integer :: i
      allocate (ok(max(i1 - i0 + 1, 0)))
      do i = i0, i1
         ok(i - i0 + 1) = .not. is_nan(target(i))
         if (size(columns) > 0) ok(i - i0 + 1) = ok(i - i0 + 1) .and. .not. any(is_nan(features(i, columns)))
      end do
      rows = pack([(i, i=i0, i1)], ok)
   end function complete_rows

   subroutine validate_model_config(model, cfg)
      integer, intent(in) :: model
      type(vol_forecast_config_t), intent(in) :: cfg
      integer :: p
      p = size(cfg%columns)
      select case (model)
      case (VF_EXPANDING_MEAN)
         if (p /= 0) error stop 'EXPANDING_MEAN must not specify feature_names'
      case (VF_PERSISTENCE, VF_EWMA)
         if (p /= 1) error stop 'PERSISTENCE and EWMA must specify exactly one feature'
      case (VF_HAR)
         if (p /= 3) error stop 'HAR must specify daily, weekly, and monthly features'
         if (cfg%space /= SPACE_VARIANCE) error stop "HAR must use forecast_space='variance'"
      case (VF_POOLED_OHLC_NNLS)
         if (p == 0) error stop 'POOLED_OHLC_NNLS must specify at least one feature'
         if (cfg%space /= SPACE_VOLATILITY) error stop "POOLED_OHLC_NNLS must use forecast_space='volatility'"
      case default
         error stop 'model must be a VolatilityForecastModel'
      end select
   end subroutine validate_model_config

   subroutine validate_training_size(model, n_obs, feature_count)
      integer, intent(in) :: model, n_obs, feature_count
      integer :: min_obs
      min_obs = 1
      if (model == VF_HAR .or. model == VF_POOLED_OHLC_NNLS) min_obs = feature_count + 1
      if (n_obs < min_obs) then
         write (*, '(a,i0,a)') 'model requires at least ', min_obs, ' complete training observations'
         error stop 1
      end if
   end subroutine validate_training_size

   subroutine validate_feature_values(features, columns, allow_missing)
      real(dp), intent(in) :: features(:, :)
      integer, intent(in) :: columns(:)
      logical, intent(in) :: allow_missing
      integer :: j
      do j = 1, size(columns)
         if (columns(j) > size(features, 2)) error stop 'features are missing required columns'
         call check_nonneg(features(:, columns(j)), 'required feature')
         if (.not. allow_missing .and. any(is_nan(features(:, columns(j))))) &
            error stop 'prediction features must not contain missing values'
      end do
   end subroutine validate_feature_values

   subroutine check_nonneg(x, what)
      real(dp), intent(in) :: x(:)
      character(len=*), intent(in) :: what
      if (any(.not. is_nan(x) .and. .not. is_finite(x))) then
         write (*, '(a,a)') what, ' values must be finite or missing'
         error stop 1
      end if
      if (any(.not. is_nan(x) .and. x < 0.0_dp)) then
         write (*, '(a,a)') what, ' values must be non-negative'
         error stop 1
      end if
   end subroutine check_nonneg

   subroutine check_horizon(horizon)
      type(forecast_horizon_t), intent(in) :: horizon
      if (horizon%periods < 1) error stop 'ForecastHorizon.periods must be strictly positive'
      if (len_trim(horizon%label) == 0) error stop 'ForecastHorizon.label must be non-empty'
   end subroutine check_horizon

   subroutine check_annualization(af)
      real(dp), intent(in) :: af
      if (.not. is_finite(af) .or. af <= 0.0_dp) &
         error stop 'annualization_factor must be finite and strictly positive'
   end subroutine check_annualization

   subroutine check_floor(floor)
      real(dp), intent(in) :: floor
      if (.not. is_finite(floor) .or. floor <= 0.0_dp) error stop 'variance_floor must be finite and strictly positive'
   end subroutine check_floor

   subroutine check_periods(p, name, allow_empty)
      integer, intent(in) :: p(:)
      character(len=*), intent(in) :: name
      logical, intent(in) :: allow_empty
      integer :: j
      if (size(p) == 0 .and. .not. allow_empty) then
         write (*, '(a,a)') name, ' must not be empty'
         error stop 1
      end if
      if (any(p < 1)) then
         write (*, '(a,a)') name, ' must contain strictly positive values'
         error stop 1
      end if
      do j = 2, size(p)
         if (any(p(:j - 1) == p(j))) then
            write (*, '(a,a)') name, ' must contain unique values'
            error stop 1
         end if
      end do
   end subroutine check_periods

   !> numpy allclose with equal_nan (rtol 1e-5, atol 1e-8)
   logical function all_close(a, b)
      real(dp), intent(in) :: a(:), b(:)
      integer :: i
      all_close = size(a) == size(b)
      if (.not. all_close) return
      do i = 1, size(a)
         if (is_nan(a(i)) .or. is_nan(b(i))) then
            if (.not. (is_nan(a(i)) .and. is_nan(b(i)))) all_close = .false.
         else if (abs(a(i) - b(i)) > 1.0e-8_dp + 1.0e-5_dp*abs(b(i))) then
            all_close = .false.
         end if
      end do
   end function all_close

   function evaluate_arrays(result, valid, floor) result(ev)
      type(vol_forecast_result_t), intent(in) :: result
      logical, intent(in) :: valid(:)
      real(dp), intent(in) :: floor
      type(vol_forecast_evaluation_t) :: ev
      real(dp), allocatable :: ve(:), we(:), ratio(:)
      integer :: n
      n = count(valid)
      if (n == 0) error stop 'forecast has no common complete observations to evaluate'
      ve = pack(result%predicted_volatilities - result%realized_volatilities, valid)
      we = pack(result%predicted_variances - result%realized_variances, valid)
      ratio = max(pack(result%realized_variances, valid), floor)/max(pack(result%predicted_variances, valid), floor)
      ev%model = result%model
      ev%horizon_periods = result%horizon%periods
      ev%n_obs = n
      ev%volatility_rmse = sqrt(sum(ve**2)/n)
      ev%volatility_mae = sum(abs(ve))/n
      ev%volatility_bias = sum(ve)/n
      ev%variance_mse = sum(we**2)/n
      ev%variance_qlike = sum(ratio - log(ratio) - 1.0_dp)/n
   end function evaluate_arrays

end module svm_vol_estimation
