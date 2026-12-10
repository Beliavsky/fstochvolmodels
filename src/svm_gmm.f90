!> Gaussian mixture model (GMM) of log-returns: vanilla prices as mixtures of Black
!> prices with component forwards F exp((mu_i + vol_i^2/2) T).
!>
!> Translates compute_gmm_vanilla_price, compute_gmm_vanilla_slice_prices and
!> gmm_vanilla_chain_pricer of stochvolmodels/pricers/gmm_pricer.py.
!> Original Python code Copyright (c) 2024 Artur Sepp, MIT License.
module svm_gmm
   use svm_kinds, only: dp
   use svm_utils, only: vec_t
   use svm_bsm, only: bsm_price
   use svm_option_chain, only: option_chain_t
   implicit none
   private

   type, public :: gmm_params_t
      real(dp), allocatable :: weights(:), mus(:), vols(:)
      real(dp) :: ttm = 1.0_dp
   end type gmm_params_t

   public :: compute_gmm_vanilla_price, compute_gmm_vanilla_slice_prices, gmm_vanilla_chain_pricer

contains

   real(dp) function compute_gmm_vanilla_price(weights, mus, vols, ttm, forward, strike, optiontype, discfactor) &
      result(price)
      real(dp), intent(in) :: weights(:), mus(:), vols(:), ttm, forward, strike
      character(len=*), intent(in) :: optiontype
      real(dp), intent(in), optional :: discfactor
      real(dp) :: df, fi
      integer :: i
      df = 1.0_dp
      if (present(discfactor)) df = discfactor
      price = 0.0_dp
      do i = 1, size(weights)
         fi = forward*exp((mus(i) + 0.5_dp*vols(i)*vols(i))*ttm)
         price = price + weights(i)*bsm_price(fi, strike, ttm, vols(i), optiontype, 1.0_dp)
      end do
      price = df*price
   end function compute_gmm_vanilla_price

   function compute_gmm_vanilla_slice_prices(weights, mus, vols, ttm, forward, strikes, optiontypes, discfactor) &
      result(prices)
      real(dp), intent(in) :: weights(:), mus(:), vols(:), ttm, forward, strikes(:)
      character(len=*), intent(in) :: optiontypes(:)
      real(dp), intent(in), optional :: discfactor
      real(dp) :: prices(size(strikes))
      integer :: i
      do i = 1, size(strikes)
         prices(i) = compute_gmm_vanilla_price(weights, mus, vols, ttm, forward, strikes(i), optiontypes(i), discfactor)
      end do
   end function compute_gmm_vanilla_slice_prices

   function gmm_vanilla_chain_pricer(weights, mus, vols, chain) result(prices)
      real(dp), intent(in) :: weights(:), mus(:), vols(:)
      type(option_chain_t), intent(in) :: chain
      type(vec_t), allocatable :: prices(:)
      integer :: i
      allocate (prices(chain%n_slices()))
      do i = 1, chain%n_slices()
         prices(i)%v = compute_gmm_vanilla_slice_prices(weights, mus, vols, chain%ttms(i), chain%forwards(i), &
                                                        chain%strikes_ttms(i)%v, chain%optiontypes_ttms(i)%v, &
                                                        chain%discfactors(i))
      end do
   end function gmm_vanilla_chain_pricer

end module svm_gmm
