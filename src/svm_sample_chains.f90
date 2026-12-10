!> Bundled test option chains (stochvolmodels/data/sample_option_chains.py).
!> Original Python code Copyright (c) 2024 Artur Sepp, MIT License.
module svm_sample_chains
   use svm_kinds, only: dp
   use svm_utils, only: vec_t, cvec_t
   use svm_option_chain, only: option_chain_t, new_option_chain
   implicit none
   private
   public :: get_btc_test_chain_data

contains

   !> BTC implied vols of 21 Oct 2021: four expiries, 49 quotes
   function get_btc_test_chain_data() result(chain)
      type(option_chain_t) :: chain
      type(vec_t) :: k(4), bid(4), ask(4)
      type(cvec_t) :: t(4)
      character(len=16) :: ids(4)
      ids = [character(len=16) :: '2w', '1m', '2m', '3m']
      bid(1)%v = [0.9231_dp, 0.8835_dp, 0.8695_dp, 0.8621_dp, 0.855_dp, 0.8589_dp, 0.8822_dp, 0.8856_dp, &
                  0.8944_dp, 0.8996_dp, 0.9607_dp, 0.9718_dp]
      bid(2)%v = [0.9475_dp, 0.9211_dp, 0.8917_dp, 0.8863_dp, 0.8873_dp, 0.8913_dp, 0.9012_dp, 0.9102_dp, &
                  0.9244_dp, 0.9377_dp, 0.9494_dp, 0.9755_dp, 1.0317_dp]
      bid(3)%v = [0.9882_dp, 0.9595_dp, 0.94_dp, 0.9247_dp, 0.914_dp, 0.9131_dp, 0.9109_dp, 0.9168_dp, &
                  0.9244_dp, 0.9305_dp, 0.941_dp, 0.9544_dp, 0.9682_dp, 1.047_dp, 1.0887_dp]
      bid(4)%v = [1.0052_dp, 0.981_dp, 0.9593_dp, 0.9722_dp, 0.9924_dp, 1.013_dp, 1.0419_dp, 1.1222_dp, &
                  1.1489_dp]
      ask(1)%v = [0.9399_dp, 0.8944_dp, 0.8967_dp, 0.8856_dp, 0.8744_dp, 0.8774_dp, 0.9006_dp, 0.9047_dp, &
                  0.9144_dp, 0.9202_dp, 0.9762_dp, 1.0151_dp]
      ask(2)%v = [0.972_dp, 0.9401_dp, 0.9092_dp, 0.9014_dp, 0.9041_dp, 0.9079_dp, 0.917_dp, 0.9264_dp, &
                  0.9417_dp, 0.952_dp, 0.9602_dp, 0.9899_dp, 1.0585_dp]
      ask(3)%v = [1.0167_dp, 0.9739_dp, 0.9568_dp, 0.9372_dp, 0.9285_dp, 0.9261_dp, 0.9261_dp, 0.9225_dp, &
                  0.9358_dp, 0.9362_dp, 0.9558_dp, 0.9637_dp, 0.9823_dp, 1.0664_dp, 1.1144_dp]
      ask(4)%v = [1.0204_dp, 0.9968_dp, 0.9683_dp, 0.976_dp, 0.9963_dp, 1.0173_dp, 1.047_dp, 1.1411_dp, &
                  1.1736_dp]
      k(1)%v = [52000._dp, 56000._dp, 58000._dp, 60000._dp, 64000._dp, 66000._dp, 70000._dp, 72000._dp, &
                74000._dp, 75000._dp, 90000._dp, 95000._dp]
      k(2)%v = [45000._dp, 48000._dp, 55000._dp, 58000._dp, 64000._dp, 65000._dp, 70000._dp, &
                75000._dp, 80000._dp, 85000._dp, 90000._dp, 100000._dp, 120000._dp]
      k(3)%v = [38000._dp, 42000._dp, 46000._dp, 52000._dp, 56000._dp, 60000._dp, 64000._dp, &
                70000._dp, 75000._dp, 80000._dp, 85000._dp, 90000._dp, 100000._dp, 140000._dp, 160000._dp]
      k(4)%v = [35000._dp, 40000._dp, 60000._dp, 80000._dp, 100000._dp, 120000._dp, 150000._dp, &
                250000._dp, 300000._dp]
      t(1)%v = [character(len=2) :: 'P', 'P', 'P', 'P', 'P', 'P', 'C', 'C', 'C', 'C', 'C', 'C']
      t(2)%v = [character(len=2) :: 'P', 'P', 'P', 'P', 'P', 'P', 'C', 'C', 'C', 'C', 'C', 'C', 'C']
      t(3)%v = [character(len=2) :: 'P', 'P', 'P', 'P', 'P', 'P', 'P', 'C', 'C', 'C', 'C', 'C', 'C', 'C', 'C']
      t(4)%v = [character(len=2) :: 'P', 'P', 'P', 'C', 'C', 'C', 'C', 'C', 'C']
      chain = new_option_chain(ttms=[0.04289242541152263_dp, 0.10122575874485597_dp, 0.1984479809670782_dp, &
                                     0.4317813143004115_dp], &
                               forwards=[67106.44399999999_dp, 67843.219_dp, 68689.48000000001_dp, 70617.77892857141_dp], &
                               strikes_ttms=k, optiontypes_ttms=t, ids=ids, discfactors=[1.0_dp, 1.0_dp, 1.0_dp, 1.0_dp], &
                               bid_ivs=bid, ask_ivs=ask, ticker='BTC')
   end function get_btc_test_chain_data

end module svm_sample_chains
