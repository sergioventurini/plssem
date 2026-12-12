*!plssemc_mi version 0.2.0
*!Written 11Dec2026
*!Written by Sergio Venturini and Mehmet Mehmetoglu
*!The following code is distributed under GNU General Public License version 3 (GPL-3)

program plssemc_mi, eclass
  version 15.1
  
  if (replay()) {
    if ("`e(cmd)'" != "plssemc_mi") {
      error 301
    }
    if (_by()) {
      error 190
    }
    _plssem_mi replay `0'
    exit
  }
  
  _plssem_mi estimate 1 `0'
end
