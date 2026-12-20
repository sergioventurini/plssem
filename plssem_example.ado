*!plssem_example version 0.1.0
*!Written 20Dec2026
*!Written by Sergio Venturini and Mehmet Mehmetoglu
*!The following code is distributed under GNU General Public License version 3 (GPL-3)

program plssem_example
  version 15.1
  args name

  /* Runs the examples of the help files that are too long for a {stata}
     link (SMCL truncates the command of a link at about 250 characters) */

  local ecsi_meas "(Expectation > CUEX1-CUEX3) (Satisfaction > CUSA1-CUSA3) (Complaints > CUSCO) (Loyalty > CUSL1-CUSL3) (Image > IMAG1-IMAG5)"
  local ecsi_str "structural(Expectation Image, Quality Expectation, Value Expectation Quality, Satisfaction Value Quality Image Expectation, Complaints Satisfaction, Loyalty Complaints Satisfaction Image)"

  if ("`name'" == "plssem_ecsi") {
    plssem_example_run plssem `ecsi_meas' (Quality > PERQ1-PERQ7) (Value > PERV1-PERV2), `ecsi_str' wscheme(path) digits(4) correlate(mv lv cross, cutoff(.3))
  }
  else if ("`name'" == "plssemc_ecsi") {
    plssem_example_run plssemc `ecsi_meas' (Quality > PERQ1-PERQ7) (Value > PERV1-PERV2), `ecsi_str' wscheme(path) digits(4) correlate(mv lv cross, cutoff(.3))
  }
  else if ("`name'" == "plssem2excel_ecsi") {
    plssem_example_run plssem `ecsi_meas' (Quality < PERQ1-PERQ7) (Value > PERV1-PERV2), `ecsi_str' wscheme(path) boot(500) seed(123)
  }
  else if ("`name'" == "mi_setup") {
    plssem_example_run sysuse ecsimobi, clear
    plssem_example_run set seed 2026
    display as input ". foreach v of varlist CUEX1-CUEX3 IMAG1-IMAG5 PERV1-PERV2 {c -(}"
    display as input "  2.   quietly replace \`v' = . if runiform() < .1"
    display as input "  3. {c )-}"
    foreach v of varlist CUEX1-CUEX3 IMAG1-IMAG5 PERV1-PERV2 {
      quietly replace `v' = . if runiform() < .1
    }
  }
  else if ("`name'" == "mi_miboot") {
    plssem_example_run plssem_mi `ecsi_meas' (Quality > PERQ1-PERQ7) (Value > PERV1-PERV2), `ecsi_str' method(miboot) add(10) boot(200) seed(101)
  }
  else if ("`name'" == "mi_bootmi") {
    plssem_example_run plssem_mi `ecsi_meas' (Quality > PERQ1-PERQ7) (Value > PERV1-PERV2), `ecsi_str' method(bootmi) add(5) boot(100) respectorder seed(102)
  }
  else {
    display as error "example `name' not found"
    exit 198
  }
end

program plssem_example_run
  version 15.1
  display as input `"{p 0 4 2}. `0'{p_end}"'
  `0'
end
