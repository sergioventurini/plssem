* Example 6: missing data, multiple imputation and bootstrap (plssem_mi)
* plssem website, https://sergioventurini.github.io/plssem/
clear all
version 17
set seed 12345
set linesize 130

* --- chunk: data ---
* about 10% of missing values in the indicators of three latent variables
sysuse ecsimobi, clear
foreach v of varlist CUEX1-CUEX3 IMAG1-IMAG5 PERV1-PERV2 {
    quietly replace `v' = . if runiform() < .1
}
misstable summarize CUEX1-CUEX3 IMAG1-IMAG5 PERV1-PERV2

* --- chunk: miboot ---
* MI-Boot: 10 imputations, 200 bootstrap draws within each
plssem_mi (Expectation > CUEX1-CUEX3) (Satisfaction > CUSA1-CUSA3) (Complaints > CUSCO) ///
          (Loyalty > CUSL1-CUSL3) (Image > IMAG1-IMAG5) (Quality > PERQ1-PERQ7)        ///
          (Value > PERV1-PERV2),                                                       ///
          structural(Expectation Image, Quality Expectation, Value Expectation Quality, ///
                     Satisfaction Value Quality Image Expectation,                     ///
                     Complaints Satisfaction, Loyalty Complaints Satisfaction Image)   ///
          method(miboot) add(10) boot(200) seed(12345)

* --- chunk: tests ---
test [Satisfaction]Image = [Satisfaction]Quality
nlcom [Loyalty]Satisfaction + [Loyalty]Complaints*[Complaints]Satisfaction

* --- chunk: listwise ---
* for comparison: plssem on the complete cases only
plssem (Expectation > CUEX1-CUEX3) (Satisfaction > CUSA1-CUSA3) (Complaints > CUSCO) ///
       (Loyalty > CUSL1-CUSL3) (Image > IMAG1-IMAG5) (Quality > PERQ1-PERQ7)        ///
       (Value > PERV1-PERV2),                                                       ///
       structural(Expectation Image, Quality Expectation, Value Expectation Quality, ///
                  Satisfaction Value Quality Image Expectation,                     ///
                  Complaints Satisfaction, Loyalty Complaints Satisfaction Image)   ///
       nomeastable nodiscrimtable
